/**
 * PCR primer design and QC.
 *
 * Candidate primers are enumerated inside user-defined 5' and 3' search
 * windows, scored against standard design heuristics (Dieffenbach CW et al.
 * 1993, PCR Methods Appl 3:S30-S37; Rychlik W 1995, Mol Biotechnol 3:129-134),
 * and paired so that the two Tm values match.
 */
import { backTranscribe, clean, gcContent, reverseComplement } from './sequence.js';
import { tmNearestNeighbour } from './thermo.js';

const DEFAULTS = Object.freeze({
  minLen: 18,
  maxLen: 25,
  minTm: 57,
  maxTm: 63,
  optTm: 60,
  minGc: 40,
  maxGc: 60,
  maxPolyX: 4,
  maxTmDiff: 2,
  gcClamp: true,
  max3Gc: 3,
  primerConc: 500,
  na: 50,
  mg: 1.5,
  dntp: 0.2,
  maxSelfComp: 8,
  maxEndComp: 3,
  maxCandidates: 200
});

/** Longest run of a single base. */
export function longestHomopolymer(seq) {
  const m = seq.match(/(.)\1*/g) || [];
  return m.reduce((max, run) => Math.max(max, run.length), 0);
}

/**
 * Complementarity score between two oligos: the maximum number of
 * complementary bases over all ungapped alignments (a Primer3-style
 * self/cross-dimer heuristic, not a thermodynamic calculation).
 * @param {string} a
 * @param {string} b
 * @returns {number}
 */
export function complementarity(a, b) {
  const s1 = backTranscribe(a);
  const s2 = reverseComplement(backTranscribe(b)); // align a against revcomp(b)
  let best = 0;
  for (let shift = -(s2.length - 1); shift < s1.length; shift++) {
    let score = 0;
    for (let i = 0; i < s2.length; i++) {
      const j = shift + i;
      if (j < 0 || j >= s1.length) continue;
      if (s1[j] === s2[i]) score++;
      else score = score; // ungapped, mismatches simply do not score
    }
    best = Math.max(best, score);
  }
  return best;
}

/** Contiguous 3'-end complementarity — the dimer type that matters most. */
export function endComplementarity(a, b, window = 5) {
  const s1 = backTranscribe(a).slice(-window);
  const s2 = backTranscribe(b).slice(-window);
  const rc = reverseComplement(s2);
  let best = 0;
  for (let i = 1; i <= Math.min(s1.length, rc.length); i++) {
    if (s1.slice(-i) === rc.slice(0, i)) best = i;
  }
  return best;
}

/** Hairpin heuristic: best self-complementarity with a >=3 nt loop. */
export function hairpinScore(seq, minLoop = 3) {
  const s = backTranscribe(seq);
  let best = 0;
  for (let i = 0; i < s.length; i++) {
    for (let j = i + minLoop + 1; j < s.length; j++) {
      let k = 0;
      while (i - k >= 0 && j + k < s.length && s[i - k] === reverseComplement(s[j + k])) k++;
      best = Math.max(best, k);
    }
  }
  return best;
}

/**
 * Cheap primer metrics: length, Tm, GC, 3' composition and homopolymer runs.
 * These are O(n) and are used to screen candidates before the O(n^2)-O(n^3)
 * dimer and hairpin scans, which only the survivors pay for.
 * @param {string} oligo
 * @param {Partial<typeof DEFAULTS>} [opts]
 */
export function evaluatePrimerFast(oligo, opts = {}) {
  const o = { ...DEFAULTS, ...opts };
  const seq = backTranscribe(clean(oligo));
  const { tm, dH, dS } = tmNearestNeighbour(seq, o);
  const gc = gcContent(seq);
  const gc3 = (seq.slice(-5).match(/[GC]/g) || []).length;
  return {
    seq,
    length: seq.length,
    tm,
    gc,
    dH,
    dS,
    gcClamp: /[GC]$/.test(seq),
    gc3,
    homopolymer: longestHomopolymer(seq)
  };
}

/** True if an oligo satisfies the cheap hard constraints. */
function passesFast(ev, o) {
  return (
    ev.length >= o.minLen && ev.length <= o.maxLen &&
    ev.tm >= o.minTm && ev.tm <= o.maxTm &&
    ev.gc >= o.minGc && ev.gc <= o.maxGc &&
    ev.homopolymer <= o.maxPolyX &&
    (!o.gcClamp || ev.gcClamp) &&
    ev.gc3 <= o.max3Gc
  );
}

/**
 * Evaluate one oligo against the full design rule set, including the
 * secondary-structure heuristics.
 * @param {string} oligo
 * @param {Partial<typeof DEFAULTS>} [opts]
 */
export function evaluatePrimer(oligo, opts = {}) {
  const o = { ...DEFAULTS, ...opts };
  const fast = evaluatePrimerFast(oligo, o);
  const { seq, tm, dH, dS, gc, gc3 } = fast;
  const poly = fast.homopolymer;
  const self = complementarity(seq, seq);
  const endSelf = endComplementarity(seq, seq);
  const hairpin = hairpinScore(seq);

  const warnings = [];
  if (seq.length < o.minLen || seq.length > o.maxLen) warnings.push(`length ${seq.length} nt outside ${o.minLen}-${o.maxLen}`);
  if (!(tm >= o.minTm && tm <= o.maxTm)) warnings.push(`Tm ${tm.toFixed(1)} °C outside ${o.minTm}-${o.maxTm} °C`);
  if (!(gc >= o.minGc && gc <= o.maxGc)) warnings.push(`GC ${gc.toFixed(1)}% outside ${o.minGc}-${o.maxGc}%`);
  if (poly > o.maxPolyX) warnings.push(`homopolymer run of ${poly}`);
  if (o.gcClamp && !/[GC]$/.test(seq)) warnings.push('no 3′ GC clamp');
  if (gc3 > o.max3Gc) warnings.push(`${gc3} G/C in last 5 nt (3′ end too stable)`);
  if (self > o.maxSelfComp) warnings.push(`self-complementarity ${self}`);
  if (endSelf > o.maxEndComp) warnings.push(`3′ self-dimer ${endSelf} bp`);
  if (hairpin > 4) warnings.push(`hairpin stem ${hairpin} bp`);

  return {
    seq,
    length: seq.length,
    tm,
    gc,
    dH,
    dS,
    gcClamp: /[GC]$/.test(seq),
    gc3,
    homopolymer: poly,
    selfComp: self,
    endSelfComp: endSelf,
    hairpin,
    warnings,
    pass: warnings.length === 0
  };
}

/** Cheap ranking penalty, computable without the structure scans. */
function fastPenalty(ev, o) {
  return (
    Math.abs(ev.tm - o.optTm) * 1.0 +
    Math.abs(ev.gc - (o.minGc + o.maxGc) / 2) * 0.05 +
    (ev.gcClamp ? 0 : 1.0) +
    Math.max(0, ev.homopolymer - o.maxPolyX) * 1.0
  );
}

/** Full penalty, including the secondary-structure terms. */
function penalty(ev, o) {
  return (
    fastPenalty(ev, o) +
    ev.selfComp * 0.1 +
    ev.endSelfComp * 0.5 +
    ev.hairpin * 0.4
  );
}

/**
 * Enumerate candidate oligos in a window, screen them on the cheap rules,
 * keep the best `limit` by cheap penalty, then pay for the full evaluation
 * only on those.
 *
 * @param {(start:number,len:number)=>{oligo:string,start:number,end:number}|null} make
 * @param {number[]} starts
 * @param {Object} o
 * @param {"+"|"-"} strand
 */
function screenCandidates(make, starts, o, strand) {
  const kept = [];
  for (const start of starts) {
    for (let len = o.minLen; len <= o.maxLen; len++) {
      const made = make(start, len);
      if (!made) continue;
      const fast = evaluatePrimerFast(made.oligo, o);
      if (!passesFast(fast, o)) continue;
      kept.push({ made, fast, fp: fastPenalty(fast, o) });
    }
  }
  kept.sort((a, b) => a.fp - b.fp);
  return kept.slice(0, o.maxCandidates).map(({ made }) => {
    const ev = evaluatePrimer(made.oligo, o);
    return { ...ev, start: made.start, end: made.end, strand, penalty: penalty(ev, o) };
  }).sort((a, b) => a.penalty - b.penalty);
}

/**
 * Design primer pairs flanking a target region.
 *
 * @param {string} template
 * @param {Object} [opts]
 * @param {number} [opts.targetStart]  1-based first base that must be amplified.
 * @param {number} [opts.targetEnd]    1-based last base that must be amplified.
 * @param {number} [opts.minProduct=100]
 * @param {number} [opts.maxProduct=1000]
 * @param {number} [opts.maxPairs=20]
 * @returns {{pairs: Array, forwardCandidates: Array, reverseCandidates: Array, settings: Object}}
 */
export function designPrimers(template, opts = {}) {
  const o = { ...DEFAULTS, minProduct: 100, maxProduct: 1000, maxPairs: 20, ...opts };
  const seq = backTranscribe(clean(template));
  const n = seq.length;
  const targetStart = Math.max(1, o.targetStart ?? 1);
  const targetEnd = Math.min(n, o.targetEnd ?? n);
  const targetLen = Math.max(0, targetEnd - targetStart + 1);

  // A forward primer must lie entirely 5' of the target; a reverse primer
  // entirely 3' of it. The search windows are bounded by the largest product
  // the user will accept.
  const slack = Math.max(0, o.maxProduct - targetLen);
  const fwdWindowEnd = targetStart - 1;              // last index (exclusive) a forward primer may reach
  const fwdWindowStart = Math.max(0, fwdWindowEnd - slack - o.maxLen);
  const revWindowStart = targetEnd;                  // first index (inclusive) a reverse primer may start at
  const revWindowEnd = Math.min(n, revWindowStart + slack + o.maxLen);

  const fwdStarts = [];
  for (let s = fwdWindowStart; s <= Math.max(fwdWindowStart, fwdWindowEnd - o.minLen); s++) fwdStarts.push(s);
  if (fwdWindowEnd <= 0) { fwdStarts.length = 0; fwdStarts.push(0); }

  const forwardCandidates = screenCandidates((start, len) => {
    const end = start + len;
    if (end > n) return null;
    if (fwdWindowEnd > 0 && end > fwdWindowEnd) return null;
    return { oligo: seq.slice(start, end), start: start + 1, end };
  }, fwdStarts, o, '+');

  const revEnds = [];
  for (let e = Math.min(n, revWindowStart + o.minLen); e <= revWindowEnd; e++) revEnds.push(e);

  const reverseCandidates = screenCandidates((end, len) => {
    const start = end - len;
    if (start < 0) return null;
    if (start + 1 <= targetEnd - 1 && revWindowStart > 0) return null; // must not overlap the target
    return { oligo: reverseComplement(seq.slice(start, end)), start: start + 1, end };
  }, revEnds, o, '-');

  const pairs = [];
  for (const f of forwardCandidates) {
    for (const r of reverseCandidates) {
      const product = r.end - f.start + 1;
      if (product < o.minProduct || product > o.maxProduct) continue;
      const tmDiff = Math.abs(f.tm - r.tm);
      if (tmDiff > o.maxTmDiff) continue;
      const endCross = endComplementarity(f.seq, r.seq);
      if (endCross > o.maxEndComp) continue;
      const cross = complementarity(f.seq, r.seq);
      const amplicon = seq.slice(f.start - 1, r.end);
      pairs.push({
        forward: f,
        reverse: r,
        productSize: product,
        tmDiff,
        crossComp: cross,
        endCrossComp: endCross,
        ampliconGc: gcContent(amplicon),
        amplicon,
        penalty: f.penalty + r.penalty + tmDiff * 1.5 + cross * 0.1 + endCross * 0.5
      });
    }
  }
  pairs.sort((a, b) => a.penalty - b.penalty);

  return {
    pairs: pairs.slice(0, o.maxPairs),
    forwardCandidates: forwardCandidates.slice(0, 50),
    reverseCandidates: reverseCandidates.slice(0, 50),
    settings: o
  };
}

export { DEFAULTS as PRIMER_DEFAULTS };
