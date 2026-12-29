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
  maxCandidates: 200,
  spreadBins: 1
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
/**
 * Every constraint an oligo fails, not merely the first.
 *
 * Counting only the first failure makes the report depend on the order the
 * checks happen to be written in: with melting temperature tested before GC,
 * an impossible GC window is invisible whenever Tm also fails, and the user is
 * sent to adjust the wrong setting. Counting each constraint independently is
 * what primer3 reports, and it shows every binding constraint at once. The
 * counts therefore overlap and need not sum to the number examined.
 */
function allFailures(ev, o) {
  const failed = [];
  if (ev.length < o.minLen || ev.length > o.maxLen) failed.push('length');
  if (ev.tm < o.minTm || ev.tm > o.maxTm) failed.push('tm');
  if (ev.gc < o.minGc || ev.gc > o.maxGc) failed.push('gc');
  if (ev.homopolymer > o.maxPolyX) failed.push('polyX');
  if (o.gcClamp && !ev.gcClamp) failed.push('gcClamp');
  if (ev.gc3 > o.max3Gc) failed.push('gc3');
  return failed;
}

function passesFast(ev, o) {
  return allFailures(ev, o).length === 0;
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
function screenCandidates(make, starts, o, strand, tally) {
  const kept = [];
  for (const start of starts) {
    for (let len = o.minLen; len <= o.maxLen; len++) {
      const made = make(start, len);
      if (!made) continue;
      tally.examined++;
      const fast = evaluatePrimerFast(made.oligo, o);
      const failed = allFailures(fast, o);
      if (failed.length) {
        for (const f of failed) tally.rejected[f] = (tally.rejected[f] ?? 0) + 1;
        continue;
      }
      kept.push({ made, fast, fp: fastPenalty(fast, o) });
    }
  }
  kept.sort((a, b) => a.fp - b.fp);

  // Taking the globally best candidates is right when they come from a narrow
  // flanking window, but wrong when scanning a whole template: the best few
  // hundred oligos can all sit in one GC-friendly stretch, leaving no partner
  // at a valid product distance. Keeping the best few per bin spreads them
  // along the sequence, which is what makes a target-free search work.
  let shortlist;
  if (o.spreadBins > 1 && kept.length > o.maxCandidates) {
    const span = Math.max(1, o.templateLength ?? 1);
    const perBin = Math.max(1, Math.ceil(o.maxCandidates / o.spreadBins));
    const bins = new Map();
    for (const c of kept) {
      const bin = Math.floor(((c.made.start - 1) / span) * o.spreadBins);
      const list = bins.get(bin) ?? [];
      if (list.length < perBin) { list.push(c); bins.set(bin, list); }
    }
    shortlist = [...bins.values()].flat().sort((a, b) => a.fp - b.fp).slice(0, o.maxCandidates);
  } else {
    shortlist = kept.slice(0, o.maxCandidates);
  }

  return shortlist.map(({ made }) => {
    const ev = evaluatePrimer(made.oligo, o);
    return { ...ev, start: made.start, end: made.end, strand, penalty: penalty(ev, o) };
  }).sort((a, b) => a.penalty - b.penalty);
}

const newTally = () => ({ examined: 0, rejected: {} });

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

  // No target is the default, as in primer3: a researcher designing primers for
  // a transcript usually wants the best pairs anywhere on it, and cannot be
  // expected to know coordinates in advance. A target is an extra constraint,
  // not a prerequisite.
  const hasTarget = Number.isFinite(o.targetStart) && Number.isFinite(o.targetEnd) &&
    o.targetEnd > o.targetStart;
  const targetStart = hasTarget ? Math.max(1, o.targetStart) : 1;
  const targetEnd = hasTarget ? Math.min(n, o.targetEnd) : n;
  const targetLen = hasTarget ? Math.max(0, targetEnd - targetStart + 1) : 0;

  if (!hasTarget) {
    return designAcrossTemplate(seq, n, o);
  }

  // A forward primer must lie entirely 5' of the target; a reverse primer
  // entirely 3' of it. The search windows are bounded by the largest product
  // the user will accept.
  const slack = Math.max(0, o.maxProduct - targetLen);
  const fwdWindowEnd = targetStart - 1;              // last index (exclusive) a forward primer may reach
  const fwdWindowStart = Math.max(0, fwdWindowEnd - slack - o.maxLen);
  const revWindowStart = targetEnd;                  // first index (inclusive) a reverse primer may start at
  const revWindowEnd = Math.min(n, revWindowStart + slack + o.maxLen);

  // A forward primer needs at least minLen bases of template before the target.
  // Where there are none, there is no forward primer: the previous code pushed
  // a start of 0 regardless, which manufactured candidates lying inside the
  // target and reported them as having failed on melting temperature, hiding
  // the real problem.
  const fwdStarts = [];
  if (fwdWindowEnd >= o.minLen) {
    for (let st = fwdWindowStart; st <= fwdWindowEnd - o.minLen; st++) fwdStarts.push(st);
  }

  const fwdTally = newTally();
  const forwardCandidates = screenCandidates((start, len) => {
    const end = start + len;
    if (end > n) return null;
    if (fwdWindowEnd > 0 && end > fwdWindowEnd) return null;
    return { oligo: seq.slice(start, end), start: start + 1, end };
  }, fwdStarts, o, '+', fwdTally);

  // Likewise a reverse primer needs minLen bases of template after the target.
  const revEnds = [];
  if (n - revWindowStart >= o.minLen) {
    for (let e = revWindowStart + o.minLen; e <= revWindowEnd; e++) revEnds.push(e);
  }

  const revTally = newTally();
  const reverseCandidates = screenCandidates((end, len) => {
    const start = end - len;
    if (start < 0) return null;
    // The reverse primer must lie wholly 3' of the target: its 5'-most base is
    // at 1-based position start + 1, so overlapping begins at targetEnd, not at
    // targetEnd - 1. The off-by-one let a primer cover the target's final base,
    // which is the base a user who set that coordinate most wants amplified.
    if (start + 1 <= targetEnd && revWindowStart > 0) return null; // must not overlap the target
    return { oligo: reverseComplement(seq.slice(start, end)), start: start + 1, end };
  }, revEnds, o, '-', revTally);

  const pairTally = newTally();
  const pairs = [];
  for (const f of forwardCandidates) {
    for (const r of reverseCandidates) {
      pairTally.examined++;
      const product = r.end - f.start + 1;
      if (product < o.minProduct || product > o.maxProduct) {
        pairTally.rejected.product = (pairTally.rejected.product ?? 0) + 1; continue;
      }
      const tmDiff = Math.abs(f.tm - r.tm);
      if (tmDiff > o.maxTmDiff) {
        pairTally.rejected.tmDiff = (pairTally.rejected.tmDiff ?? 0) + 1; continue;
      }
      const endCross = endComplementarity(f.seq, r.seq);
      if (endCross > o.maxEndComp) {
        pairTally.rejected.endDimer = (pairTally.rejected.endDimer ?? 0) + 1; continue;
      }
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
    diagnostics: { forward: fwdTally, reverse: revTally, pairing: pairTally },
    geometry: {
      templateLength: n,
      targetStart, targetEnd, targetLength: targetLen,
      beforeTarget: targetStart - 1,
      afterTarget: n - targetEnd,
      minProduct: o.minProduct, maxProduct: o.maxProduct,
      minLen: o.minLen, maxLen: o.maxLen
    },
    settings: o
  };
}

/** Human-readable labels for the constraints a candidate can fail. */
export const CONSTRAINT_LABELS = {
  length: 'primer length',
  tm: 'melting temperature',
  gc: 'GC content',
  polyX: 'homopolymer run',
  gcClamp: '3\u2032 GC clamp',
  gc3: '3\u2032-end GC content',
  product: 'product size',
  tmDiff: '\u0394T\u2098 between primers',
  endDimer: '3\u2032 dimer between primers'
};

/**
 * Explain why a design returned nothing, naming the constraint that rejected
 * the most candidates rather than guessing.
 */
export function explainNoPairs(result) {
  const d = result.diagnostics;
  if (!d) return null;
  const g = result.geometry;

  // Some configurations cannot succeed whatever the candidates look like.
  // Saying which constraint rejected the most oligos is misleading here: the
  // answer is that no oligo could have worked.
  if (g && g.targetLength > g.maxProduct) {
    return `The target is ${g.targetLength.toLocaleString()} nt but the largest ` +
      `product allowed is ${g.maxProduct.toLocaleString()} nt. The product has to ` +
      `contain the whole target, so no pair can exist: raise the maximum product ` +
      `above ${g.targetLength.toLocaleString()} nt, or choose a shorter target.`;
  }
  if (g && g.beforeTarget < g.minLen && g.afterTarget < g.minLen) {
    return 'The target spans the whole template, leaving no room for primers on ' +
      'either side. Move the target inwards from both ends.';
  }
  const worst = (t) => Object.entries(t.rejected).sort((a, b) => b[1] - a[1])[0];

  if (d.forward.examined === 0 && d.reverse.examined === 0) {
    return 'No candidate oligonucleotides could be placed. The target region leaves ' +
      'no room for primers on either side: move the target inwards, or raise the ' +
      'maximum product size.';
  }
  const parts = [];
  for (const [side, t] of [['forward', d.forward], ['reverse', d.reverse]]) {
    if (t.examined === 0) {
      // Saying a side is empty is not useful on its own: the cause is always
      // that the target leaves no template on that flank, and the remedy
      // depends on which flank it is.
      parts.push(
        `no ${side} primer could be placed, because the target leaves no room ` +
        (side === 'forward'
          ? 'before it (move the target start further into the sequence)'
          : 'after it (move the target end back from the end of the sequence)')
      );
      continue;
    }
    const w = worst(t);
    if (w) {
      parts.push(
        `${Math.round((w[1] / t.examined) * 100)}% of ${t.examined.toLocaleString()} ` +
        `${side} candidates failed on ${CONSTRAINT_LABELS[w[0]] ?? w[0]}`
      );
    }
  }
  if (d.pairing.examined > 0) {
    const w = worst(d.pairing);
    if (w) {
      parts.push(
        `of ${d.pairing.examined.toLocaleString()} pairings, most failed on ` +
        (CONSTRAINT_LABELS[w[0]] ?? w[0])
      );
    }
  }
  return parts.length ? `${parts.join('; ')}.` : null;
}

export { DEFAULTS as PRIMER_DEFAULTS };

/**
 * Design primers anywhere on the template, with no target region.
 *
 * This is the default mode and the one a new user needs: it asks only for a
 * product size range, scans the whole sequence, and returns the best-scoring
 * pairs. Requiring coordinates first put the burden of knowing where to look
 * on the person who came to the tool to find out.
 */
function designAcrossTemplate(seq, n, o) {
  const tally = { forward: newTally(), reverse: newTally(), pairing: newTally() };
  const spread = { ...o, spreadBins: 40, templateLength: n };

  const starts = [];
  for (let s = 0; s + o.minLen <= n; s++) starts.push(s);
  const forwardCandidates = screenCandidates((start, len) => {
    const end = start + len;
    if (end > n) return null;
    return { oligo: seq.slice(start, end), start: start + 1, end };
  }, starts, spread, '+', tally.forward);

  const ends = [];
  for (let e = o.minLen; e <= n; e++) ends.push(e);
  const reverseCandidates = screenCandidates((end, len) => {
    const start = end - len;
    if (start < 0) return null;
    return { oligo: reverseComplement(seq.slice(start, end)), start: start + 1, end };
  }, ends, spread, '-', tally.reverse);

  const pairs = [];
  for (const f of forwardCandidates) {
    for (const r of reverseCandidates) {
      if (r.start <= f.end) continue;              // primers must not overlap
      tally.pairing.examined++;
      const product = r.end - f.start + 1;
      if (product < o.minProduct || product > o.maxProduct) {
        tally.pairing.rejected.product = (tally.pairing.rejected.product ?? 0) + 1; continue;
      }
      const tmDiff = Math.abs(f.tm - r.tm);
      if (tmDiff > o.maxTmDiff) {
        tally.pairing.rejected.tmDiff = (tally.pairing.rejected.tmDiff ?? 0) + 1; continue;
      }
      const endCross = endComplementarity(f.seq, r.seq);
      if (endCross > o.maxEndComp) {
        tally.pairing.rejected.endDimer = (tally.pairing.rejected.endDimer ?? 0) + 1; continue;
      }
      pairs.push({
        forward: f,
        reverse: r,
        productSize: product,
        tmDiff,
        crossComp: complementarity(f.seq, r.seq),
        endCrossComp: endCross,
        ampliconGc: gcContent(seq.slice(f.start - 1, r.end)),
        amplicon: seq.slice(f.start - 1, r.end),
        penalty: f.penalty + r.penalty + tmDiff * 2
      });
    }
  }
  pairs.sort((a, b) => a.penalty - b.penalty);

  return {
    pairs: pairs.slice(0, o.maxPairs),
    forwardCandidates: forwardCandidates.slice(0, 50),
    reverseCandidates: reverseCandidates.slice(0, 50),
    diagnostics: tally,
    geometry: {
      templateLength: n, targetStart: null, targetEnd: null, targetLength: 0,
      beforeTarget: n, afterTarget: n,
      minProduct: o.minProduct, maxProduct: o.maxProduct,
      minLen: o.minLen, maxLen: o.maxLen, wholeTemplate: true
    },
    settings: o
  };
}
