/**
 * Motif / pattern search: IUPAC consensus patterns, PROSITE-style protein
 * patterns, and plain regular expressions, on both strands.
 */
import { iupacToRegexSource, degeneracy } from './iupac.js';
import { backTranscribe, clean, reverseComplement } from './sequence.js';

/**
 * Translate a PROSITE pattern into a regex source.
 * e.g. "[AC]-x(2,3)-{DE}-G" -> "[AC].{2,3}[^DE]G"
 * @param {string} pattern
 */
export function prositeToRegexSource(pattern) {
  return pattern
    .replace(/\s+/g, '')
    .replace(/\.$/, '')
    .split('-')
    .map((tok) => {
      let t = tok;
      // The N- and C-terminal anchors are stripped before anything else and
      // re-attached afterwards. Translating them last left "<{P}" unconverted,
      // because the exclusion rule is anchored to the start of the token and
      // the "<" was still sitting there: an anchored PROSITE pattern compiled
      // to a regular expression that did not denote it.
      const anchorStart = t.startsWith('<');
      if (anchorStart) t = t.slice(1);
      const anchorEnd = t.endsWith('>');
      if (anchorEnd) t = t.slice(0, -1);
      t = t.replace(/^x/i, '.');
      t = t.replace(/^\{([^}]+)\}/, '[^$1]');
      t = t.replace(/^\[([^\]]+)\]/, '[$1]');
      t = t.replace(/\((\d+)(?:,(\d+))?\)/, (_, a, b) => (b ? `{${a},${b}}` : `{${a}}`));
      return `${anchorStart ? '^' : ''}${t}${anchorEnd ? '$' : ''}`;
    })
    .join('');
}

/**
 * @param {string} seq
 * @param {string} pattern
 * @param {Object} [opts]
 * @param {"iupac"|"regex"|"prosite"} [opts.syntax="iupac"]
 * @param {boolean} [opts.bothStrands=true]  Nucleotide only.
 * @param {boolean} [opts.overlapping=true]
 * @param {number} [opts.flank=10]  Context shown either side of a hit.
 * @returns {{hits: Array, degeneracy: number|null, regex: string}}
 */
export function findMotifs(seq, pattern, opts = {}) {
  const { syntax = 'iupac', bothStrands = true, overlapping = true, flank = 10 } = opts;
  const s = syntax === 'prosite' ? clean(seq) : backTranscribe(clean(seq));
  const n = s.length;

  let source;
  let deg = null;
  if (syntax === 'iupac') {
    source = iupacToRegexSource(pattern);
    deg = degeneracy(pattern);
  } else if (syntax === 'prosite') {
    source = prositeToRegexSource(pattern);
  } else {
    source = pattern;
  }

  const hits = [];
  const scan = (target, strand) => {
    const re = new RegExp(overlapping ? `(?=(${source}))` : source, 'gi');
    let m;
    let guard = 0;
    while ((m = re.exec(target)) !== null && guard++ < 2e5) {
      const matched = overlapping ? m[1] : m[0];
      if (matched === undefined) break;
      const idxOnTarget = m.index;
      const len = matched.length;
      const start = strand === '+' ? idxOnTarget + 1 : n - (idxOnTarget + len) + 1;
      hits.push({
        start,
        end: start + len - 1,
        strand,
        match: matched,
        context: contextOf(s, strand === '+' ? idxOnTarget : n - (idxOnTarget + len), len, flank)
      });
      if (overlapping) re.lastIndex = idxOnTarget + 1;
      else if (m.index === re.lastIndex) re.lastIndex++;
    }
  };

  scan(s, '+');
  if (bothStrands && syntax !== 'prosite') {
    const rc = reverseComplement(s);
    if (rc !== s) scan(rc, '-');
  }

  hits.sort((a, b) => a.start - b.start || a.strand.localeCompare(b.strand));
  return { hits, degeneracy: deg, regex: source };
}

function contextOf(s, idx, len, flank) {
  const from = Math.max(0, idx - flank);
  const to = Math.min(s.length, idx + len + flank);
  return {
    left: s.slice(from, idx),
    match: s.slice(idx, idx + len),
    right: s.slice(idx + len, to)
  };
}

/** Common patterns offered in the UI. */
export const PRESET_MOTIFS = Object.freeze([
  { label: 'TATA box (TATAWAWR)', pattern: 'TATAWAWR', syntax: 'iupac' },
  { label: 'CAAT box (GGCCAATCT)', pattern: 'GGCCAATCT', syntax: 'iupac' },
  { label: 'GC box / Sp1 (GGGGCGGGG)', pattern: 'GGGGCGGGG', syntax: 'iupac' },
  { label: 'Kozak (GCCRCCATGG)', pattern: 'GCCRCCATGG', syntax: 'iupac' },
  { label: 'Shine-Dalgarno (AGGAGG)', pattern: 'AGGAGG', syntax: 'iupac' },
  { label: 'Polyadenylation signal (AATAAA)', pattern: 'AATAAA', syntax: 'iupac' },
  { label: 'CpG dinucleotide', pattern: 'CG', syntax: 'iupac' },
  { label: 'E-box (CANNTG)', pattern: 'CANNTG', syntax: 'iupac' },
  { label: 'N-glycosylation site (PROSITE)', pattern: 'N-{P}-[ST]-{P}', syntax: 'prosite' },
  { label: 'Protein kinase C site (PROSITE)', pattern: '[ST]-x-[RK]', syntax: 'prosite' },
  { label: 'Nuclear localisation (classic bipartite)', pattern: '[KR]-[KR]-x(10,12)-[KR](3,5)', syntax: 'prosite' }
]);

/**
 * CpG island prediction (Gardiner-Garden & Frommer 1987, J Mol Biol 196:261-282):
 * window >= 200 bp, GC >= 50 %, observed/expected CpG >= 0.6.
 * @param {string} seq
 * @param {Object} [opts]
 */
export function cpgIslands(seq, opts = {}) {
  const { window = 200, step = 1, minGc = 50, minRatio = 0.6 } = opts;
  const s = backTranscribe(clean(seq));
  const raw = [];
  for (let i = 0; i + window <= s.length; i += step) {
    const sub = s.slice(i, i + window);
    const c = (sub.match(/C/g) || []).length;
    const g = (sub.match(/G/g) || []).length;
    const cg = (sub.match(/(?=CG)/g) || []).length;
    const gcPct = ((c + g) / window) * 100;
    const expected = (c * g) / window;
    const ratio = expected === 0 ? 0 : cg / expected;
    if (gcPct >= minGc && ratio >= minRatio) raw.push({ start: i + 1, end: i + window, gc: gcPct, obsExp: ratio });
  }
  // Merge overlapping windows into islands.
  const merged = [];
  for (const r of raw) {
    const last = merged[merged.length - 1];
    if (last && r.start <= last.end) last.end = Math.max(last.end, r.end);
    else merged.push({ start: r.start, end: r.end });
  }

  // Recompute the statistics over each merged island rather than combining
  // the per-window figures. Averaging the windows pairwise as they merge
  // weights the last window at one half, the one before at one quarter and so
  // on, so the result describes the island's trailing edge — which, being
  // adjacent to non-island sequence, always sits near the selection threshold.
  // The reported figures must describe the island itself.
  return merged.map((m) => {
    const sub = s.slice(m.start - 1, m.end);
    const len = sub.length;
    const c = (sub.match(/C/g) || []).length;
    const g = (sub.match(/G/g) || []).length;
    const cg = (sub.match(/(?=CG)/g) || []).length;
    const expected = (c * g) / len;
    return {
      start: m.start,
      end: m.end,
      length: len,
      gc: ((c + g) / len) * 100,
      obsExp: expected === 0 ? 0 : cg / expected
    };
  });
}
