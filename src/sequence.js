/**
 * Core nucleotide sequence operations and composition statistics.
 */
import { COMPLEMENT } from './iupac.js';

/** Strip whitespace, digits and gaps; upper-case. */
export function clean(seq) {
  return String(seq).toUpperCase().replace(/[^A-Z*]/g, '');
}

/** DNA -> RNA. */
export function transcribe(seq) {
  return clean(seq).replace(/T/g, 'U');
}

/** RNA -> DNA. */
export function backTranscribe(seq) {
  return clean(seq).replace(/U/g, 'T');
}

/** Ambiguity-aware complement (does not reverse). */
export function complement(seq) {
  return clean(seq)
    .split('')
    .map((c) => COMPLEMENT[c] ?? 'N')
    .join('');
}

/** Ambiguity-aware reverse complement. */
export function reverseComplement(seq) {
  return complement(seq).split('').reverse().join('');
}

/** Reverse without complementing. */
export function reverse(seq) {
  return clean(seq).split('').reverse().join('');
}

/**
 * Per-character counts.
 * @param {string} seq
 * @returns {Record<string, number>}
 */
export function baseCounts(seq) {
  const counts = {};
  for (const c of clean(seq)) counts[c] = (counts[c] || 0) + 1;
  return counts;
}

/**
 * GC content as a percentage of A+C+G+T (ambiguous codes excluded from the
 * denominator, which is the convention used by EMBOSS `geecee`).
 * @param {string} seq
 * @returns {number} 0-100; NaN if no unambiguous bases.
 */
export function gcContent(seq) {
  const s = backTranscribe(seq);
  const gc = (s.match(/[GC]/g) || []).length;
  const at = (s.match(/[AT]/g) || []).length;
  const denom = gc + at;
  return denom === 0 ? NaN : (gc / denom) * 100;
}

/**
 * GC content at each codon position (GC1, GC2, GC3) for a coding sequence.
 * GC3 is a standard proxy for codon-usage bias.
 * @param {string} seq
 * @returns {{gc1: number, gc2: number, gc3: number}}
 */
export function gcByCodonPosition(seq) {
  const s = backTranscribe(seq);
  const pos = [[], [], []];
  for (let i = 0; i < s.length; i++) pos[i % 3].push(s[i]);
  const pct = (arr) => gcContent(arr.join(''));
  return { gc1: pct(pos[0]), gc2: pct(pos[1]), gc3: pct(pos[2]) };
}

/**
 * GC content in sliding windows — input for the GC-skew/GC-content plot.
 * @param {string} seq
 * @param {number} window
 * @param {number} step
 * @returns {{start: number, mid: number, gc: number, skew: number}[]}
 */
export function gcWindows(seq, window = 100, step = 10) {
  const s = backTranscribe(seq);
  const out = [];
  if (s.length < window) return out;
  for (let i = 0; i + window <= s.length; i += step) {
    const sub = s.slice(i, i + window);
    const g = (sub.match(/G/g) || []).length;
    const c = (sub.match(/C/g) || []).length;
    out.push({
      start: i + 1,
      mid: i + Math.floor(window / 2) + 1,
      gc: gcContent(sub),
      skew: g + c === 0 ? 0 : (g - c) / (g + c)
    });
  }
  return out;
}

// Average molecular weights (g/mol) of the in-chain nucleoside monophosphate
// residues: the free-acid nucleotide less one water, since each residue joins
// the chain by losing water. These are the values used by IDT's OligoAnalyzer
// and by OligoCalc.
const DNA_MW = { A: 313.21, C: 289.18, G: 329.21, T: 304.2, N: 308.95 };
const RNA_MW = { A: 329.21, C: 305.18, G: 345.21, U: 306.17, N: 321.44 };

/** Water, and metaphosphate removed with a 5'-phosphate (g/mol). */
const H2O = 18.02;
const HPO3 = 79.98;

/**
 * Molecular weight of an oligonucleotide (g/mol).
 *
 * A chain of n residues carries n - 1 phosphodiester bonds, so summing the
 * in-chain residue masses and restoring one water describes the 5'-phosphate,
 * 3'-OH form. Removing the terminal phosphate gives the 5'-OH form:
 *
 *   5'-phosphate : sum + H2O        = sum + 18.02
 *   5'-OH        : sum + H2O - HPO3 = sum - 61.96
 *
 * Standard phosphoramidite synthesis delivers a 5'-OH oligonucleotide, and
 * sum - 61.96 is accordingly the figure quoted by oligonucleotide suppliers
 * and by OligoCalc, so it is the default here. Pass `phosphorylated` for an
 * oligonucleotide carrying a 5'-phosphate, as delivered by a kinase or by
 * chemical phosphorylation.
 *
 * @param {string} seq
 * @param {{type?: "dna"|"rna", doubleStranded?: boolean, phosphorylated?: boolean}} [opts]
 */
export function molecularWeight(seq, opts = {}) {
  const { type = 'dna', doubleStranded = false, phosphorylated = false } = opts;
  const table = type === 'rna' ? RNA_MW : DNA_MW;
  const s = type === 'rna' ? transcribe(seq) : backTranscribe(seq);
  if (s.length === 0) return 0;
  const ends = phosphorylated ? H2O : H2O - HPO3;
  const strandMass = (x) => {
    let m = 0;
    for (const c of x) m += table[c] ?? table.N;
    return m + ends;
  };
  let mw = strandMass(s);
  if (doubleStranded) mw += strandMass(reverseComplement(s));
  return mw;
}

/**
 * Nanomoles per OD260 and µg per OD260, using nearest-neighbour-free
 * approximate extinction coefficients (Warshaw & Tinoco style additive model).
 */
const EXT_260 = { A: 15400, C: 7400, G: 11500, T: 8700, U: 9900, N: 10730 };

/** Molar extinction coefficient at 260 nm (L·mol⁻¹·cm⁻¹), additive model. */
export function extinctionCoefficient(seq, type = 'dna') {
  const s = type === 'rna' ? transcribe(seq) : backTranscribe(seq);
  let e = 0;
  for (const c of s) e += EXT_260[c] ?? EXT_260.N;
  return e;
}

/**
 * Composition summary used by the Overview panel.
 * @param {string} seq
 * @param {"dna"|"rna"} [type]
 */
export function compositionSummary(seq, type = 'dna') {
  const s = clean(seq);
  const counts = baseCounts(s);
  const unambiguous = (backTranscribe(s).match(/[ACGT]/g) || []).length;
  return {
    length: s.length,
    counts,
    gc: gcContent(s),
    gcPositions: gcByCodonPosition(s),
    ambiguousCount: s.length - unambiguous,
    molecularWeightSS: molecularWeight(s, { type }),
    molecularWeightDS: molecularWeight(s, { type, doubleStranded: true }),
    extinction260: extinctionCoefficient(s, type)
  };
}
