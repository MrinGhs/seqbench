/**
 * Codon usage, RSCU and the Codon Adaptation Index.
 *
 * RSCU: Sharp PM, Tuohy TM & Mosurski KR (1986) Nucleic Acids Res 14:5125-5143.
 * CAI:  Sharp PM & Li WH (1987) Nucleic Acids Res 15:1281-1295.
 */
import { backTranscribe, clean } from './sequence.js';
import { GENETIC_CODES, AA3 } from './translate.js';

/**
 * Count codons in frame 1 of a coding sequence.
 * @param {string} seq
 * @returns {Record<string, number>}
 */
export function codonCounts(seq) {
  const s = backTranscribe(clean(seq));
  const counts = {};
  for (let i = 0; i + 3 <= s.length; i += 3) {
    const c = s.slice(i, i + 3);
    if (!/^[ACGT]{3}$/.test(c)) continue;
    counts[c] = (counts[c] || 0) + 1;
  }
  return counts;
}

/**
 * Codon-usage table with RSCU values.
 * RSCU_ij = X_ij / ((1/n_i) * sum_j X_ij) — 1.0 means no bias.
 * @param {string} seq
 * @param {number|string} [codeId=1]
 */
export function codonUsage(seq, codeId = 1) {
  const code = GENETIC_CODES[String(codeId)] || GENETIC_CODES['1'];
  const counts = codonCounts(seq);
  /** @type {Record<string, string[]>} */
  const byAa = {};
  for (const [codon, aa] of Object.entries(code.codons)) {
    (byAa[aa] = byAa[aa] || []).push(codon);
  }

  const total = Object.values(counts).reduce((a, b) => a + b, 0) || 1;
  const rows = [];
  for (const [aa, codons] of Object.entries(byAa)) {
    const sum = codons.reduce((acc, c) => acc + (counts[c] || 0), 0);
    const mean = sum / codons.length;
    for (const c of codons) {
      const obs = counts[c] || 0;
      rows.push({
        codon: c,
        aa,
        aa3: AA3[aa] ?? aa,
        count: obs,
        fractionOfAa: sum === 0 ? 0 : obs / sum,
        per1000: (obs / total) * 1000,
        rscu: mean === 0 ? 0 : obs / mean,
        synonymousFamilySize: codons.length
      });
    }
  }
  rows.sort((a, b) => (a.aa === b.aa ? a.codon.localeCompare(b.codon) : a.aa.localeCompare(b.aa)));
  return { rows, totalCodons: total, code: { id: code.id, name: code.name } };
}

/**
 * Relative adaptiveness weights (w) from a reference set's codon counts.
 * @param {Record<string, number>} referenceCounts
 * @param {number|string} [codeId=1]
 * @returns {Record<string, number>}
 */
export function relativeAdaptiveness(referenceCounts, codeId = 1) {
  const code = GENETIC_CODES[String(codeId)] || GENETIC_CODES['1'];
  const byAa = {};
  for (const [codon, aa] of Object.entries(code.codons)) (byAa[aa] = byAa[aa] || []).push(codon);
  const w = {};
  for (const [aa, codons] of Object.entries(byAa)) {
    const max = Math.max(...codons.map((c) => referenceCounts[c] || 0));
    for (const c of codons) {
      w[c] = max === 0 ? 0 : (referenceCounts[c] || 0) / max;
    }
  }
  return w;
}

/**
 * Codon Adaptation Index: geometric mean of relative adaptiveness over all
 * codons, excluding Met, Trp and terminators (single-member families).
 * @param {string} seq
 * @param {Record<string, number>} weights
 * @param {number|string} [codeId=1]
 */
export function cai(seq, weights, codeId = 1) {
  const code = GENETIC_CODES[String(codeId)] || GENETIC_CODES['1'];
  const counts = codonCounts(seq);
  let logSum = 0;
  let n = 0;
  for (const [codon, count] of Object.entries(counts)) {
    const aa = code.codons[codon];
    if (aa === '*' || aa === 'M' || aa === 'W') continue;
    const w = weights[codon];
    if (!w || w <= 0) continue;
    logSum += Math.log(w) * count;
    n += count;
  }
  return n === 0 ? NaN : Math.exp(logSum / n);
}

/**
 * Effective number of codons, Nc (Wright F 1990, Gene 87:23-29), with the
 * per-class detail needed to report the estimate honestly.
 *
 * Nc = 2 + 9/F2 + 1/F3 + 5/F4 + 3/F6, where Fk is the mean homozygosity of the
 * k-fold degenerate synonymous families. A class whose F cannot be estimated
 * (no amino acid of that class present, n < 2, or F <= 0 — which arises when a
 * family's codons are used perfectly evenly in a small sample) is imputed from
 * the mean of the classes that could be estimated, as is conventional. When no
 * class at all is estimable, Nc is undefined and NaN is returned.
 *
 * Nc is unreliable for short sequences: Wright's own treatment assumes enough
 * codons per family for the homozygosities to be meaningful, so `reliable` is
 * false below 100 codons or when any class had to be imputed.
 *
 * @param {string} seq
 * @param {number|string} [codeId=1]
 * @returns {{nc: number, classF: Record<number, number|null>, imputed: number[],
 *            nCodons: number, reliable: boolean}}
 */
export function ncDetails(seq, codeId = 1) {
  const code = GENETIC_CODES[String(codeId)] || GENETIC_CODES['1'];
  const counts = codonCounts(seq);
  const byAa = {};
  for (const [codon, aa] of Object.entries(code.codons)) (byAa[aa] = byAa[aa] || []).push(codon);

  /** @type {Record<number, number[]>} */
  const fByClass = {};
  let nCodons = 0;
  for (const [aa, codons] of Object.entries(byAa)) {
    if (aa === '*' || codons.length === 1) continue;
    const n = codons.reduce((acc, c) => acc + (counts[c] || 0), 0);
    nCodons += n;
    if (n < 2) continue;
    const sumP2 = codons.reduce((acc, c) => acc + ((counts[c] || 0) / n) ** 2, 0);
    const F = (n * sumP2 - 1) / (n - 1);
    if (!(F > 0)) continue;
    (fByClass[codons.length] = fByClass[codons.length] || []).push(F);
  }

  const meanF = (k) => {
    const arr = fByClass[k];
    return arr && arr.length ? arr.reduce((a, b) => a + b, 0) / arr.length : null;
  };
  /** @type {Record<number, number|null>} */
  const classF = { 2: meanF(2), 3: meanF(3), 4: meanF(4), 6: meanF(6) };

  const present = Object.values(classF).filter((v) => v !== null);
  if (present.length === 0) {
    return { nc: NaN, classF, imputed: [2, 3, 4, 6], nCodons, reliable: false };
  }
  const fallback = present.reduce((a, b) => a + b, 0) / present.length;
  const imputed = [];
  for (const k of [2, 3, 4, 6]) {
    if (classF[k] === null) { classF[k] = fallback; imputed.push(Number(k)); }
  }

  const nc = 2 + 9 / classF[2] + 1 / classF[3] + 5 / classF[4] + 3 / classF[6];
  return {
    nc: Math.min(61, nc),
    classF,
    imputed,
    nCodons,
    reliable: imputed.length === 0 && nCodons >= 100
  };
}

/**
 * Effective number of codons, Nc. Ranges 20 (maximal bias) to 61 (no bias).
 * See {@link ncDetails} for the per-class breakdown and reliability flag.
 * @param {string} seq
 * @param {number|string} [codeId=1]
 * @returns {number}
 */
export function effectiveNumberOfCodons(seq, codeId = 1) {
  return ncDetails(seq, codeId).nc;
}

/**
 * The published relative adaptiveness index for highly expressed *E. coli*
 * genes: Sharp PM & Li WH (1987) Nucleic Acids Res 15:1281-1295, Table 1.
 *
 * These are w values, each codon's usage relative to the most-used codon of
 * its synonymous family, so every family contains a codon at 1.0 and
 * `relativeAdaptiveness` returns them unchanged. Stop codons are absent from
 * the published index and are excluded from CAI by definition.
 *
 * This table previously held an unsourced set of codon *counts* described as
 * "after Sharp & Li 1987". The weights derived from it did not reproduce the
 * published index — w(CGC) 0.51 against 0.356, w(GCA) 0.70 against 0.586 —
 * so CAI values computed with it were not comparable with CAI as it is
 * reported in the literature or by EMBOSS and Biopython, which both ship this
 * index. Because CAI is defined only relative to its reference set, a
 * reference of uncertain provenance makes the statistic unreportable. The
 * published values are used instead and are pinned in the test suite.
 */
export const ECOLI_HIGH_EXPRESSION = Object.freeze({
  TTT: 0.296, TTC: 1, TTA: 0.02, TTG: 0.02,
  CTT: 0.042, CTC: 0.037, CTA: 0.007, CTG: 1,
  ATT: 0.185, ATC: 1, ATA: 0.003, ATG: 1,
  GTT: 1, GTC: 0.066, GTA: 0.495, GTG: 0.221,
  TCT: 1, TCC: 0.744, TCA: 0.077, TCG: 0.017,
  CCT: 0.07, CCC: 0.012, CCA: 0.135, CCG: 1,
  ACT: 0.965, ACC: 1, ACA: 0.076, ACG: 0.099,
  GCT: 1, GCC: 0.122, GCA: 0.586, GCG: 0.424,
  TAT: 0.239, TAC: 1, CAT: 0.291, CAC: 1,
  CAA: 0.124, CAG: 1, AAT: 0.051, AAC: 1,
  AAA: 1, AAG: 0.253, GAT: 0.434, GAC: 1,
  GAA: 1, GAG: 0.259, TGT: 0.5, TGC: 1, TGG: 1,
  CGT: 1, CGC: 0.356, CGA: 0.004, CGG: 0.004,
  AGT: 0.085, AGC: 0.41, AGA: 0.004, AGG: 0.002,
  GGT: 1, GGC: 0.724, GGA: 0.01, GGG: 0.019
});
