/**
 * Oracle and differential tests.
 *
 * The tests in core.test.js check behaviour against hand-computed expectations.
 * The tests here are stronger: each checks the production implementation against
 * an *independent* source of truth — either a separately published quantity that
 * was not used to build the table under test, or a naive reference implementation
 * written from the textbook recurrence with no shared code.
 *
 * These are the checks that can be run with no network access and no external
 * tool installed. The comparisons that require EMBOSS, NEBcutter, ORFfinder,
 * IDT OligoAnalyzer or CodonW are specified in docs/validation-plan.md and are
 * run by hand.
 */
import test from 'node:test';
import assert from 'node:assert/strict';

import { tmNearestNeighbour } from '../src/thermo.js';
import { designPrimers, explainNoPairs, complementarity, endComplementarity } from '../src/primer.js';
import { prositeToRegexSource, findMotifs, cpgIslands, PRESET_MOTIFS } from '../src/motif.js';
import { align } from '../src/align.js';
import { BLOSUM62, EDNAFULL, MATRICES } from '../src/matrices.js';
import { ENZYMES, findSites, isPalindromic, digest } from '../src/restriction.js';
import { GENETIC_CODES, translate, gravy, proteinMolecularWeight, isoelectricPoint } from '../src/translate.js';
import { findOrfs } from '../src/orf.js';
import { codonUsage, cai, relativeAdaptiveness, ncDetails, ECOLI_HIGH_EXPRESSION } from '../src/codon.js';
import { reverseComplement, backTranscribe, molecularWeight, extinctionCoefficient } from '../src/sequence.js';
import { readFileSync } from 'node:fs';
import { parseFasta, toFasta, guessSequenceType } from '../src/fasta.js';
import { parseRange } from '../src/ui.js';
import { EXAMPLES } from '../src/examples.js';
import { IUPAC_DNA, COMPLEMENT, BASES_TO_IUPAC, iupacToRegexSource, matchesBase, degeneracy } from '../src/iupac.js';

/* ================================================================== */
/* Oracle 1: thermodynamic parameters against an independent published */
/*           quantity                                                  */
/* ================================================================== */

/*
 * src/thermo.js stores the SantaLucia (1998) dH and dS nearest-neighbour
 * parameters. That paper also publishes dG at 37 degC as a separate column.
 * Because dG37 = dH - T*dS is an identity, reproducing the published dG37
 * column from the stored dH and dS values is an independent check that both
 * were transcribed correctly: a typo in either would break the identity.
 *
 * Published dG37 values, SantaLucia J Jr (1998) PNAS 95:1460-1465, Table 1
 * (unified parameters), kcal/mol.
 */
const PUBLISHED_DG37 = Object.freeze({
  AA: -1.00, AT: -0.88, TA: -0.58, CA: -1.45, GT: -1.44,
  CT: -1.28, GA: -1.30, CG: -2.17, GC: -2.24, GG: -1.84
});
const PUBLISHED_DG37_INIT = Object.freeze({ GC: 0.98, AT: 1.03 });

const T37 = 310.15; // K
const dG37 = (dH, dS) => dH - (T37 * dS) / 1000;

/**
 * Recover a single nearest-neighbour pair's dH and dS from the public API, by
 * differencing two duplexes that differ by exactly that one stack. This tests
 * the values as the production code actually applies them, not a copy of the
 * table.
 */
function stackParams(pair) {
  // A duplex of n copies of the stack, minus (n-1) copies, isolates one stack
  // only if the flanking initiation terms cancel — so difference two lengths
  // of the same homo-stack run instead.
  const base = pair[0];
  const make = (k) => base + pair[1].repeat(k);
  const a = tmNearestNeighbour(make(2), { na: 50 });
  const b = tmNearestNeighbour(make(1), { na: 50 });
  return { dH: a.dH - b.dH, dS: null, raw: { a, b } };
}

test('ORACLE: nearest-neighbour dH/dS reproduce the published dG37 column', () => {
  // SantaLucia [9] publishes dG°37 alongside dH° and dS°, and the three are
  // related by dG = dH - T*dS. The code stores only dH and dS, so the dG column
  // is an independent quantity: reproducing it checks every stored parameter
  // against a number the code does not hold.
  //
  // Each stack is recovered from the duplex consisting of that stack alone,
  // by removing the terms the API adds: the two initiation terms, the salt
  // correction, and - for a self-complementary dinucleotide such as AT, CG or
  // GC - SantaLucia's symmetry correction.
  const worst = { pair: null, diff: 0 };

  for (const [pair, published] of Object.entries(PUBLISHED_DG37)) {
    const [x, y] = pair.split('');
    const single = tmNearestNeighbour(pair, { na: 50 });

    const initH = (c) => (c === 'G' || c === 'C' ? 0.1 : 2.3);
    const initS = (c) => (c === 'G' || c === 'C' ? -2.8 : 4.1);
    const saltTerm = 0.368 * (pair.length - 1) * Math.log(50 / 1000);
    const symTerm = single.selfComplementary ? -1.4 : 0;

    const stackH = single.dH - initH(x) - initH(y);
    const stackS = single.dS - symTerm - saltTerm - initS(x) - initS(y);

    const derived = dG37(stackH, stackS);
    const diff = Math.abs(derived - published);
    if (diff > worst.diff) { worst.pair = pair; worst.diff = diff; }
    assert.ok(
      diff < 0.02,
      `stack ${pair}: dG37 from stored dH/dS is ${derived.toFixed(3)}, published ${published}`
    );
  }
  assert.ok(worst.diff < 0.02, `worst stack ${worst.pair} deviates by ${worst.diff.toFixed(3)} kcal/mol`);
});

test('ORACLE: initiation terms reproduce the published dG37 initiation values', () => {
  for (const [end, published] of Object.entries(PUBLISHED_DG37_INIT)) {
    const dH = end === 'GC' ? 0.1 : 2.3;
    const dS = end === 'GC' ? -2.8 : 4.1;
    const derived = dG37(dH, dS);
    assert.ok(
      Math.abs(derived - published) <= 0.03,
      `init with terminal ${end}: derived ${derived.toFixed(3)} vs published ${published.toFixed(2)}`
    );
  }
});

test('ORACLE: nearest-neighbour table is reverse-complement symmetric', () => {
  // A stack and its reverse complement describe the same physical base-pair
  // stack read from the other strand, so they must carry identical parameters.
  // A single transposed digit in the table breaks this.
  const bases = ['A', 'C', 'G', 'T'];
  for (const a of bases) {
    for (const b of bases) {
      const fwd = a + b;
      const rev = reverseComplement(fwd);
      const f = tmNearestNeighbour(fwd + fwd[0], { na: 50 });
      const r = tmNearestNeighbour(reverseComplement(fwd + fwd[0]), { na: 50 });
      assert.ok(
        Math.abs(f.dH - r.dH) < 1e-9,
        `${fwd} and its reverse complement ${rev} give different dH (${f.dH} vs ${r.dH})`
      );
      assert.ok(Math.abs(f.tm - r.tm) < 1e-9, `${fwd}: Tm not strand-symmetric`);
    }
  }
});

test('ORACLE: Tm of a duplex equals Tm of its reverse complement', () => {
  for (const s of ['GTCTCGACTTGCATAGCTAG', 'ATGGTGCATCTGACTCCTGA', 'CCCGGGAAATTTCCCGGGAA']) {
    const a = tmNearestNeighbour(s, { na: 50, mg: 1.5 }).tm;
    const b = tmNearestNeighbour(reverseComplement(s), { na: 50, mg: 1.5 }).tm;
    assert.ok(Math.abs(a - b) < 1e-9, `${s}: ${a} vs ${b} for reverse complement`);
  }
});

/* ================================================================== */
/* Oracle 2: alignment against a naive textbook implementation         */
/* ================================================================== */

/**
 * Naive Gotoh affine-gap global alignment, written directly from the textbook
 * recurrence with no code shared with src/align.js. Returns the optimal score.
 * O(mn) but allocates plainly and makes no attempt at efficiency.
 */
function naiveGlobalScore(a, b, sub, gapOpen, gapExtend) {
  const m = a.length;
  const n = b.length;
  const NEG = -Infinity;
  const M = Array.from({ length: m + 1 }, () => new Array(n + 1).fill(NEG));
  const X = Array.from({ length: m + 1 }, () => new Array(n + 1).fill(NEG)); // gap in b
  const Y = Array.from({ length: m + 1 }, () => new Array(n + 1).fill(NEG)); // gap in a

  M[0][0] = 0;
  for (let i = 1; i <= m; i++) X[i][0] = -gapOpen - (i - 1) * gapExtend;
  for (let j = 1; j <= n; j++) Y[0][j] = -gapOpen - (j - 1) * gapExtend;

  for (let i = 1; i <= m; i++) {
    for (let j = 1; j <= n; j++) {
      const s = sub(a[i - 1], b[j - 1]);
      M[i][j] = Math.max(M[i - 1][j - 1], X[i - 1][j - 1], Y[i - 1][j - 1]) + s;
      X[i][j] = Math.max(M[i - 1][j] - gapOpen, X[i - 1][j] - gapExtend);
      Y[i][j] = Math.max(M[i][j - 1] - gapOpen, Y[i][j - 1] - gapExtend);
    }
  }
  return Math.max(M[m][n], X[m][n], Y[m][n]);
}

/** Naive Smith-Waterman affine local alignment score. */
function naiveLocalScore(a, b, sub, gapOpen, gapExtend) {
  const m = a.length;
  const n = b.length;
  const NEG = -Infinity;
  const M = Array.from({ length: m + 1 }, () => new Array(n + 1).fill(0));
  const X = Array.from({ length: m + 1 }, () => new Array(n + 1).fill(NEG));
  const Y = Array.from({ length: m + 1 }, () => new Array(n + 1).fill(NEG));
  let best = 0;
  for (let i = 1; i <= m; i++) {
    for (let j = 1; j <= n; j++) {
      const s = sub(a[i - 1], b[j - 1]);
      M[i][j] = Math.max(0, Math.max(M[i - 1][j - 1], X[i - 1][j - 1], Y[i - 1][j - 1]) + s);
      X[i][j] = Math.max(M[i - 1][j] - gapOpen, X[i - 1][j] - gapExtend);
      Y[i][j] = Math.max(M[i][j - 1] - gapOpen, Y[i][j - 1] - gapExtend);
      best = Math.max(best, M[i][j]);
    }
  }
  return best;
}

const ednaSub = (x, y) => {
  const r = EDNAFULL[x];
  const v = r ? r[y] : undefined;
  return v === undefined ? -4 : v;
};
const blosumSub = (x, y) => {
  const r = BLOSUM62[x];
  const v = r ? r[y] : undefined;
  return v === undefined ? -1 : v;
};

/** Deterministic pseudo-random sequence generator, so failures reproduce. */
function prng(seed) {
  let x = seed >>> 0;
  return () => {
    x = (Math.imul(x, 1103515245) + 12345) >>> 0;
    return (x >>> 16) / 65536;
  };
}
function randSeq(len, alphabet, rnd) {
  let s = '';
  for (let i = 0; i < len; i++) s += alphabet[Math.floor(rnd() * alphabet.length)];
  return s;
}

test('ORACLE: global alignment score matches a naive Gotoh implementation (200 random DNA pairs)', () => {
  const rnd = prng(20261228);
  const gapOpen = 10;
  const gapExtend = 0.5;
  let checked = 0;
  for (let t = 0; t < 200; t++) {
    const a = randSeq(1 + Math.floor(rnd() * 14), 'ACGT', rnd);
    const b = randSeq(1 + Math.floor(rnd() * 14), 'ACGT', rnd);
    const mine = align(a, b, { mode: 'global', matrix: 'EDNAFULL', gapOpen, gapExtend }).score;
    const naive = naiveGlobalScore(a, b, ednaSub, gapOpen, gapExtend);
    assert.ok(
      Math.abs(mine - naive) < 1e-9,
      `global mismatch for a="${a}" b="${b}": align=${mine} naive=${naive}`
    );
    checked++;
  }
  assert.equal(checked, 200);
});

test('ORACLE: local alignment score matches a naive Smith-Waterman (200 random DNA pairs)', () => {
  const rnd = prng(815);
  const gapOpen = 10;
  const gapExtend = 0.5;
  for (let t = 0; t < 200; t++) {
    const a = randSeq(1 + Math.floor(rnd() * 14), 'ACGT', rnd);
    const b = randSeq(1 + Math.floor(rnd() * 14), 'ACGT', rnd);
    const mine = align(a, b, { mode: 'local', matrix: 'EDNAFULL', gapOpen, gapExtend }).score;
    const naive = naiveLocalScore(a, b, ednaSub, gapOpen, gapExtend);
    assert.ok(
      Math.abs(mine - naive) < 1e-9,
      `local mismatch for a="${a}" b="${b}": align=${mine} naive=${naive}`
    );
  }
});

test('ORACLE: protein global alignment matches the naive implementation under BLOSUM62', () => {
  const rnd = prng(62);
  const AA = 'ACDEFGHIKLMNPQRSTVWY';
  for (let t = 0; t < 120; t++) {
    const a = randSeq(1 + Math.floor(rnd() * 12), AA, rnd);
    const b = randSeq(1 + Math.floor(rnd() * 12), AA, rnd);
    const mine = align(a, b, { mode: 'global', matrix: 'BLOSUM62', gapOpen: 11, gapExtend: 1 }).score;
    const naive = naiveGlobalScore(a, b, blosumSub, 11, 1);
    assert.ok(
      Math.abs(mine - naive) < 1e-9,
      `protein global mismatch for a="${a}" b="${b}": align=${mine} naive=${naive}`
    );
  }
});

test('ORACLE: the reported alignment strings actually achieve the reported score', () => {
  // A correct score with an inconsistent traceback is a real and easily missed
  // defect: recompute the score directly from the emitted alignment columns.
  const rnd = prng(99);
  const gapOpen = 10;
  const gapExtend = 0.5;
  for (let t = 0; t < 150; t++) {
    const a = randSeq(2 + Math.floor(rnd() * 16), 'ACGT', rnd);
    const b = randSeq(2 + Math.floor(rnd() * 16), 'ACGT', rnd);
    const r = align(a, b, { mode: 'global', matrix: 'EDNAFULL', gapOpen, gapExtend });

    assert.equal(r.alignedA.length, r.alignedB.length, 'aligned strings differ in length');
    assert.equal(r.alignedA.replace(/-/g, ''), a, 'alignedA does not reconstruct input A');
    assert.equal(r.alignedB.replace(/-/g, ''), b, 'alignedB does not reconstruct input B');

    let score = 0;
    let inGapA = false;
    let inGapB = false;
    for (let i = 0; i < r.alignedA.length; i++) {
      const x = r.alignedA[i];
      const y = r.alignedB[i];
      assert.ok(!(x === '-' && y === '-'), 'alignment contains a gap-gap column');
      if (y === '-') {
        score -= inGapB ? gapExtend : gapOpen;
        inGapB = true; inGapA = false;
      } else if (x === '-') {
        score -= inGapA ? gapExtend : gapOpen;
        inGapA = true; inGapB = false;
      } else {
        score += ednaSub(x, y);
        inGapA = false; inGapB = false;
      }
    }
    assert.ok(
      Math.abs(score - r.score) < 1e-9,
      `traceback inconsistent for a="${a}" b="${b}": reported ${r.score}, alignment scores ${score}\n${r.alignedA}\n${r.alignedB}`
    );
  }
});

test('ORACLE: affine gaps with open == extend reduce to linear gap penalties', () => {
  // Independent cross-check of the affine machinery against the simple
  // three-term recurrence, which has no gap-state bookkeeping to get wrong.
  const linear = (a, b, g) => {
    const m = a.length;
    const n = b.length;
    const D = Array.from({ length: m + 1 }, () => new Array(n + 1).fill(0));
    for (let i = 1; i <= m; i++) D[i][0] = -i * g;
    for (let j = 1; j <= n; j++) D[0][j] = -j * g;
    for (let i = 1; i <= m; i++) {
      for (let j = 1; j <= n; j++) {
        D[i][j] = Math.max(
          D[i - 1][j - 1] + ednaSub(a[i - 1], b[j - 1]),
          D[i - 1][j] - g,
          D[i][j - 1] - g
        );
      }
    }
    return D[m][n];
  };
  const rnd = prng(7);
  for (let t = 0; t < 120; t++) {
    const a = randSeq(1 + Math.floor(rnd() * 12), 'ACGT', rnd);
    const b = randSeq(1 + Math.floor(rnd() * 12), 'ACGT', rnd);
    const mine = align(a, b, { mode: 'global', matrix: 'EDNAFULL', gapOpen: 3, gapExtend: 3 }).score;
    assert.ok(
      Math.abs(mine - linear(a, b, 3)) < 1e-9,
      `affine(open=extend=3) != linear(3) for a="${a}" b="${b}": ${mine} vs ${linear(a, b, 3)}`
    );
  }
});

/**
 * Canonical NUC.4.4 (EDNAFULL), the full 15 x 15 matrix as published by NCBI
 * and shipped with EMBOSS. Transcribed here independently of src/matrices.js,
 * which stores only the lower triangle, so that a transposed or mistyped cell
 * in either copy is caught. This check found exactly such an error during
 * development: R/S was -4 instead of -2.
 */
const NUC44_ORDER = 'ATGCSWRYKMBVHDN'.split('');
const NUC44 = `
 5 -4 -4 -4 -4  1  1 -4 -4  1 -4 -1 -1 -1 -2
-4  5 -4 -4 -4  1 -4  1  1 -4 -1 -4 -1 -1 -2
-4 -4  5 -4  1 -4  1 -4  1 -4 -1 -1 -4 -1 -2
-4 -4 -4  5  1 -4 -4  1 -4  1 -1 -1 -1 -4 -2
-4 -4  1  1 -1 -4 -2 -2 -2 -2 -1 -1 -3 -3 -1
 1  1 -4 -4 -4 -1 -2 -2 -2 -2 -3 -3 -1 -1 -1
 1 -4  1 -4 -2 -2 -1 -4 -2 -2 -3 -1 -3 -1 -1
-4  1 -4  1 -2 -2 -4 -1 -2 -2 -1 -3 -1 -3 -1
-4  1  1 -4 -2 -2 -2 -2 -1 -4 -1 -3 -3 -1 -1
 1 -4 -4  1 -2 -2 -2 -2 -4 -1 -3 -1 -1 -3 -1
-4 -1 -1 -1 -1 -3 -3 -1 -1 -3 -1 -2 -2 -2 -1
-1 -4 -1 -1 -1 -3 -1 -3 -3 -1 -2 -1 -2 -2 -1
-1 -1 -4 -1 -3 -1 -3 -1 -3 -1 -2 -2 -1 -2 -1
-1 -1 -1 -4 -3 -1 -1 -3 -1 -3 -2 -2 -2 -1 -1
-2 -2 -2 -2 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1
`.trim().split('\n').map((r) => r.trim().split(/\s+/).map(Number));

test('ORACLE: EDNAFULL matches the canonical NUC.4.4 matrix cell for cell', () => {
  let compared = 0;
  for (let i = 0; i < NUC44_ORDER.length; i++) {
    for (let j = 0; j < NUC44_ORDER.length; j++) {
      const a = NUC44_ORDER[i];
      const b = NUC44_ORDER[j];
      assert.equal(
        EDNAFULL[a][b], NUC44[i][j],
        `EDNAFULL[${a}][${b}] = ${EDNAFULL[a][b]}, canonical NUC.4.4 = ${NUC44[i][j]}`
      );
      compared++;
    }
  }
  assert.equal(compared, 225);
});

test('ORACLE: substitution matrices are symmetric and self-consistent', () => {
  for (const [name, m] of [['BLOSUM62', BLOSUM62], ['EDNAFULL', EDNAFULL]]) {
    const keys = Object.keys(m);
    for (const a of keys) {
      for (const b of keys) {
        assert.equal(m[a][b], m[b][a], `${name} is asymmetric at ${a}/${b}`);
      }
    }
    // Only unambiguous symbols are required to score positively against
    // themselves. In NUC.4.4 an ambiguity code legitimately scores negatively
    // against itself (S/S = -1): matching two ambiguous positions is not
    // evidence of identity. The same applies to B, Z and X in BLOSUM62.
    const unambiguous = name === 'EDNAFULL' ? 'ACGT' : 'ARNDCQEGHILKMFPSTWYV';
    for (const a of keys) {
      if (!unambiguous.includes(a)) continue;
      assert.ok(m[a][a] > 0, `${name}: self-score for ${a} should be positive, got ${m[a][a]}`);
    }
  }
  for (const [key, preset] of Object.entries(MATRICES)) {
    assert.ok(preset.gapOpen > 0 && preset.gapExtend > 0, `${key}: gap penalties must be positive`);
    assert.ok(preset.gapOpen >= preset.gapExtend, `${key}: gap open should be >= extend`);
  }
});

/* ================================================================== */
/* Oracle 3: restriction search against a naive scanner                */
/* ================================================================== */

/** Naive site finder: character-by-character IUPAC comparison, no regex. */
function naiveFindSites(seq, enz, circular = false) {
  const s = backTranscribe(seq.toUpperCase());
  const n = s.length;
  const target = circular && n > enz.site.length ? s + s.slice(0, enz.site.length - 1) : s;
  const hits = [];
  const matchAt = (pattern, at) => {
    for (let k = 0; k < pattern.length; k++) {
      const allowed = IUPAC_DNA[pattern[k]];
      if (!allowed || !allowed.includes(target[at + k])) return false;
    }
    return true;
  };
  const patterns = isPalindromic(enz.site)
    ? [[enz.site, '+']]
    : [[enz.site, '+'], [reverseComplement(enz.site), '-']];
  for (const [pat, strand] of patterns) {
    for (let i = 0; i + pat.length <= target.length; i++) {
      if (i >= n) break;
      if (matchAt(pat, i)) hits.push({ position: i + 1, strand });
    }
  }
  return hits.sort((a, b) => a.position - b.position || a.strand.localeCompare(b.strand));
}

test('ORACLE: regex site search matches a naive IUPAC scanner for every enzyme', () => {
  const rnd = prng(31337);
  const sequences = [
    randSeq(400, 'ACGT', rnd),
    randSeq(400, 'ACGT', rnd),
    randSeq(200, 'AT', rnd),
    randSeq(200, 'GC', rnd),
    // a sequence deliberately seeded with every recognition site
    ENZYMES.map((e) => e.site.replace(/[^ACGT]/g, 'A')).join('TT')
  ];
  let comparisons = 0;
  for (const seq of sequences) {
    for (const enz of ENZYMES) {
      const mine = findSites(seq, enz).map((h) => `${h.strand}${h.position}`).sort();
      const naive = naiveFindSites(seq, enz).map((h) => `${h.strand}${h.position}`).sort();
      assert.deepEqual(
        mine, naive,
        `${enz.name} (${enz.site}) disagrees with the naive scanner`
      );
      comparisons++;
    }
  }
  assert.equal(comparisons, sequences.length * ENZYMES.length);
});

test('ORACLE: circular site search matches the naive scanner across the origin', () => {
  const rnd = prng(5150);
  const seq = randSeq(300, 'ACGT', rnd);
  for (const enz of ENZYMES) {
    const mine = findSites(seq, enz, true).map((h) => `${h.strand}${h.position}`).sort();
    const naive = naiveFindSites(seq, enz, true).map((h) => `${h.strand}${h.position}`).sort();
    assert.deepEqual(mine, naive, `${enz.name}: circular search disagrees with naive scanner`);
  }
});

/**
 * REBASE reference values for every enzyme in the panel: [site, cut5, cut3].
 *
 * Derived from the REBASE EMBOSS files version 404 (2024) as distributed in
 * Biopython's Bio/Restriction/Restriction_Dictionary.py, which is generated
 * directly from REBASE and carries no hand transcription. Biopython records a
 * cut as (fst5, fst3), the top-strand cut counted from the first base of the
 * recognition site and the bottom-strand cut counted from its last base; the
 * values below are converted to this project's convention, both offsets
 * counted from the first base, as cut5 = fst5 and cut3 = site.length + fst3.
 * The conversion was calibrated against enzymes whose cleavage is unambiguous
 * and spans every class present: blunt (SmaI), 5' overhang (EcoRI), 3'
 * overhang (AatII), interrupted palindrome (BglI, SfiI) and type IIS (BbsI).
 *
 * This pins the panel so that a mistyped cut offset - which produces a
 * plausible fragment pattern rather than an error, and which the naive-scanner
 * oracle above cannot detect because it checks only where sites are, not where
 * they are cut - cannot reach a user.
 */
const REBASE_404 = Object.freeze({
  AatII: ['GACGTC', 5, 1],
  AccI: ['GTMKAC', 2, 4],
  AclI: ['AACGTT', 2, 4],
  AfeI: ['AGCGCT', 3, 3],
  AflII: ['CTTAAG', 1, 5],
  AgeI: ['ACCGGT', 1, 5],
  ApaI: ['GGGCCC', 5, 1],
  ApaLI: ['GTGCAC', 1, 5],
  AscI: ['GGCGCGCC', 2, 6],
  AseI: ['ATTAAT', 2, 4],
  AvrII: ['CCTAGG', 1, 5],
  BamHI: ['GGATCC', 1, 5],
  BbsI: ['GAAGAC', 8, 12],
  BclI: ['TGATCA', 1, 5],
  BglI: ['GCCNNNNNGGC', 7, 4],
  BglII: ['AGATCT', 1, 5],
  BsaI: ['GGTCTC', 7, 11],
  BsmBI: ['CGTCTC', 7, 11],
  BspEI: ['TCCGGA', 1, 5],
  BsrGI: ['TGTACA', 1, 5],
  BssHII: ['GCGCGC', 1, 5],
  BstEII: ['GGTNACC', 1, 6],
  BstXI: ['CCANNNNNNTGG', 8, 4],
  ClaI: ['ATCGAT', 2, 4],
  DpnI: ['GATC', 2, 2],
  DraI: ['TTTAAA', 3, 3],
  EagI: ['CGGCCG', 1, 5],
  EcoRI: ['GAATTC', 1, 5],
  EcoRV: ['GATATC', 3, 3],
  FseI: ['GGCCGGCC', 6, 2],
  FspI: ['TGCGCA', 3, 3],
  HaeIII: ['GGCC', 2, 2],
  HhaI: ['GCGC', 3, 1],
  HincII: ['GTYRAC', 3, 3],
  HindIII: ['AAGCTT', 1, 5],
  HinfI: ['GANTC', 1, 4],
  HpaI: ['GTTAAC', 3, 3],
  HpaII: ['CCGG', 1, 3],
  KpnI: ['GGTACC', 5, 1],
  MfeI: ['CAATTG', 1, 5],
  MluI: ['ACGCGT', 1, 5],
  MscI: ['TGGCCA', 3, 3],
  MseI: ['TTAA', 1, 3],
  NaeI: ['GCCGGC', 3, 3],
  NarI: ['GGCGCC', 2, 4],
  NcoI: ['CCATGG', 1, 5],
  NdeI: ['CATATG', 2, 4],
  NheI: ['GCTAGC', 1, 5],
  NotI: ['GCGGCCGC', 2, 6],
  NruI: ['TCGCGA', 3, 3],
  NsiI: ['ATGCAT', 5, 1],
  PacI: ['TTAATTAA', 5, 3],
  PmeI: ['GTTTAAAC', 4, 4],
  PmlI: ['CACGTG', 3, 3],
  PstI: ['CTGCAG', 5, 1],
  PvuI: ['CGATCG', 4, 2],
  PvuII: ['CAGCTG', 3, 3],
  SacI: ['GAGCTC', 5, 1],
  SacII: ['CCGCGG', 4, 2],
  SalI: ['GTCGAC', 1, 5],
  SbfI: ['CCTGCAGG', 6, 2],
  ScaI: ['AGTACT', 3, 3],
  SfiI: ['GGCCNNNNNGGCC', 8, 5],
  SmaI: ['CCCGGG', 3, 3],
  SnaBI: ['TACGTA', 3, 3],
  SpeI: ['ACTAGT', 1, 5],
  SphI: ['GCATGC', 5, 1],
  SspI: ['AATATT', 3, 3],
  StuI: ['AGGCCT', 3, 3],
  StyI: ['CCWWGG', 1, 5],
  SwaI: ['ATTTAAAT', 4, 4],
  TaqI: ['TCGA', 1, 3],
  XbaI: ['TCTAGA', 1, 5],
  XhoI: ['CTCGAG', 1, 5],
  XmaI: ['CCCGGG', 1, 5]
});

test('ORACLE: every enzyme matches its REBASE record, site and both cut offsets', () => {
  const names = Object.keys(REBASE_404);
  assert.equal(
    ENZYMES.length, names.length,
    'the panel and the REBASE fixture have drifted apart in size'
  );
  for (const enz of ENZYMES) {
    const rec = REBASE_404[enz.name];
    assert.ok(rec, `${enz.name} has no REBASE reference entry`);
    const [site, cut5, cut3] = rec;
    assert.equal(enz.site, site, `${enz.name}: recognition site`);
    assert.equal(enz.cut5, cut5, `${enz.name}: top-strand cut offset`);
    assert.equal(enz.cut3, cut3, `${enz.name}: bottom-strand cut offset`);
  }
});

test('ORACLE: isoschizomer and neoschizomer annotations agree with the cut offsets', () => {
  // An isoschizomer shares the recognition sequence AND the cut position; a
  // neoschizomer shares the sequence but cuts elsewhere. Conflating the two is
  // a substantive error for a cloning tool, because neoschizomers leave
  // different ends - SmaI gives blunt ends, XmaI a 5' overhang.
  // Partners that are referenced by an annotation but are not themselves in the
  // panel, with their REBASE 404 values.
  const OFF_PANEL = Object.freeze({
    MspI: ['CCGG', 1, 3]
  });
  const byName = new Map(ENZYMES.map((e) => [e.name, e]));
  const lookup = (n) => {
    if (byName.has(n)) return byName.get(n);
    const rec = REBASE_404[n] || OFF_PANEL[n];
    return rec ? { name: n, site: rec[0], cut5: rec[1], cut3: rec[2] } : null;
  };

  for (const enz of ENZYMES) {
    for (const partner of enz.isoschizomers || []) {
      const p = lookup(partner);
      assert.ok(p, `${enz.name}: unknown isoschizomer ${partner}`);
      assert.equal(p.site, enz.site, `${enz.name}/${partner}: isoschizomers must share a site`);
      assert.ok(
        p.cut5 === enz.cut5 && p.cut3 === enz.cut3,
        `${enz.name}/${partner} are listed as isoschizomers but cut differently ` +
        `(${enz.cut5}/${enz.cut3} vs ${p.cut5}/${p.cut3}); they are neoschizomers`
      );
    }
    for (const partner of enz.neoschizomers || []) {
      const p = lookup(partner);
      assert.ok(p, `${enz.name}: unknown neoschizomer ${partner}`);
      assert.equal(p.site, enz.site, `${enz.name}/${partner}: neoschizomers must share a site`);
      assert.ok(
        p.cut5 !== enz.cut5 || p.cut3 !== enz.cut3,
        `${enz.name}/${partner} are listed as neoschizomers but cut identically; ` +
        'they are isoschizomers'
      );
    }
  }

  // Any two panel members sharing a site must be annotated as one or the other.
  const bySite = new Map();
  for (const e of ENZYMES) {
    if (!bySite.has(e.site)) bySite.set(e.site, []);
    bySite.get(e.site).push(e);
  }
  for (const [site, group] of bySite) {
    if (group.length < 2) continue;
    for (const e of group) {
      const others = group.filter((o) => o !== e).map((o) => o.name);
      const annotated = [...(e.isoschizomers || []), ...(e.neoschizomers || [])];
      for (const o of others) {
        assert.ok(
          annotated.includes(o),
          `${e.name} and ${o} share the site ${site} but ${e.name} does not list ${o}`
        );
      }
    }
  }
});

test('ORACLE: every enzyme finds its own recognition site at a known position', () => {
  for (const enz of ENZYMES) {
    // Replace ambiguity codes with a concrete base each code permits.
    const concrete = enz.site.split('').map((c) => IUPAC_DNA[c][0]).join('');
    const seq = 'TTTTTTTTTT' + concrete + 'TTTTTTTTTT';
    const hits = findSites(seq, enz);
    assert.ok(
      hits.some((hp) => hp.position === 11),
      `${enz.name} (${enz.site}) failed to find its own site at position 11 in ${seq}`
    );
  }
});

test('ORACLE: cutting is strand-symmetric under reverse complement', () => {
  // Physical invariant, independent of the implementation. A duplex has no
  // privileged strand: the top strand of S is the bottom strand of
  // reverseComplement(S). So for a molecule of length n, every top-strand cut
  // at coordinate c in S must appear as a bottom-strand cut at coordinate
  // n - c in its reverse complement, and vice versa.
  //
  // This is the only check that constrains the minus-strand branch of
  // findSites, which is exercised solely by non-palindromic enzymes.
  const rnd = prng(4242);
  const sequences = [
    randSeq(300, 'ACGT', rnd),
    randSeq(300, 'ACGT', rnd),
    // seeded with both orientations of every non-palindromic site
    ENZYMES.filter((e) => !isPalindromic(e.site))
      .flatMap((e) => [e.site, reverseComplement(e.site)])
      .map((x) => x.replace(/[^ACGT]/g, 'A'))
      .join('TTTTTTTTTTTT')
  ];

  for (const seq of sequences) {
    const n = seq.length;
    const rc = reverseComplement(seq);
    for (const enz of ENZYMES) {
      const fwd = findSites(seq, enz);
      const rev = findSites(rc, enz);

      const fwdTop = fwd.map((h) => h.cutTop).sort((a, b) => a - b);
      const fwdBot = fwd.map((h) => h.cutBottom).sort((a, b) => a - b);
      const revTop = rev.map((h) => h.cutTop).sort((a, b) => a - b);
      const revBot = rev.map((h) => h.cutBottom).sort((a, b) => a - b);

      // top cuts of S  <->  bottom cuts of revcomp(S), mirrored
      assert.deepEqual(
        fwdTop, revBot.map((c) => n - c).sort((a, b) => a - b),
        `${enz.name} (${enz.site}): top-strand cuts are not the mirror of the ` +
        'bottom-strand cuts of the reverse complement'
      );
      assert.deepEqual(
        fwdBot, revTop.map((c) => n - c).sort((a, b) => a - b),
        `${enz.name} (${enz.site}): bottom-strand cuts are not the mirror of the ` +
        'top-strand cuts of the reverse complement'
      );
    }
  }
});

test('ORACLE: minus-strand cut coordinates follow from the enzyme frame', () => {
  // For a site found on the minus strand at top-strand index idx, the enzyme
  // reads its own site 5'->3' leftwards in top coordinates, starting at
  // idx + L. An enzyme-frame offset p therefore maps to top coordinate
  // idx + L - p. The enzyme's own top-strand cut (cut5) falls on OUR bottom
  // strand, and its bottom-strand cut (cut3) falls on OUR top strand.
  for (const enz of ENZYMES) {
    if (isPalindromic(enz.site)) continue;
    const L = enz.site.length;
    const pad = 40;
    const seq = 'T'.repeat(pad) + reverseComplement(enz.site).replace(/[^ACGT]/g, 'A') + 'T'.repeat(pad);
    const hits = findSites(seq, enz).filter((h) => h.strand === '-' && h.position === pad + 1);
    assert.equal(hits.length, 1, `${enz.name}: expected exactly one minus-strand hit`);
    const h = hits[0];
    assert.equal(h.cutTop, pad + L - enz.cut3, `${enz.name}: minus-strand top-strand cut`);
    assert.equal(h.cutBottom, pad + L - enz.cut5, `${enz.name}: minus-strand bottom-strand cut`);
  }
});

test('ORACLE: overhang length and polarity are preserved on both strands', () => {
  // cut3 - cut5 is the signed overhang: negative for a 5' overhang, positive
  // for a 3' overhang, zero for a blunt cut. An enzyme makes the same cut
  // whichever strand it binds, so cutBottom - cutTop must equal it on BOTH
  // strands. The sign must NOT flip with orientation: a swap of the two cut
  // coordinates would invert the polarity and turn a 5' overhang into a 3'.
  for (const enz of ENZYMES) {
    const expected = enz.cut3 - enz.cut5;
    const pad = 40;
    for (const [orientation, site] of [['+', enz.site], ['-', reverseComplement(enz.site)]]) {
      if (orientation === '-' && isPalindromic(enz.site)) continue;
      const seq = 'T'.repeat(pad) + site.replace(/[^ACGT]/g, 'A') + 'T'.repeat(pad);
      for (const h of findSites(seq, enz)) {
        if (h.position !== pad + 1) continue;
        assert.equal(
          h.cutBottom - h.cutTop, expected,
          `${enz.name} (${enz.site}) on the ${h.strand} strand: overhang ` +
          `${h.cutBottom - h.cutTop}, expected ${expected}`
        );
      }
    }
  }
});

test('ORACLE: digest fragments tile the molecule exactly', () => {
  // The REBASE audit establishes that the cut offsets are right; this
  // establishes that digest() applies them without losing or duplicating
  // sequence. Fragments must partition the molecule: contiguous, no gaps, no
  // overlaps, lengths summing to the full length, under both topologies.
  const rnd = prng(606);
  const names = ENZYMES.map((e) => e.name);
  for (let t = 0; t < 120; t++) {
    const seq = randSeq(200 + Math.floor(rnd() * 400), 'ACGT', rnd);
    const n = seq.length;
    const panel = names.filter(() => rnd() < 0.12);
    if (panel.length === 0) continue;

    for (const circular of [false, true]) {
      const { fragments, cuts } = digest(seq, panel, circular);
      const total = fragments.reduce((a, f) => a + f.length, 0);
      assert.equal(
        total, n,
        `${circular ? 'circular' : 'linear'} digest of ${n} nt with ${panel.join(',')} ` +
        `produced fragments totalling ${total}`
      );
      for (const f of fragments) {
        assert.ok(f.length > 0, 'zero-length fragment');
        assert.ok(f.start >= 1 && f.start <= n, `fragment start ${f.start} out of range`);
        assert.ok(f.end >= 1 && f.end <= n, `fragment end ${f.end} out of range`);
      }
      if (!circular) {
        // Linear: fragments are contiguous and ordered, covering 1..n.
        assert.equal(fragments.length, cuts.length + 1, 'linear fragment count');
        let expect = 1;
        for (const f of fragments) {
          assert.equal(f.start, expect, 'linear fragments are not contiguous');
          assert.equal(f.end - f.start + 1, f.length, 'fragment length disagrees with its span');
          expect = f.end + 1;
        }
        assert.equal(expect - 1, n, 'linear fragments do not reach the end of the molecule');
      } else if (cuts.length > 0) {
        assert.equal(fragments.length, cuts.length, 'circular fragment count');
      }
    }
  }
});

test('ORACLE: a single-cutter yields two linear fragments split at the cut', () => {
  // Pins the coordinate convention that the tiling property alone cannot: that
  // the boundary falls at the cut, not one base either side of it.
  for (const enz of ENZYMES) {
    if (!isPalindromic(enz.site)) continue;
    const concrete = enz.site.split('').map((c) => IUPAC_DNA[c][0]).join('');
    const pad = 60;
    const seq = 'T'.repeat(pad) + concrete + 'T'.repeat(pad);
    const { fragments, cuts } = digest(seq, [enz.name], false);
    if (cuts.length !== 1) continue; // some sites recur inside the poly-T padding
    const cut = pad + enz.cut5;
    assert.deepEqual(
      fragments.map((f) => [f.start, f.end, f.length]),
      [[1, cut, cut], [cut + 1, seq.length, seq.length - cut]],
      `${enz.name}: fragments do not split at the cut position ${cut}`
    );
  }
});

/* ================================================================== */
/* Oracle 4: genetic code tables, internal consistency                 */
/* ================================================================== */

test('ORACLE: every genetic code table is complete and well formed', () => {
  for (const code of Object.values(GENETIC_CODES)) {
    const codons = Object.keys(code.codons);
    assert.equal(codons.length, 64, `code ${code.id} does not define 64 codons`);
    for (const c of codons) {
      assert.match(c, /^[ACGT]{3}$/, `code ${code.id}: malformed codon ${c}`);
      assert.match(code.codons[c], /^[A-Z*]$/, `code ${code.id}: malformed residue for ${c}`);
    }
    assert.ok(code.starts.length > 0, `code ${code.id} defines no start codon`);
    for (const s of code.starts) {
      assert.ok(codons.includes(s), `code ${code.id}: start codon ${s} not in table`);
      assert.notEqual(code.codons[s], '*', `code ${code.id}: ${s} is both a start and a stop`);
    }
    assert.ok(code.starts.includes('ATG'), `code ${code.id}: ATG must be a start codon`);
    const stops = codons.filter((c) => code.codons[c] === '*');
    assert.ok(stops.length >= 2 && stops.length <= 4, `code ${code.id}: ${stops.length} stop codons`);
  }
});

test('ORACLE: translation is the per-codon table lookup, for every codon of every code', () => {
  for (const code of Object.values(GENETIC_CODES)) {
    for (const [codon, aa] of Object.entries(code.codons)) {
      assert.equal(
        translate(codon, { code: code.id }), aa,
        `code ${code.id}: translate("${codon}") disagrees with the table`
      );
    }
  }
});

test('ORACLE: translating a concatenation equals concatenating the translations', () => {
  const rnd = prng(3);
  for (let t = 0; t < 50; t++) {
    const a = randSeq(3 * (1 + Math.floor(rnd() * 20)), 'ACGT', rnd);
    const b = randSeq(3 * (1 + Math.floor(rnd() * 20)), 'ACGT', rnd);
    assert.equal(
      translate(a + b), translate(a) + translate(b),
      `translation is not additive in frame for "${a}" + "${b}"`
    );
  }
});

/* ================================================================== */
/* Oracle 5: open reading frames                                       */
/* ================================================================== */

/**
 * Naive, independent ORF finder. Written from the definition rather than from
 * src/orf.js: within each frame the sequence is divided into segments
 * delimited by in-frame stop codons, and the ORF in a segment begins at the
 * first start codon in it. Shares no code with the production module.
 */
function naiveOrfs(seq, { minAa = 30, code = 1, bothStrands = true } = {}) {
  const table = GENETIC_CODES[String(code)];
  const n = seq.length;
  const found = [];

  const scanStrand = (s, strand) => {
    for (let frame = 1; frame <= 3; frame++) {
      let open = -1;
      for (let i = frame - 1; i + 3 <= s.length; i += 3) {
        const codon = s.slice(i, i + 3);
        const aa = table.codons[codon];
        if (open === -1 && codon === 'ATG' && aa !== '*') { open = i; continue; }
        if (open !== -1 && aa === '*') {
          found.push({ strand, frame, from: open, to: i + 3, hasStop: true, s });
          open = -1;
        }
      }
      if (open !== -1) {
        const usable = open + Math.floor((s.length - open) / 3) * 3;
        found.push({ strand, frame, from: open, to: usable, hasStop: false, s });
      }
    }
  };

  scanStrand(seq, '+');
  if (bothStrands) scanStrand(reverseComplement(seq), '-');

  return found
    .map((o) => {
      const nt = o.s.slice(o.from, o.to);
      const protein = translate(nt, { code, toStop: true });
      return {
        strand: o.strand, frame: o.frame, hasStop: o.hasStop, nt, protein,
        aaLength: protein.length, length: nt.length,
        start: o.strand === '+' ? o.from + 1 : n - o.to + 1,
        end: o.strand === '+' ? o.to : n - o.from
      };
    })
    .filter((o) => o.aaLength >= minAa);
}

const orfKey = (o) => `${o.strand}|${o.start}|${o.end}|${o.aaLength}|${o.hasStop}`;

test('ORACLE: findOrfs matches a naive independent implementation', () => {
  const rnd = prng(1701);
  for (let t = 0; t < 120; t++) {
    const seq = randSeq(200 + Math.floor(rnd() * 600), 'ACGT', rnd);
    for (const minAa of [5, 30]) {
      const mine = findOrfs(seq, { minAa }).map(orfKey).sort();
      const naive = naiveOrfs(seq, { minAa }).map(orfKey).sort();
      assert.deepEqual(mine, naive, `ORF sets differ for a ${seq.length} nt sequence (minAa ${minAa})`);
    }
  }
});

test('ORACLE: ORF coordinates address the sequence the ORF reports', () => {
  // The analogue of the strand-symmetry check for restriction sites, and the
  // same class of defect: a minus-strand ORF's coordinates are mirrored, so a
  // reflection applied inconsistently would leave start/end pointing somewhere
  // other than the reported nucleotides. Verified by slicing the ORIGINAL
  // sequence with the reported coordinates and comparing.
  const rnd = prng(2001);
  let checked = 0;
  for (let t = 0; t < 80; t++) {
    const seq = randSeq(150 + Math.floor(rnd() * 500), 'ACGT', rnd);
    for (const o of findOrfs(seq, { minAa: 5 })) {
      assert.ok(o.start >= 1 && o.end <= seq.length, `ORF ${o.start}-${o.end} outside the molecule`);
      assert.equal(o.end - o.start + 1, o.length, 'ORF span disagrees with its reported length');
      const slice = seq.slice(o.start - 1, o.end);
      const expected = o.strand === '+' ? slice : reverseComplement(slice);
      assert.equal(
        o.nt, expected,
        `${o.strand} strand ORF at ${o.start}-${o.end}: reported nucleotides do not match its coordinates`
      );
      checked++;
    }
  }
  assert.ok(checked > 200, `expected a decent sample of ORFs, got ${checked}`);
});

test('ORACLE: ORF protein, length and stop status are mutually consistent', () => {
  const rnd = prng(2718);
  for (let t = 0; t < 60; t++) {
    const seq = randSeq(300 + Math.floor(rnd() * 400), 'ACGT', rnd);
    for (const o of findOrfs(seq, { minAa: 5 })) {
      assert.equal(o.length % 3, 0, 'ORF length is not a multiple of three');
      assert.equal(o.protein, translate(o.nt, { toStop: true }), 'protein is not the translation of nt');
      assert.equal(o.aaLength, o.protein.length, 'aaLength disagrees with the protein');
      // A terminated ORF includes its stop codon in nt but not in the peptide.
      assert.equal(
        o.aaLength, o.length / 3 - (o.hasStop ? 1 : 0),
        `peptide length disagrees with nt length (hasStop=${o.hasStop})`
      );
      assert.equal(o.startCodon, o.nt.slice(0, 3), 'startCodon disagrees with nt');
      assert.equal(o.startCodon, 'ATG', 'default run reported a non-ATG start');
      assert.ok(!o.protein.includes('*'), 'peptide contains an internal stop');
      if (o.hasStop) {
        assert.equal(
          GENETIC_CODES['1'].codons[o.nt.slice(-3)], '*',
          'ORF marked as terminated does not end in a stop codon'
        );
      }
    }
  }
});

test('ORACLE: ORFs are strand-symmetric under reverse complement', () => {
  // Searching a molecule and searching its reverse complement must find the
  // same ORFs, with strands swapped and coordinates mirrored.
  const rnd = prng(3141);
  for (let t = 0; t < 40; t++) {
    const seq = randSeq(300 + Math.floor(rnd() * 300), 'ACGT', rnd);
    const n = seq.length;
    const a = findOrfs(seq, { minAa: 5 });
    const b = findOrfs(reverseComplement(seq), { minAa: 5 });
    const norm = (o, flip) => [
      flip ? (o.strand === '+' ? '-' : '+') : o.strand,
      flip ? n - o.end + 1 : o.start,
      flip ? n - o.start + 1 : o.end,
      o.aaLength
    ].join('|');
    assert.deepEqual(
      a.map((o) => norm(o, false)).sort(),
      b.map((o) => norm(o, true)).sort(),
      'the ORF set is not preserved under reverse complement'
    );
  }
});

/* ================================================================== */
/* Oracle 6: codon usage statistics                                    */
/* ================================================================== */

/** Count in-frame codons independently of src/codon.js. */
function naiveCodonCounts(seq) {
  const counts = new Map();
  for (let i = 0; i + 3 <= seq.length; i += 3) {
    const c = seq.slice(i, i + 3);
    if (!/^[ACGT]{3}$/.test(c)) continue;
    counts.set(c, (counts.get(c) || 0) + 1);
  }
  return counts;
}

/** Group the standard code's codons by the residue they specify. */
function familiesOf(codeId = 1) {
  const fam = new Map();
  for (const [codon, aa] of Object.entries(GENETIC_CODES[String(codeId)].codons)) {
    if (!fam.has(aa)) fam.set(aa, []);
    fam.get(aa).push(codon);
  }
  return fam;
}

test('ORACLE: RSCU matches its definition, computed independently', () => {
  // RSCU is the observed count of a codon divided by the count expected if all
  // synonymous codons for that residue were used equally: obs * k / familyTotal
  // for a family of k codons. Sharp, Tuohy & Mosurski (1986).
  const rnd = prng(5125);
  const fam = familiesOf(1);
  for (let t = 0; t < 60; t++) {
    const seq = randSeq(3 * (40 + Math.floor(rnd() * 200)), 'ACGT', rnd);
    const counts = naiveCodonCounts(seq);
    const rows = new Map(codonUsage(seq).rows.map((r) => [r.codon, r]));
    for (const [, codons] of fam) {
      const familyTotal = codons.reduce((a, c) => a + (counts.get(c) || 0), 0);
      for (const c of codons) {
        const obs = counts.get(c) || 0;
        const expected = familyTotal === 0 ? 0 : (obs * codons.length) / familyTotal;
        assert.ok(
          Math.abs(rows.get(c).rscu - expected) < 1e-9,
          `RSCU for ${c}: ${rows.get(c).rscu} vs ${expected} (obs ${obs}, family ${familyTotal}/${codons.length})`
        );
        assert.equal(rows.get(c).count, obs, `count for ${c}`);
      }
    }
  }
});

test('ORACLE: RSCU over each synonymous family sums to the family size', () => {
  // A defining property: the mean RSCU within a family is 1, so the sum is k.
  // Holds for any sequence in which the family occurs at all.
  const rnd = prng(606);
  const fam = familiesOf(1);
  for (let t = 0; t < 40; t++) {
    const seq = randSeq(3 * (100 + Math.floor(rnd() * 200)), 'ACGT', rnd);
    const rows = new Map(codonUsage(seq).rows.map((r) => [r.codon, r]));
    const counts = naiveCodonCounts(seq);
    for (const [aa, codons] of fam) {
      const familyTotal = codons.reduce((a, c) => a + (counts.get(c) || 0), 0);
      if (familyTotal === 0) continue;
      const sum = codons.reduce((a, c) => a + rows.get(c).rscu, 0);
      assert.ok(
        Math.abs(sum - codons.length) < 1e-9,
        `RSCU for ${aa} sums to ${sum}, expected ${codons.length}`
      );
    }
  }
});

test('ORACLE: per-codon fractions and per-1000 figures are internally consistent', () => {
  const rnd = prng(1000);
  const fam = familiesOf(1);
  for (let t = 0; t < 40; t++) {
    const seq = randSeq(3 * (60 + Math.floor(rnd() * 150)), 'ACGT', rnd);
    const { rows, totalCodons } = codonUsage(seq);
    const counts = naiveCodonCounts(seq);
    const observedTotal = [...counts.values()].reduce((a, b) => a + b, 0);
    assert.equal(totalCodons, observedTotal, 'totalCodons disagrees with an independent count');
    assert.equal(rows.length, 64, 'the table does not cover all 64 codons');

    const byCodon = new Map(rows.map((r) => [r.codon, r]));
    for (const [, codons] of fam) {
      const familyTotal = codons.reduce((a, c) => a + (counts.get(c) || 0), 0);
      for (const c of codons) {
        const r = byCodon.get(c);
        const expectedFrac = familyTotal === 0 ? 0 : (counts.get(c) || 0) / familyTotal;
        assert.ok(Math.abs(r.fractionOfAa - expectedFrac) < 1e-12, `fractionOfAa for ${c}`);
        assert.ok(
          Math.abs(r.per1000 - ((counts.get(c) || 0) / observedTotal) * 1000) < 1e-9,
          `per1000 for ${c}`
        );
        assert.equal(r.synonymousFamilySize, codons.length, `family size for ${c}`);
      }
      // Fractions within a family sum to 1 whenever the family is used.
      if (familyTotal > 0) {
        const s = codons.reduce((a, c) => a + byCodon.get(c).fractionOfAa, 0);
        assert.ok(Math.abs(s - 1) < 1e-9, `fractions within a family sum to ${s}`);
      }
    }
  }
});

test('ORACLE: CAI matches the geometric mean in its definition', () => {
  // CAI is the geometric mean of the relative adaptiveness w of each codon,
  // over codons that carry information: Met and Trp have no synonyms and stops
  // are excluded. Sharp & Li (1987).
  const rnd = prng(1281);
  const weights = relativeAdaptiveness(ECOLI_HIGH_EXPRESSION, 1);
  const code = GENETIC_CODES['1'].codons;
  for (let t = 0; t < 60; t++) {
    const seq = randSeq(3 * (40 + Math.floor(rnd() * 150)), 'ACGT', rnd);
    const counts = naiveCodonCounts(seq);
    let logSum = 0;
    let n = 0;
    for (const [codon, count] of counts) {
      const aa = code[codon];
      if (aa === '*' || aa === 'M' || aa === 'W') continue;
      const w = weights[codon];
      if (!w || w <= 0) continue;
      logSum += Math.log(w) * count;
      n += count;
    }
    const expected = n === 0 ? NaN : Math.exp(logSum / n);
    const got = cai(seq, weights);
    if (Number.isNaN(expected)) {
      assert.ok(Number.isNaN(got), 'CAI should be NaN when no codon is informative');
    } else {
      assert.ok(Math.abs(got - expected) < 1e-12, `CAI ${got} vs ${expected}`);
      assert.ok(got > 0 && got <= 1 + 1e-12, `CAI ${got} outside (0, 1]`);
    }
  }
});

test('ORACLE: relative adaptiveness is the within-family maximum ratio, bounded by 1', () => {
  const w = relativeAdaptiveness(ECOLI_HIGH_EXPRESSION, 1);
  for (const [aa, codons] of familiesOf(1)) {
    const max = Math.max(...codons.map((c) => ECOLI_HIGH_EXPRESSION[c] || 0));
    for (const c of codons) {
      const expected = max === 0 ? 0 : (ECOLI_HIGH_EXPRESSION[c] || 0) / max;
      assert.ok(Math.abs(w[c] - expected) < 1e-12, `w for ${c} (${aa})`);
      assert.ok(w[c] >= 0 && w[c] <= 1, `w for ${c} outside [0, 1]`);
    }
    if (max > 0) {
      assert.ok(
        codons.some((c) => Math.abs(w[c] - 1) < 1e-12),
        `no codon in the ${aa} family has w = 1`
      );
    }
  }
});

test('ORACLE: Nc follows Wright\'s formula and respects its bounds', () => {
  // Nc = 2 + 9/F2 + 1/F3 + 5/F4 + 3/F6, Wright (1990). It is bounded below by
  // 20, one codon per residue, and above by 61, uniform use of every sense
  // codon. A value outside those bounds is meaningless.
  const rnd = prng(2320);
  for (let t = 0; t < 80; t++) {
    const seq = randSeq(3 * (40 + Math.floor(rnd() * 300)), 'ACGT', rnd);
    const d = ncDetails(seq);
    if (Number.isNaN(d.nc)) continue;
    const { 2: f2, 3: f3, 4: f4, 6: f6 } = d.classF;
    const formula = 2 + 9 / f2 + 1 / f3 + 5 / f4 + 3 / f6;
    assert.ok(
      Math.abs(d.nc - Math.min(61, formula)) < 1e-9,
      `Nc ${d.nc} disagrees with Wright's formula ${formula}`
    );
    assert.ok(d.nc >= 20 - 1e-9 && d.nc <= 61 + 1e-9, `Nc ${d.nc} outside [20, 61]`);
    for (const k of [2, 3, 4, 6]) {
      assert.ok(d.classF[k] > 0 && d.classF[k] <= 1 + 1e-9, `F${k} = ${d.classF[k]} outside (0, 1]`);
    }
    assert.equal(
      d.reliable, d.imputed.length === 0 && d.nCodons >= 100,
      'the reliability flag disagrees with its own criteria'
    );
  }
});

test('ORACLE: codon statistics ignore frame-breaking and ambiguous input identically', () => {
  // Counting is defined on complete, unambiguous in-frame codons. A trailing
  // partial codon and an embedded N must be skipped, not silently miscounted.
  const base = 'ATGAAACCCGGGTTTAAACCCGGG';
  assert.deepEqual(
    codonUsage(base + 'AT').rows.map((r) => r.count),
    codonUsage(base).rows.map((r) => r.count),
    'a trailing partial codon changed the counts'
  );
  const withN = 'ATGAAANNNCCCGGG';
  const counts = new Map(codonUsage(withN).rows.map((r) => [r.codon, r.count]));
  assert.equal(counts.get('ATG'), 1);
  assert.equal(counts.get('AAA'), 1);
  assert.equal(counts.get('CCC'), 1);
  assert.equal(counts.get('GGG'), 1);
  assert.equal(codonUsage(withN).totalCodons, 4, 'the ambiguous codon was counted');
});

/* ================================================================== */
/* Oracle 7: molecular weight and extinction coefficient               */
/* ================================================================== */

/**
 * Published average residue masses of the in-chain deoxynucleoside
 * monophosphates (g/mol), i.e. the free-acid nucleotide less one water. These
 * are the values used by IDT's OligoAnalyzer and by OligoCalc [22].
 */
const DNA_RESIDUE = Object.freeze({ A: 313.21, C: 289.18, G: 329.21, T: 304.20 });

/**
 * An oligonucleotide of n residues carries n - 1 phosphodiester bonds. Summing
 * residue masses therefore describes a chain with a 5'-phosphate once one
 * water is restored for the free ends:
 *
 *   5'-phosphate : sum + H2O              = sum + 18.02
 *   5'-OH        : sum + H2O - HPO3       = sum + 18.02 - 79.98 = sum - 61.96
 *
 * Standard phosphoramidite synthesis delivers a 5'-OH oligonucleotide, so
 * sum - 61.96 is the figure every oligo supplier quotes and the default here.
 */
const ssOH = (s) => [...s].reduce((a, c) => a + DNA_RESIDUE[c], 0) - 61.96;
const ssPO4 = (s) => [...s].reduce((a, c) => a + DNA_RESIDUE[c], 0) + 18.02;

test('ORACLE: ssDNA molecular weight matches the published 5\'-OH formula', () => {
  const rnd = prng(31416);
  for (let t = 0; t < 60; t++) {
    const s = randSeq(5 + Math.floor(rnd() * 60), 'ACGT', rnd);
    const got = molecularWeight(s);
    assert.ok(
      Math.abs(got - ssOH(s)) < 0.05,
      `${s}: molecular weight ${got.toFixed(2)}, published 5'-OH value ${ssOH(s).toFixed(2)} ` +
      `(difference ${(got - ssOH(s)).toFixed(2)} Da)`
    );
  }
});

test('ORACLE: the phosphorylated form differs from the 5\'-OH form by exactly HPO3', () => {
  const rnd = prng(79);
  for (let t = 0; t < 30; t++) {
    const s = randSeq(5 + Math.floor(rnd() * 40), 'ACGT', rnd);
    const oh = molecularWeight(s);
    const po4 = molecularWeight(s, { phosphorylated: true });
    assert.ok(
      Math.abs(po4 - ssPO4(s)) < 0.05,
      `${s}: 5'-phosphate mass ${po4.toFixed(2)}, expected ${ssPO4(s).toFixed(2)}`
    );
    assert.ok(
      Math.abs((po4 - oh) - 79.98) < 0.05,
      `the two forms differ by ${(po4 - oh).toFixed(2)} Da; HPO3 is 79.98`
    );
  }
});

test('ORACLE: molecular weight is additive over concatenation, net of end groups', () => {
  // Each end correction is applied once per strand, so joining two oligos
  // removes one correction. This catches an end term applied per residue.
  const rnd = prng(828);
  for (let t = 0; t < 40; t++) {
    const a = randSeq(5 + Math.floor(rnd() * 30), 'ACGT', rnd);
    const b = randSeq(5 + Math.floor(rnd() * 30), 'ACGT', rnd);
    const joined = molecularWeight(a + b);
    const parts = molecularWeight(a) + molecularWeight(b);
    assert.ok(
      Math.abs(joined - (parts + 61.96)) < 0.05,
      `concatenation is not additive: ${joined.toFixed(2)} vs ${(parts + 61.96).toFixed(2)}`
    );
  }
});

test('ORACLE: dsDNA mass is the sum of the two strands, and ~618 Da per base pair', () => {
  const rnd = prng(618);
  for (let t = 0; t < 30; t++) {
    const s = randSeq(20 + Math.floor(rnd() * 200), 'ACGT', rnd);
    const ds = molecularWeight(s, { doubleStranded: true });
    const expected = molecularWeight(s) + molecularWeight(reverseComplement(s));
    assert.ok(Math.abs(ds - expected) < 1e-6, 'dsDNA mass is not the sum of its strands');
    // Each strand carries an end correction of -61.96, so a duplex of n bp is
    // 123.92 lighter than n paired residues. The per-bp figure is therefore
    // below the paired-residue mass and approaches it as n grows.
    const perBp = ds / s.length;
    assert.ok(perBp > 590 && perBp < 619, `${perBp.toFixed(1)} Da per base pair is out of range`);
  }

  // Convergence: an all-A:T duplex must approach 617.41 from below, with the
  // deficit shrinking as exactly 123.92 / n.
  for (const n of [20, 100, 1000, 5000]) {
    const ds = molecularWeight('AT'.repeat(n / 2), { doubleStranded: true });
    const perBp = ds / n;
    assert.ok(perBp < 617.41, `${n} bp: ${perBp.toFixed(2)} should be below the asymptote`);
    assert.ok(
      Math.abs((617.41 - perBp) - 123.92 / n) < 0.02,
      `${n} bp: deficit ${(617.41 - perBp).toFixed(3)}, expected ${(123.92 / n).toFixed(3)}`
    );
  }
});

test('ORACLE: extinction coefficient is additive and matches published per-base values', () => {
  // Warshaw & Tinoco additive model; the per-base molar absorptivities at
  // 260 nm are standard and independent of the implementation.
  const EXT = { A: 15400, C: 7400, G: 11500, T: 8700 };
  const rnd = prng(260);
  for (let t = 0; t < 40; t++) {
    const s = randSeq(5 + Math.floor(rnd() * 80), 'ACGT', rnd);
    const expected = [...s].reduce((a, c) => a + EXT[c], 0);
    assert.equal(extinctionCoefficient(s), expected, `extinction coefficient for ${s}`);
  }
  // Additive with no end term, unlike molecular weight.
  assert.equal(
    extinctionCoefficient('ACGTACGT'),
    extinctionCoefficient('ACGT') + extinctionCoefficient('ACGT')
  );
});

/* ================================================================== */
/* Oracle 8: primer design                                             */
/* ================================================================== */

test('ORACLE: designed primers address the template they claim to', () => {
  // The reverse primer is the reverse complement of a template interval, the
  // same mapping that produced defects in restriction site cutting. Verified
  // by slicing the template with the reported coordinates.
  const rnd = prng(5150);
  let pairsChecked = 0;
  for (let t = 0; t < 12; t++) {
    const seq = randSeq(900 + Math.floor(rnd() * 600), 'ACGT', rnd);
    const n = seq.length;
    const targetStart = 200 + Math.floor(rnd() * 150);
    const targetEnd = targetStart + 200 + Math.floor(rnd() * 200);
    const { pairs } = designPrimers(seq, { targetStart, targetEnd });

    for (const p of pairs) {
      const f = p.forward;
      const r = p.reverse;
      assert.equal(
        f.seq, seq.slice(f.start - 1, f.end),
        `forward primer at ${f.start}-${f.end} is not the template there`
      );
      assert.equal(
        r.seq, reverseComplement(seq.slice(r.start - 1, r.end)),
        `reverse primer at ${r.start}-${r.end} is not the reverse complement of the template there`
      );
      assert.equal(f.seq.length, f.end - f.start + 1, 'forward primer length disagrees with its span');
      assert.equal(r.seq.length, r.end - r.start + 1, 'reverse primer length disagrees with its span');
      assert.ok(f.start >= 1 && r.end <= n, 'primer coordinates fall outside the template');
      pairsChecked++;
    }
  }
  assert.ok(pairsChecked > 50, `expected a reasonable sample of pairs, got ${pairsChecked}`);
});

test('ORACLE: the amplicon is bounded by the two primers, as PCR requires', () => {
  // The practical statement of correctness: the product must begin with the
  // forward primer and end with the reverse complement of the reverse primer.
  // If this does not hold the pair does not amplify what is reported.
  const rnd = prng(72);
  for (let t = 0; t < 12; t++) {
    const seq = randSeq(900 + Math.floor(rnd() * 500), 'ACGT', rnd);
    const targetStart = 250 + Math.floor(rnd() * 100);
    const targetEnd = targetStart + 250 + Math.floor(rnd() * 150);
    for (const p of designPrimers(seq, { targetStart, targetEnd }).pairs) {
      assert.equal(p.amplicon, seq.slice(p.forward.start - 1, p.reverse.end), 'amplicon is not the template interval');
      assert.ok(p.amplicon.startsWith(p.forward.seq), 'amplicon does not begin with the forward primer');
      assert.ok(
        p.amplicon.endsWith(reverseComplement(p.reverse.seq)),
        'amplicon does not end with the reverse complement of the reverse primer'
      );
      assert.equal(p.productSize, p.amplicon.length, 'productSize disagrees with the amplicon');
      assert.equal(p.productSize, p.reverse.end - p.forward.start + 1, 'productSize disagrees with the coordinates');
      // The product must span the requested target.
      assert.ok(p.forward.end < targetStart, 'forward primer overlaps the target');
      assert.ok(p.reverse.start > targetEnd - 1, 'reverse primer overlaps the target');
      assert.ok(
        p.forward.start <= targetStart && p.reverse.end >= targetEnd,
        'the amplicon does not span the requested target'
      );
    }
  }
});

test('ORACLE: reported primer properties agree with the modules that define them', () => {
  const rnd = prng(98);
  for (let t = 0; t < 8; t++) {
    const seq = randSeq(900, 'ACGT', rnd);
    const { pairs, settings } = designPrimers(seq, { targetStart: 300, targetEnd: 600 });
    for (const p of pairs) {
      for (const primer of [p.forward, p.reverse]) {
        const tm = tmNearestNeighbour(primer.seq, settings).tm;
        assert.ok(
          Math.abs(primer.tm - tm) < 1e-9,
          `reported Tm ${primer.tm} disagrees with thermo.js (${tm})`
        );
        const gc = (primer.seq.match(/[GC]/g) || []).length / primer.seq.length * 100;
        assert.ok(Math.abs(primer.gc - gc) < 1e-9, 'reported GC disagrees with the sequence');
      }
      assert.ok(
        Math.abs(p.tmDiff - Math.abs(p.forward.tm - p.reverse.tm)) < 1e-9,
        'tmDiff disagrees with the two melting temperatures'
      );
      assert.ok(p.tmDiff <= settings.maxTmDiff + 1e-9, 'a pair exceeding maxTmDiff was returned');
      assert.ok(
        p.productSize >= settings.minProduct && p.productSize <= settings.maxProduct,
        'a pair outside the product size range was returned'
      );
    }
  }
});

test('ORACLE: complementarity matches a naive ungapped alignment count', () => {
  // complementarity(a, b) is the greatest number of complementary positions in
  // any ungapped register of a against b. Recomputed here by brute force.
  const naive = (a, b) => {
    const rc = reverseComplement(b);
    let best = 0;
    for (let shift = -(rc.length - 1); shift < a.length; shift++) {
      let score = 0;
      for (let i = 0; i < rc.length; i++) {
        const j = shift + i;
        if (j >= 0 && j < a.length && a[j] === rc[i]) score++;
      }
      best = Math.max(best, score);
    }
    return best;
  };
  const rnd = prng(31);
  for (let t = 0; t < 200; t++) {
    const a = randSeq(5 + Math.floor(rnd() * 25), 'ACGT', rnd);
    const b = randSeq(5 + Math.floor(rnd() * 25), 'ACGT', rnd);
    assert.equal(complementarity(a, b), naive(a, b), `complementarity("${a}", "${b}")`);
  }
  // A primer against its own reverse complement is perfectly complementary.
  for (const s of ['ACGTACGT', 'GGGCCCAAATTT', 'ATGCATGCATGC']) {
    assert.equal(complementarity(s, reverseComplement(s)), s.length, `self-complementarity of ${s}`);
  }
});

test('ORACLE: 3\u2032 end complementarity counts the longest matching overlap', () => {
  // Two primers whose 3' ends are complementary prime each other; the measure
  // is the length of that complementary overlap.
  assert.equal(endComplementarity('AAAAAGGGGG', 'TTTTTCCCCC'), 5, 'fully complementary 3\u2032 ends');
  assert.equal(endComplementarity('AAAAAAAAAA', 'AAAAAAAAAA'), 0, 'non-complementary 3\u2032 ends');
  const rnd = prng(3);
  for (let t = 0; t < 100; t++) {
    const a = randSeq(10 + Math.floor(rnd() * 15), 'ACGT', rnd);
    const b = randSeq(10 + Math.floor(rnd() * 15), 'ACGT', rnd);
    const e = endComplementarity(a, b);
    assert.ok(e >= 0 && e <= 5, `end complementarity ${e} outside the 5 nt window`);
    if (e > 0) {
      assert.equal(
        a.slice(-e), reverseComplement(b.slice(-e)),
        `reported ${e} complementary 3\u2032 bases that are not complementary`
      );
    }
  }
});

/* ================================================================== */
/* Oracle 9: motif search and CpG islands                              */
/* ================================================================== */

test('ORACLE: PROSITE patterns convert to the regular expressions they denote', () => {
  // Checked against the PROSITE syntax definition: x is any residue, [..] a
  // permitted set, {..} a forbidden set, (n) and (n,m) repetition, < and >
  // anchor to the termini.
  const cases = [
    ['[AC]-x-V-x(4)-{ED}', '[AC].V.{4}[^ED]'],
    ['<A-x-[ST](2)-x(0,1)-V', '^A.[ST]{2}.{0,1}V'],
    ['C-x(2,4)-C-x(3)-[LIVMFYWC]', 'C.{2,4}C.{3}[LIVMFYWC]'],
    ['R-G-D', 'RGD'],
    ['[ST]-x-[RK]', '[ST].[RK]'],
    ['G-x(5)-G-K-[ST]', 'G.{5}GK[ST]']
  ];
  for (const [prosite, expected] of cases) {
    assert.equal(prositeToRegexSource(prosite), expected, `PROSITE pattern ${prosite}`);
  }
  // A trailing full stop is part of PROSITE syntax and must not survive.
  assert.equal(prositeToRegexSource('R-G-D.'), 'RGD');
});

test('ORACLE: every preset motif compiles and finds a constructed instance', () => {
  // For each preset, build a sequence that provably contains the motif and
  // confirm it is found at the position it was planted.
  const concreteIupac = (pat) => pat.split('').map((c) => IUPAC_DNA[c][0]).join('');
  const prositeInstance = {
    'N-{P}-[ST]-{P}': 'NASA',
    '[ST]-x-[RK]': 'SAR',
    '[KR]-[KR]-x(10,12)-[KR](3,5)': 'KK' + 'A'.repeat(10) + 'KKK'
  };

  for (const m of PRESET_MOTIFS) {
    assert.doesNotThrow(
      () => new RegExp(m.syntax === 'prosite' ? prositeToRegexSource(m.pattern) : m.pattern),
      `${m.label}: pattern does not compile`
    );

    if (m.syntax === 'iupac') {
      const instance = concreteIupac(m.pattern);
      const pad = 'TTTTTTTTTTTT';
      const seq = pad + instance + pad;
      const { hits } = findMotifs(seq, m.pattern, { syntax: 'iupac' });
      const planted = hits.filter((h) => h.strand === '+' && h.start === pad.length + 1);
      assert.equal(planted.length, 1, `${m.label}: planted instance "${instance}" was not found`);
      assert.equal(planted[0].match.toUpperCase(), instance, `${m.label}: matched text`);
      assert.equal(planted[0].end, pad.length + instance.length, `${m.label}: end coordinate`);
    } else if (m.syntax === 'prosite') {
      const instance = prositeInstance[m.pattern];
      assert.ok(instance, `${m.label}: no constructed instance for ${m.pattern}`);
      const pad = 'GGGGGG';
      const { hits } = findMotifs(pad + instance + pad, m.pattern, { syntax: 'prosite' });
      assert.ok(
        hits.some((h) => h.start === pad.length + 1),
        `${m.label}: constructed peptide "${instance}" was not matched`
      );
      assert.ok(
        hits.every((h) => h.strand === '+'),
        `${m.label}: a protein pattern was searched on a reverse strand`
      );
    }
  }
});

test('ORACLE: motif coordinates address the sequence, on both strands', () => {
  // The same mirrored-coordinate mapping as restriction sites and ORFs.
  const rnd = prng(808);
  let checked = 0;
  for (const pattern of ['GAATTC', 'TATAWAWR', 'CANNTG', 'GGCGCC', 'CG']) {
    for (let t = 0; t < 10; t++) {
      const seq = randSeq(300, 'ACGT', rnd);
      const { hits } = findMotifs(seq, pattern, { syntax: 'iupac' });
      for (const h of hits) {
        assert.equal(h.end - h.start + 1, h.match.length, 'motif span disagrees with the matched text');
        assert.ok(h.start >= 1 && h.end <= seq.length, `motif ${h.start}-${h.end} outside the sequence`);
        const slice = seq.slice(h.start - 1, h.end);
        const expected = h.strand === '+' ? slice : reverseComplement(slice);
        assert.equal(
          h.match.toUpperCase(), expected.toUpperCase(),
          `${pattern} on the ${h.strand} strand at ${h.start}-${h.end}: ` +
          'matched text does not correspond to those coordinates'
        );
        checked++;
      }
    }
  }
  assert.ok(checked > 100, `expected a reasonable sample of motif hits, got ${checked}`);
});

test('ORACLE: a reported CpG island has the GC content and CpG ratio reported for it', () => {
  // Gardiner-Garden & Frommer [17]: GC above 50 % and observed/expected CpG
  // above 0.6, where expected = C * G / N. The figures reported for an island
  // must describe THAT island, computed over its own interval - not a running
  // average of the windows it was merged from, which is dominated by whichever
  // window happened to be merged last and therefore sits near the threshold.
  const rnd = prng(1987);
  const flank = randSeq(300, 'AT', rnd);
  const sequences = [
    flank + 'GC'.repeat(100) + 'CG'.repeat(150) + 'GGCGCC'.repeat(40) + flank,
    flank + 'CGCGCGGCGC'.repeat(60) + flank,
    randSeq(400, 'ACGT', rnd) + 'GCGCGCGCCG'.repeat(50) + randSeq(400, 'ACGT', rnd)
  ];
  let islands = 0;
  for (const seq of sequences) {
    for (const isl of cpgIslands(seq)) {
      const sub = seq.slice(isl.start - 1, isl.end);
      const c = (sub.match(/C/g) || []).length;
      const g = (sub.match(/G/g) || []).length;
      const cg = (sub.match(/(?=CG)/g) || []).length;
      const gc = ((c + g) / sub.length) * 100;
      const oe = c * g === 0 ? 0 : cg / ((c * g) / sub.length);

      assert.equal(isl.length, isl.end - isl.start + 1, 'island length disagrees with its span');
      assert.ok(
        Math.abs(isl.gc - gc) < 0.01,
        `island ${isl.start}-${isl.end}: reported GC ${isl.gc.toFixed(2)} %, ` +
        `actual ${gc.toFixed(2)} %`
      );
      assert.ok(
        Math.abs(isl.obsExp - oe) < 0.01,
        `island ${isl.start}-${isl.end}: reported obs/exp ${isl.obsExp.toFixed(3)}, ` +
        `actual ${oe.toFixed(3)}`
      );
      // An island must satisfy the criteria it was selected by.
      assert.ok(isl.gc >= 50, `reported island has GC ${isl.gc.toFixed(1)} %, below the 50 % criterion`);
      assert.ok(isl.obsExp >= 0.6, `reported island has obs/exp ${isl.obsExp.toFixed(2)}, below 0.6`);
      islands++;
    }
  }
  assert.ok(islands >= 3, `expected the fixtures to yield islands, got ${islands}`);
});

test('ORACLE: CpG islands are disjoint, ordered and at least one window long', () => {
  const rnd = prng(200);
  for (let t = 0; t < 20; t++) {
    const seq = randSeq(200, 'AT', rnd) + randSeq(600, 'GC', rnd) + randSeq(200, 'ACGT', rnd);
    const islands = cpgIslands(seq);
    let prevEnd = 0;
    for (const isl of islands) {
      assert.ok(isl.start > prevEnd, 'islands overlap or are out of order');
      assert.ok(isl.length >= 200, `island of ${isl.length} bp is shorter than the 200 bp window`);
      assert.ok(isl.end <= seq.length, 'island extends past the sequence');
      prevEnd = isl.end;
    }
  }
});

/* ================================================================== */
/* Oracle 10: the IUPAC tables                                         */
/* ================================================================== */

test('ORACLE: IUPAC codes match the published definition', () => {
  // Cornish-Bowden [18], recommendations 1984. Transcribed here independently
  // of src/iupac.js. These codes propagate into motif search, degenerate
  // restriction sites and translation, so a wrong set is silently wrong in
  // three modules at once.
  const PUBLISHED = Object.freeze({
    A: 'A', C: 'C', G: 'G', T: 'T',
    R: 'AG',   // puRine
    Y: 'CT',   // pYrimidine
    S: 'CG',   // Strong, three hydrogen bonds
    W: 'AT',   // Weak, two hydrogen bonds
    K: 'GT',   // Keto
    M: 'AC',   // aMino
    B: 'CGT',  // not A
    D: 'AGT',  // not C
    H: 'ACT',  // not G
    V: 'ACG',  // not T
    N: 'ACGT'
  });
  for (const [code, bases] of Object.entries(PUBLISHED)) {
    const got = [...(IUPAC_DNA[code] || '')].sort().join('');
    assert.equal(got, [...bases].sort().join(''), `IUPAC code ${code}`);
  }
  assert.equal(IUPAC_DNA.U, 'T', 'U must resolve to T for DNA comparison');
  // No code outside the published set, U aside.
  for (const code of Object.keys(IUPAC_DNA)) {
    assert.ok(code === 'U' || code in PUBLISHED, `unexpected IUPAC code ${code}`);
  }
});

test('ORACLE: the complement table is the complement of each code\'s base set', () => {
  // Derived rather than transcribed: complementing a code must give the code
  // whose base set is the complement of its own. This cannot be satisfied by
  // a plausible-looking wrong entry.
  const pair = { A: 'T', C: 'G', G: 'C', T: 'A' };
  for (const [code, bases] of Object.entries(IUPAC_DNA)) {
    if (code === 'U') continue;
    const complementedSet = [...bases].map((b) => pair[b]).sort().join('');
    const expectedCode = BASES_TO_IUPAC[complementedSet];
    assert.ok(expectedCode, `no IUPAC code for the base set ${complementedSet}`);
    assert.equal(
      COMPLEMENT[code], expectedCode,
      `complement of ${code} (${bases}) should be ${expectedCode} (${complementedSet})`
    );
  }
  // Complementing twice is the identity.
  for (const code of Object.keys(IUPAC_DNA)) {
    if (code === 'U') continue;
    assert.equal(COMPLEMENT[COMPLEMENT[code]], code, `${code} is not its own double complement`);
  }
  // Self-complementary codes are exactly those whose base set is closed under
  // pairing: S (CG), W (AT) and N.
  const selfComp = Object.keys(IUPAC_DNA).filter((c) => c !== 'U' && COMPLEMENT[c] === c);
  assert.deepEqual(selfComp.sort(), ['N', 'S', 'W'], 'the self-complementary codes are wrong');
});

test('ORACLE: the reverse lookup is a true inverse of the code table', () => {
  for (const [code, bases] of Object.entries(IUPAC_DNA)) {
    if (code === 'U') continue;
    const sorted = [...bases].sort().join('');
    assert.equal(BASES_TO_IUPAC[sorted], code, `reverse lookup for ${sorted}`);
  }
  assert.equal(Object.keys(BASES_TO_IUPAC).length, 15, 'there are 15 IUPAC nucleotide codes');
});

test('ORACLE: regex expansion agrees with matchesBase for every code and base', () => {
  // Two independent paths resolve an ambiguity code: the regular expression
  // used by motif and restriction search, and the direct predicate. They must
  // agree on all 15 x 4 combinations.
  for (const code of Object.keys(IUPAC_DNA)) {
    const re = new RegExp(`^${iupacToRegexSource(code)}$`, 'i');
    for (const base of ['A', 'C', 'G', 'T']) {
      assert.equal(
        re.test(base), matchesBase(code, base),
        `${code} vs ${base}: regex and matchesBase disagree`
      );
      assert.equal(
        matchesBase(code, base), IUPAC_DNA[code].includes(base),
        `${code} vs ${base}: matchesBase disagrees with the code table`
      );
    }
  }
});

test('ORACLE: degeneracy is the product of the per-position ambiguity', () => {
  const size = (c) => IUPAC_DNA[c].length;
  for (const pattern of ['ACGT', 'N', 'NN', 'RYSW', 'GTMKAC', 'CCWWGG', 'GGTNACC', 'NNNN']) {
    const expected = [...pattern].reduce((a, c) => a * size(c), 1);
    assert.equal(degeneracy(pattern), expected, `degeneracy of ${pattern}`);
  }
  assert.equal(degeneracy('ACGT'), 1, 'an unambiguous pattern has degeneracy 1');
  assert.equal(degeneracy('NNN'), 64, 'NNN matches 64 sequences');
});

/* ================================================================== */
/* Oracle 11: protein property tables                                  */
/* ================================================================== */

test('ORACLE: the hydropathy scale matches Kyte & Doolittle', () => {
  // Kyte & Doolittle [16], Table 2. Transcribed independently.
  const PUBLISHED = Object.freeze({
    I: 4.5, V: 4.2, L: 3.8, F: 2.8, C: 2.5, M: 1.9, A: 1.8, G: -0.4, T: -0.7,
    S: -0.8, W: -0.9, Y: -1.3, P: -1.6, H: -3.2, E: -3.5, Q: -3.5, D: -3.5,
    N: -3.5, K: -3.9, R: -4.5
  });
  for (const [aa, value] of Object.entries(PUBLISHED)) {
    // GRAVY of a single residue is that residue's index.
    assert.ok(
      Math.abs(gravy(aa) - value) < 1e-9,
      `hydropathy of ${aa}: ${gravy(aa)}, published ${value}`
    );
  }
  // GRAVY is the arithmetic mean over residues.
  assert.ok(Math.abs(gravy('IV') - (4.5 + 4.2) / 2) < 1e-9, 'GRAVY is not the mean');
  assert.ok(Math.abs(gravy('IR') - 0) < 1e-9, 'I and R should cancel exactly');
});

test('ORACLE: amino acid residue masses match the published average values', () => {
  // Average residue masses (free amino acid less one water), as used by
  // ExPASy ProtParam. A protein of n residues weighs the sum plus one water.
  const PUBLISHED = Object.freeze({
    G: 57.0519, A: 71.0788, S: 87.0782, P: 97.1167, V: 99.1326, T: 101.1051,
    C: 103.1388, L: 113.1594, I: 113.1594, N: 114.1038, D: 115.0886,
    Q: 128.1307, K: 128.1741, E: 129.1155, M: 131.1926, H: 137.1411,
    F: 147.1766, R: 156.1875, Y: 163.1760, W: 186.2132
  });
  const WATER = 18.02;
  for (const [aa, residue] of Object.entries(PUBLISHED)) {
    const got = proteinMolecularWeight(aa);
    assert.ok(
      Math.abs(got - (residue + WATER)) < 0.02,
      `${aa}: mass ${got.toFixed(4)}, expected residue ${residue} + water = ${(residue + WATER).toFixed(4)}`
    );
  }
  // Additive over concatenation, net of the single water.
  const a = 'MKWVTFISLL';
  const b = 'HQNLSDGKKP';
  assert.ok(
    Math.abs(proteinMolecularWeight(a + b) - (proteinMolecularWeight(a) + proteinMolecularWeight(b) - WATER)) < 0.02,
    'protein mass is not additive over concatenation'
  );
  // Leucine and isoleucine are isomers and must weigh the same.
  assert.equal(proteinMolecularWeight('L'), proteinMolecularWeight('I'));
});

test('ORACLE: net charge at the reported isoelectric point is zero', () => {
  // Independent of the pKa set used: whatever values the implementation
  // holds, the pI it reports must be the pH at which its own charge model
  // gives zero. Recomputed here with the Henderson-Hasselbalch sum.
  const PKA = { Cterm: 3.65, Nterm: 8.2, D: 3.65, E: 4.25, C: 8.18, Y: 10.07, H: 6.0, K: 10.53, R: 12.48 };
  const charge = (p, pH) => {
    const n = (aa) => [...p].filter((x) => x === aa).length;
    const pos = (pk, k) => k / (1 + 10 ** (pH - pk));
    const neg = (pk, k) => -k / (1 + 10 ** (pk - pH));
    return pos(PKA.Nterm, 1) + pos(PKA.K, n('K')) + pos(PKA.R, n('R')) + pos(PKA.H, n('H')) +
           neg(PKA.Cterm, 1) + neg(PKA.D, n('D')) + neg(PKA.E, n('E')) + neg(PKA.C, n('C')) + neg(PKA.Y, n('Y'));
  };
  const rnd = prng(74);
  const AA = 'ACDEFGHIKLMNPQRSTVWY';
  for (let t = 0; t < 80; t++) {
    const p = randSeq(10 + Math.floor(rnd() * 150), AA, rnd);
    const pI = isoelectricPoint(p);
    assert.ok(pI > 0 && pI < 14, `pI ${pI} outside the pH scale`);
    assert.ok(
      Math.abs(charge(p, pI)) < 0.02,
      `net charge at the reported pI ${pI.toFixed(3)} is ${charge(p, pI).toFixed(4)}, not zero`
    );
  }
});

test('ORACLE: isoelectric point responds correctly to charged residues', () => {
  // Adding basic residues must raise pI and acidic residues lower it. A sign
  // error in the charge model would invert this while still returning a
  // plausible number.
  const base = 'AGVLSTAGVLSTAGVLST';
  const basic = isoelectricPoint(base + 'KKKRRR');
  const acidic = isoelectricPoint(base + 'DDDEEE');
  const neutral = isoelectricPoint(base);
  assert.ok(basic > neutral, `adding K/R lowered pI (${neutral.toFixed(2)} -> ${basic.toFixed(2)})`);
  assert.ok(acidic < neutral, `adding D/E raised pI (${neutral.toFixed(2)} -> ${acidic.toFixed(2)})`);
  assert.ok(basic > 9, `a strongly basic peptide should have a high pI, got ${basic.toFixed(2)}`);
  assert.ok(acidic < 5, `a strongly acidic peptide should have a low pI, got ${acidic.toFixed(2)}`);
});

/* ================================================================== */
/* Oracle 12: the NCBI genetic code tables                             */
/* ================================================================== */

/**
 * NCBI genetic code tables, as distributed in Biopython's Bio/Data/CodonTable.py.
 *
 * The amino acid strings below list the residue for each of the 64 codons in
 * ASCII-sorted codon order (AAA, AAC, AAG, AAT, ACA, ...), with '*' for a stop.
 * That ordering is deliberate: it is NOT the base1/base2/base3 layout NCBI
 * prints, so the fixture cannot be satisfied by copying the source strings in
 * src/translate.js, which are in NCBI's own layout. The two encodings have to
 * be independently right to agree.
 *
 * Generated with tools/audit-codon-tables.mjs. Transcribing NCBI's printed
 * tables by hand proved unreliable during development - two attempts
 * introduced errors - which is the reason this fixture is machine-derived.
 */
const NCBI_CODON_TABLES = Object.freeze({
  1: { aa: 'KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF', starts: ['ATG', 'CTG', 'TTG'] },
  2: { aa: 'KNKNTTTT*S*SMIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSSWCWCLFLF', starts: ['ATA', 'ATC', 'ATG', 'ATT', 'GTG'] },
  4: { aa: 'KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSSWCWCLFLF', starts: ['ATA', 'ATC', 'ATG', 'ATT', 'CTG', 'GTG', 'TTA', 'TTG'] },
  5: { aa: 'KNKNTTTTSSSSMIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSSWCWCLFLF', starts: ['ATA', 'ATC', 'ATG', 'ATT', 'GTG', 'TTG'] },
  11: { aa: 'KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF', starts: ['ATA', 'ATC', 'ATG', 'ATT', 'CTG', 'GTG', 'TTG'] }
});

test('ORACLE: every genetic code matches its NCBI table, codon by codon', () => {
  const ids = Object.keys(NCBI_CODON_TABLES);
  assert.deepEqual(
    Object.keys(GENETIC_CODES).sort(), ids.sort(),
    'the set of genetic codes has drifted from the fixture'
  );
  for (const id of ids) {
    const ref = NCBI_CODON_TABLES[id];
    const code = GENETIC_CODES[id];
    const sorted = Object.keys(code.codons).sort();
    assert.equal(sorted.length, 64, `table ${id} does not define 64 codons`);
    const got = sorted.map((c) => code.codons[c]).join('');
    assert.equal(got, ref.aa, `table ${id}: codon assignments differ from NCBI`);
  }
});

test('ORACLE: every genetic code lists the NCBI initiation codons', () => {
  // Start codons are easy to under-specify and the omission is silent: an ORF
  // beginning at a missing initiator is simply never reported. Table 2 was
  // missing GTG until this check was written.
  for (const [id, ref] of Object.entries(NCBI_CODON_TABLES)) {
    assert.deepEqual(
      [...GENETIC_CODES[id].starts].sort(),
      [...ref.starts].sort(),
      `table ${id}: initiation codons differ from NCBI`
    );
    for (const codon of ref.starts) {
      assert.notEqual(
        GENETIC_CODES[id].codons[codon], '*',
        `table ${id}: ${codon} is listed as both an initiator and a stop`
      );
    }
  }
});

/* ================================================================== */
/* Oracle 13: circular topology                                        */
/* ================================================================== */

test('ORACLE: coordinates on a circular molecule lie within the molecule', () => {
  // A circular molecule has no position beyond its own length. A site that
  // straddles the origin is found by scanning a sequence extended by L-1
  // bases, so the cut coordinates derived from it can run past the end and
  // must be brought back onto the circle before they are reported.
  const rnd = prng(4242);
  for (let t = 0; t < 30; t++) {
    const n = 200 + Math.floor(rnd() * 200);
    const core = randSeq(n, 'ACGT', rnd);
    for (const enz of ENZYMES) {
      const L = enz.site.length;
      // Plant the recognition site across the origin.
      const tail = enz.site.slice(0, L - 1);
      const head = enz.site.slice(L - 1);
      const seq = head + core.slice(head.length, n - tail.length) + tail;
      for (const hit of findSites(seq, enz, true)) {
        assert.ok(
          hit.position >= 1 && hit.position <= seq.length,
          `${enz.name}: site position ${hit.position} outside a ${seq.length} bp circle`
        );
        assert.ok(
          hit.cutTop >= 0 && hit.cutTop <= seq.length,
          `${enz.name}: cutTop ${hit.cutTop} outside a ${seq.length} bp circle`
        );
        assert.ok(
          hit.cutBottom >= 0 && hit.cutBottom <= seq.length,
          `${enz.name}: cutBottom ${hit.cutBottom} outside a ${seq.length} bp circle`
        );
      }
    }
  }
});

test('ORACLE: an origin-spanning site is found only when the molecule is circular', () => {
  const rnd = prng(515);
  const core = randSeq(400, 'ACGT', rnd);
  const eco = ENZYMES.find((e) => e.name === 'EcoRI');
  // GAATTC split across the origin: TTC at the start, GAA at the end.
  const seq = 'TTC' + core.slice(3, 397) + 'GAA';
  assert.equal(findSites(seq, eco, false).length, 0, 'a linear molecule has no origin-spanning site');
  const circularHits = findSites(seq, eco, true);
  assert.equal(circularHits.length, 1, 'the circular molecule should carry exactly one EcoRI site');
  assert.equal(circularHits[0].position, 398, 'the site begins 3 bases before the origin');
});

test('ORACLE: a circular digest is invariant under rotation of the origin', () => {
  // A plasmid has no privileged origin, so rotating the sequence must rotate
  // the cut positions and leave the fragment lengths unchanged. This is the
  // circular counterpart of the strand-symmetry oracle.
  const rnd = prng(1234);
  const panel = ['EcoRI', 'BamHI', 'HindIII', 'PstI', 'BsaI'];
  for (let t = 0; t < 25; t++) {
    const n = 600 + Math.floor(rnd() * 400);
    const seq = randSeq(n, 'ACGT', rnd);
    const lengths = (d) => d.fragments.map((f) => f.length).sort((a, b) => a - b).join(',');
    const base = digest(seq, panel, true);
    const baseLengths = lengths(base);
    const total = base.fragments.reduce((a, f) => a + f.length, 0);
    assert.equal(total, n, `circular fragments sum to ${total}, not ${n}`);

    for (const r of [1, 13, Math.floor(n / 3), n - 7, n - 1]) {
      const rotated = seq.slice(r) + seq.slice(0, r);
      const d = digest(rotated, panel, true);
      assert.equal(
        d.fragments.length, base.fragments.length,
        `rotating by ${r} changed the fragment count`
      );
      assert.equal(
        lengths(d), baseLengths,
        `rotating by ${r} changed the fragment lengths`
      );
      assert.equal(d.cuts.length, base.cuts.length, `rotating by ${r} changed the number of cuts`);
    }
  }
});

test('ORACLE: a circular molecule yields as many fragments as it has cuts', () => {
  // A circle cut k times gives k fragments; a line cut k times gives k + 1.
  const rnd = prng(66);
  for (let t = 0; t < 40; t++) {
    const seq = randSeq(500 + Math.floor(rnd() * 500), 'ACGT', rnd);
    const panel = ['EcoRI', 'BamHI', 'HindIII', 'HaeIII', 'AluI'];
    const circ = digest(seq, panel, true);
    const lin = digest(seq, panel, false);
    if (circ.cuts.length > 0) {
      assert.equal(
        circ.fragments.length, circ.cuts.length,
        `a circle with ${circ.cuts.length} cuts gave ${circ.fragments.length} fragments`
      );
    }
    assert.equal(
      lin.fragments.length, lin.cuts.length + 1,
      `a line with ${lin.cuts.length} cuts gave ${lin.fragments.length} fragments`
    );
    assert.equal(lin.fragments.reduce((a, f) => a + f.length, 0), seq.length, 'linear fragments do not tile');
  }
});

/* ================================================================== */
/* Oracle 14: FASTA parsing                                            */
/* ================================================================== */

test('ORACLE: FASTA survives a round trip through the writer and parser', () => {
  // Nothing may be lost or merged. Residues are the payload; the identifier
  // must survive too, since every downstream panel is labelled by it.
  const rnd = prng(31415);
  for (let t = 0; t < 60; t++) {
    const count = 1 + Math.floor(rnd() * 5);
    const records = [];
    for (let i = 0; i < count; i++) {
      records.push({
        id: `seq${i}`,
        header: `seq${i} description ${i}`,
        seq: randSeq(1 + Math.floor(rnd() * 300), 'ACGT', rnd)
      });
    }
    for (const width of [10, 60, 80]) {
      const parsed = parseFasta(toFasta(records, width));
      assert.equal(parsed.length, records.length, `record count changed at width ${width}`);
      for (let i = 0; i < records.length; i++) {
        assert.equal(parsed[i].seq, records[i].seq, `sequence ${i} changed at width ${width}`);
        assert.equal(parsed[i].id, records[i].id, `identifier ${i} changed at width ${width}`);
        assert.equal(parsed[i].header, records[i].header, `header ${i} changed at width ${width}`);
      }
    }
  }
});

test('ORACLE: parsing is independent of line endings and line wrapping', () => {
  // The same sequence must be read from CRLF, CR and LF input, and from any
  // wrapping, since pasted records arrive in all of these forms.
  const seqA = 'ACGTACGTACGTAAACCCGGGTTT';
  const seqB = 'TTTTGGGGCCCCAAAA';
  const lf = `>a desc\n${seqA}\n>b\n${seqB}\n`;
  const reference = parseFasta(lf);
  for (const [label, text] of [
    ['CRLF', lf.replaceAll('\n', '\r\n')],
    ['CR', lf.replaceAll('\n', '\r')],
    ['blank lines', `>a desc\n\n${seqA}\n\n\n>b\n${seqB}\n`],
    ['wrapped', `>a desc\n${seqA.slice(0, 7)}\n${seqA.slice(7)}\n>b\n${seqB}\n`],
    ['internal spaces', `>a desc\n${seqA.slice(0, 7)} ${seqA.slice(7)}\n>b\n${seqB}\n`],
    ['lowercase', lf.toLowerCase().replace('>a desc', '>a desc').replace('>b', '>b')],
    ['legacy ; comments', `>a desc\n; comment\n${seqA}\n>b\n${seqB}\n`],
    ['no trailing newline', lf.trimEnd()]
  ]) {
    const got = parseFasta(text);
    assert.equal(got.length, reference.length, `${label}: record count differs`);
    for (let i = 0; i < reference.length; i++) {
      assert.equal(
        got[i].seq.toUpperCase(), reference[i].seq,
        `${label}: sequence ${i} differs`
      );
    }
  }
});

test('ORACLE: no residue of the input is silently discarded', () => {
  // Whatever the shape of the input, every sequence character outside a header
  // or a comment must appear in some record. A parser that drops a line
  // changes what is analysed without saying so.
  const inputs = [
    '>a\nACGT\n>b\nTTTT\n',
    'ACGTACGT\n>a\nTTTT\n',              // bare line before a header
    'ACGTACGT\nTTTT\n',                  // no header at all
    '>a\n>b\nACGT\n',                    // a record with no sequence
    '\n\nACGT\n>a\nTTTT\n',
    '>a\nAC GT\nAC\tGT\n'
  ];
  for (const text of inputs) {
    const records = parseFasta(text);
    const expected = text
      .split(/\r\n|\r|\n/)
      .map((l) => l.trim())
      .filter((l) => l !== '' && !l.startsWith('>') && !l.startsWith(';'))
      .join('')
      .replace(/\s+/g, '')
      .toUpperCase();
    const got = records.map((r) => r.seq).join('');
    assert.equal(
      got, expected,
      `input ${JSON.stringify(text)}: residues were lost or reordered`
    );
  }
});

test('ORACLE: records are reported with usable identifiers and line numbers', () => {
  const records = parseFasta('>alpha one\nACGT\n>beta two\nTTTT\nGGGG\n>\nCCCC\n');
  assert.equal(records.length, 3);
  assert.deepEqual(records.map((r) => r.id), ['alpha', 'beta', 'seq3'], 'identifiers');
  assert.deepEqual(records.map((r) => r.seq), ['ACGT', 'TTTTGGGG', 'CCCC'], 'sequences');
  assert.deepEqual(records.map((r) => r.line), [1, 3, 6], 'header line numbers');
  // An identifier is always present, so no panel is ever labelled "undefined".
  for (const r of parseFasta('>\nACGT\n>   \nTTTT\n')) {
    assert.ok(r.id && r.id.length > 0, 'a record was produced with no identifier');
  }
});

/* ================================================================== */
/* Oracle 15: melting temperature against primer3                      */
/* ================================================================== */

/**
 * Melting temperatures computed by primer3's `oligotm` with the SantaLucia 1998
 * parameter set and salt correction (`oligotm -tp 1 -sc 1 -n 0 -d 500 -mv 50
 * -dv 0`), primer3 2.6.1. These are an external tool's values, not ours: at the
 * time they were taken SeqEnclave disagreed on every self-complementary oligo,
 * which is how the symmetry correction came to be noticed.
 */
const PRIMER3_TM = Object.freeze({
  GTCTCGACTTGCATAGCTAG: 52.96,
  ATGGTGCATCTGACTCCTGA: 55.74,
  GCGCGCGCGCGCGCGCGCGC: 80.97,   // self-complementary
  AAAAAAAAAAAAAAAAAAAA: 39.00,
  ACGTACGTACGTACGT: 51.08,       // self-complementary
  CGTTGCAACCTGGAATTCGC: 58.18,
  TTGACCTGCAGGCATGCAAG: 58.89,
  GGATCCTCTAGAGTCGACCT: 54.40,
  CAGTCAGTCAGTCAGTCAGTCAGT: 58.50,
  ATCGATCGATCGATCG: 48.28,
  TGCATGCATGCATGCATGCA: 60.90,   // self-complementary
  GACCTGCAGGCATGCAAGCTTGGC: 65.97,
  TGAAGATGCGCATCTTCA: 53.12      // self-complementary
});

test('ORACLE: melting temperatures agree with primer3', () => {
  for (const [oligo, expected] of Object.entries(PRIMER3_TM)) {
    const { tm } = tmNearestNeighbour(oligo, { primerConc: 500, na: 50, mg: 0, dntp: 0 });
    assert.ok(
      Math.abs(tm - expected) < 0.01,
      `${oligo}: ${tm.toFixed(2)} °C, primer3 gives ${expected} °C`
    );
  }
});

test('ORACLE: a self-complementary duplex gets the symmetry treatment', () => {
  // Both strands of a self-complementary duplex are the same molecule, so
  // SantaLucia's concentration term is C_T rather than C_T/4 and the symmetry
  // correction applies. Without them such oligonucleotides read about 1 °C
  // low - a plausible number that disagrees with every other tool.
  const palindromes = ['ACGTACGT', 'GCGCGCGC', 'GAATTC', 'TGCATGCATGCATGCATGCA', 'AAATTT'];
  for (const p of palindromes) {
    assert.equal(p, reverseComplement(p), `${p} is not self-complementary; fix the test`);
    const r = tmNearestNeighbour(p, { primerConc: 500, na: 50 });
    assert.equal(r.selfComplementary, true, `${p} was not recognised as self-complementary`);
  }
  for (const s of ['GTCTCGACTTGCATAGCTAG', 'ATCGATCGATCGATCG', 'AAAAAAAAAAAAAAAAAAAA']) {
    assert.equal(
      tmNearestNeighbour(s, { primerConc: 500, na: 50 }).selfComplementary, false,
      `${s} was wrongly treated as self-complementary`
    );
  }
  // The treatment must raise Tm relative to the unsymmetrised calculation:
  // ln(C_T) > ln(C_T/4) makes the denominator less negative.
  const pal = 'TGCATGCATGCATGCATGCA';
  const r = tmNearestNeighbour(pal, { primerConc: 500, na: 50 });
  assert.ok(r.tm > 60 && r.tm < 62, `self-complementary Tm ${r.tm.toFixed(2)} outside the expected range`);
});

test('ORACLE: the salt correction tracks primer3 across the usable range', () => {
  // primer3 2.6.1, same oligo, -mv varied. A constant offset here would mean a
  // misconfigured comparison; a drifting one, a wrong salt model.
  const oligo = 'GTCTCGACTTGCATAGCTAG';
  const PRIMER3_SALT = { 10: 45.50, 25: 49.71, 50: 52.96, 100: 56.28, 200: 59.66, 500: 64.25 };
  for (const [na, expected] of Object.entries(PRIMER3_SALT)) {
    const { tm } = tmNearestNeighbour(oligo, { primerConc: 500, na: Number(na), mg: 0, dntp: 0 });
    assert.ok(
      Math.abs(tm - expected) < 0.01,
      `[Na+] ${na} mM: ${tm.toFixed(2)} °C, primer3 gives ${expected} °C`
    );
  }
});

/* ================================================================== */
/*  Oracle 16: the shipped codon fixture reproduces the published     */
/*  agreement with EMBOSS chips.                                      */
/*                                                                    */
/*  Agreement with `chips` is reported over four sequences spanning   */
/*  the range of N_c. That claim is only checkable if the fixture     */
/*  shipped here is the one it was measured                           */
/*  on: an earlier version of this package shipped a single sequence  */
/*  sitting exactly at the statistic's floor of 20, which agrees with */
/*  any correct implementation and so demonstrates nothing. These are */
/*  the values EMBOSS chips 6.6.0 printed for the shipped file.       */
/* ================================================================== */

const CHIPS_NC = {
  uniform_synonymous_usage: 60.882,
  mild_bias: 42.511,
  strong_bias: 25.789,
  near_single_codon: 20.266
};

test('oracle: shipped codon fixture matches the published EMBOSS chips values', () => {
  const file = new URL('../docs/validation/04-codon.fasta', import.meta.url);
  const records = parseFasta(readFileSync(file, 'utf8'));

  assert.deepEqual(
    records.map((r) => r.id).sort(),
    Object.keys(CHIPS_NC).sort(),
    'the fixture no longer holds the four records the published comparison used'
  );

  for (const r of records) {
    const d = ncDetails(r.seq);
    assert.ok(d.reliable, `${r.id}: N_c reported unreliable; the fixture must be estimable`);
    assert.ok(
      Math.abs(d.nc - CHIPS_NC[r.id]) < 0.0005,
      `${r.id}: N_c ${d.nc.toFixed(3)} but EMBOSS chips printed ${CHIPS_NC[r.id]}`
    );
  }

  // A fixture that clusters at one end of the scale would pass the checks
  // above and still be worthless as evidence.
  const values = records.map((r) => ncDetails(r.seq).nc);
  assert.ok(
    Math.max(...values) - Math.min(...values) > 35,
    `the fixture spans only ${(Math.max(...values) - Math.min(...values)).toFixed(1)} N_c units`
  );
});

/* ================================================================== */
/*  Oracle 17: a design that finds nothing must say why.              */
/*                                                                    */
/*  Reported from real use: a search returned "no pairs" with advice  */
/*  naming constraints that were not the cause, while the actual      */
/*  causes - a primer length of 200 nt and a melting-temperature      */
/*  window of 0-0 degrees produced by an empty field - went unnamed.  */
/*  A failure report that misdirects is worse than none, because the  */
/*  user relaxes the wrong setting.                                   */
/* ================================================================== */

test('oracle: an empty range field falls back, it does not mean zero', () => {
  // Number('') is 0 and 0 is finite, so a naive guard lets a cleared field
  // become a window of [0, 0] that nothing can satisfy.
  for (const blank of ['', '   ', null, undefined]) {
    assert.deepEqual(parseRange(blank, [57, 63]), [57, 63],
      `a blank field must fall back, got ${JSON.stringify(parseRange(blank, [57, 63]))}`);
  }
  assert.deepEqual(parseRange('0', [57, 63]), [0, 0], 'an explicit zero is still zero');
  assert.deepEqual(parseRange('18-25', [57, 63]), [18, 25]);
});

test('oracle: a failed design names the constraint that actually rejected candidates', () => {
  const template = parseFasta(EXAMPLES.find((e) => e.id === 'primer-demo').fasta)[0].seq;

  // A template that works, so the fixture itself is not the reason.
  const ok = designPrimers(template, { targetStart: 400, targetEnd: 800 });
  assert.ok(ok.pairs.length > 0, 'the control design should succeed');

  // Impossible melting temperature, everything else left alone.
  const badTm = designPrimers(template, { targetStart: 400, targetEnd: 800, minTm: 85, maxTm: 90 });
  assert.equal(badTm.pairs.length, 0);
  const why = explainNoPairs(badTm);
  assert.match(why, /melting temperature/,
    `the explanation must name the melting temperature, got: ${why}`);

  // Impossible GC window must blame GC, not melting temperature.
  const badGc = designPrimers(template, { targetStart: 400, targetEnd: 800, minGc: 95, maxGc: 100 });
  assert.equal(badGc.pairs.length, 0);
  assert.match(explainNoPairs(badGc), /GC content/,
    `the explanation must name GC content, got: ${explainNoPairs(badGc)}`);

  // A target reaching the end of the template leaves no reverse flank, and the
  // message must say what to do rather than only that the side is empty.
  const noFlank = designPrimers(template, { targetStart: 500, targetEnd: template.length });
  assert.equal(noFlank.pairs.length, 0);
  assert.match(explainNoPairs(noFlank), /no reverse primer could be placed.*move the target end/,
    `the explanation must name the remedy, got: ${explainNoPairs(noFlank)}`);

  // Counts are per constraint and overlap, so they need not sum to the number
  // examined - but no single constraint can reject more than were examined.
  for (const t of [badTm.diagnostics.forward, badTm.diagnostics.reverse]) {
    for (const [name, count] of Object.entries(t.rejected)) {
      assert.ok(count <= t.examined,
        `${name} rejected ${count} of only ${t.examined} examined`);
    }
  }
});

/* ================================================================== */
/*  Oracle 18: an impossible geometry is reported as such.            */
/*                                                                    */
/*  Reported from real use, second round. With every filter at its    */
/*  default, a 2,336 nt template and a target of 1-1800 returned "100%*/
/*  of 8 forward candidates failed on melting temperature". Both      */
/*  halves were misleading: the melting temperature was irrelevant,   */
/*  and the 8 candidates were manufactured by a fallback that placed  */
/*  primers inside the target when no flank existed. The real cause   */
/*  was arithmetic - a 1,800 nt target cannot sit inside a product    */
/*  capped at 1,000 nt - and no filter setting could have fixed it.   */
/* ================================================================== */

const syntheticTemplate = (length) => {
  let s = '', x = 7;
  while (s.length < length) { x = (Math.imul(x, 1103515245) + 12345) >>> 0; s += 'ACGT'[x >>> 30]; }
  return s;
};

test('oracle: a target larger than the maximum product is reported as impossible', () => {
  const t = syntheticTemplate(2336);
  const r = designPrimers(t, { targetStart: 1, targetEnd: 1800, minProduct: 100, maxProduct: 1000 });

  assert.equal(r.pairs.length, 0);
  const why = explainNoPairs(r);
  assert.match(why, /product has to\s+contain the whole target|contain the whole target/,
    `the explanation must name the geometry, got: ${why}`);
  assert.doesNotMatch(why, /melting temperature/,
    `melting temperature is not the cause and must not be blamed: ${why}`);
});

test('oracle: no flank means no candidates, not candidates inside the target', () => {
  const t = syntheticTemplate(2336);

  // Target starts at base 1: there is no template before it at all.
  const r = designPrimers(t, { targetStart: 1, targetEnd: 1800, minProduct: 100, maxProduct: 2000 });
  assert.equal(r.diagnostics.forward.examined, 0,
    'a primer cannot be placed where there is no template, so none should be examined');
  assert.match(explainNoPairs(r), /no forward primer could be placed/);

  // Target reaching the final base: no template after it.
  const r2 = designPrimers(t, { targetStart: 600, targetEnd: t.length });
  assert.equal(r2.diagnostics.reverse.examined, 0);

  // Every candidate that IS examined must lie outside the target.
  const ok = designPrimers(t, { targetStart: 600, targetEnd: 900 });
  assert.ok(ok.pairs.length > 0, 'the control design should succeed');
  for (const p of ok.pairs) {
    assert.ok(p.forward.end <= 600, `forward primer ends at ${p.forward.end}, inside the target`);
    assert.ok(p.reverse.start >= 900, `reverse primer starts at ${p.reverse.start}, inside the target`);
  }
});

/* ================================================================== */
/*  Oracle 19: a design needs no coordinates.                         */
/*                                                                    */
/*  Asked by a user: how is a new researcher supposed to know the     */
/*  target starts at X and ends at Y? They are not. primer3 and       */
/*  Primer-BLAST treat the target as optional and scan the whole      */
/*  template by default. Requiring coordinates made the tool demand   */
/*  the answer it exists to provide, and its default state - target   */
/*  spanning the entire sequence - was one that can never succeed.    */
/* ================================================================== */

test('oracle: primers can be designed with no target at all', () => {
  const t = syntheticTemplate(2336);
  const r = designPrimers(t, { minProduct: 100, maxProduct: 1000 });

  assert.ok(r.pairs.length > 0, 'a bare template with only a product range must yield pairs');
  assert.equal(r.geometry.wholeTemplate, true);

  for (const p of r.pairs) {
    assert.ok(p.productSize >= 100 && p.productSize <= 1000,
      `product ${p.productSize} is outside the requested range`);
    assert.ok(p.reverse.start > p.forward.end, 'primers must not overlap');
    assert.ok(Math.abs(p.forward.tm - p.reverse.tm) <= 2,
      `pair Tm differs by ${Math.abs(p.forward.tm - p.reverse.tm).toFixed(1)} degrees`);
    // The amplicon must actually be the template between the primers.
    assert.equal(p.amplicon, t.slice(p.forward.start - 1, p.reverse.end));
    assert.ok(p.amplicon.startsWith(p.forward.seq),
      'the amplicon must begin with the forward primer');
  }

  // Pairs must be ranked, best first.
  const penalties = r.pairs.map((p) => p.penalty);
  assert.deepEqual(penalties, [...penalties].sort((a, b) => a - b),
    'pairs must be returned in rank order');

  // Candidates must be spread, not clustered in one stretch of the template:
  // that is what makes a target-free search find partners at valid distances.
  const starts = r.pairs.map((p) => p.forward.start);
  assert.ok(Math.max(...starts) - Math.min(...starts) > 200,
    'forward primers are clustered; the search is not covering the template');
});

/* ================================================================== */
/* Oracle 24: regressions for the defects found in a pre-release      */
/*            review. Each pins the behaviour that was wrong, against  */
/*            a source independent of the implementation.              */
/* ================================================================== */

test('ORACLE: the divalent correction is von Ahsen\'s published relation', () => {
  // von Ahsen, Wittwer & Schutz (2001) Clin Chem 47:1956-1961 fit
  //   [Na+]eq = [monovalent] + 120 * sqrt([Mg2+] - [dNTP])   (mmol/L)
  // to 475 duplexes. The relation is sub-linear in [Mg2+]; a linear
  // substitute agrees only at the single concentration it was fitted at.
  const p = 'GTCTCGACTTGCATAGCTAG';
  for (const [na, mg, dntp] of [[50, 1.5, 0.2], [50, 3, 0], [0, 2, 0.8], [200, 1.5, 0.2]]) {
    const got = tmNearestNeighbour(p, { na, mg, dntp }).naEff;
    const expected = na + 120 * Math.sqrt(Math.max(0, mg - dntp));
    assert.ok(Math.abs(got - expected) < 1e-9,
      `[Na+]eq at ${na}/${mg}/${dntp} was ${got}, published relation gives ${expected}`);
  }
  // dNTPs at or above [Mg2+] leave no free divalent cation.
  assert.equal(tmNearestNeighbour(p, { na: 50, mg: 0.2, dntp: 2 }).naEff, 50);
  assert.equal(tmNearestNeighbour(p, { na: 50, mg: 1, dntp: 1 }).naEff, 50);
});

test('ORACLE: Tm agrees with primer3 under PCR conditions, not only at zero Mg2+', () => {
  // primer3 2.6.1 `oligotm -tp 1 -sc 1`, run at 500 nM oligo, 50 mM Na+,
  // 1.5 mM Mg2+, 0.2 mM dNTP: the interface defaults, and the conditions a
  // primer is actually used under. The earlier linear divalent conversion
  // agreed with primer3 only at Mg2+ = 0, which is the one condition no
  // polymerase works in, so the published agreement never covered the
  // regime the tool is used in.
  const conditions = { primerConc: 500, na: 50, mg: 1.5, dntp: 0.2 };
  const published = {
    GTCTCGACTTGCATAGCTAG: 59.326,
    ATGGTGCATCTGACTCCTGA: 62.469,
    CGTTGCAACCTGGAATTCGC: 64.555,
    GCGCGCGCGCGCGCGCGCGC: 87.057
  };
  for (const [oligo, expected] of Object.entries(published)) {
    const got = tmNearestNeighbour(oligo, conditions).tm;
    assert.ok(Math.abs(got - expected) < 0.01,
      `${oligo}: SeqEnclave ${got.toFixed(3)} degC, primer3 ${expected} degC`);
  }
});

test('ORACLE: a semi-global score describes the alignment it emits', () => {
  // The reported score and the emitted columns are two statements about the
  // same alignment. Rescoring the columns, with terminal gaps free, must
  // return the reported score; otherwise the traceback is not the path the
  // score was taken along, and the identity and gap counts drawn from those
  // columns describe a different alignment from the one that was scored.
  const rescore = (r) => {
    const { alignedA: a, alignedB: b } = r;
    let lo = 0;
    let hi = a.length;
    while (lo < hi && (a[lo] === '-' || b[lo] === '-')) lo++;
    while (hi > lo && (a[hi - 1] === '-' || b[hi - 1] === '-')) hi--;
    let s = 0;
    let open = 0;
    for (let i = lo; i < hi; i++) {
      if (a[i] === '-' || b[i] === '-') {
        const which = a[i] === '-' ? 1 : 2;
        s -= open === which ? 0.5 : 10;
        open = which;
      } else {
        s += EDNAFULL[a[i]][b[i]];
        open = 0;
      }
    }
    return s;
  };
  const rnd = prng(4821);
  const seq = (n) => randSeq(n, 'ACGT', rnd);
  for (let t = 0; t < 400; t++) {
    const core = seq(15 + Math.floor(rnd() * 25));
    const a = seq(Math.floor(rnd() * 12)) + core + seq(Math.floor(rnd() * 12));
    const b = seq(Math.floor(rnd() * 12)) + core + seq(Math.floor(rnd() * 12));
    const r = align(a, b, { freeEndGaps: true, gapOpen: 10, gapExtend: 0.5 });
    assert.ok(Math.abs(rescore(r) - r.score) < 1e-6,
      `semi-global score ${r.score} but the emitted columns score ${rescore(r)}\n` +
      `${r.alignedA}\n${r.alignedB}`);
  }
});

test('ORACLE: a local alignment never begins or ends with a gap', () => {
  // A Smith-Waterman alignment is bounded by aligned residues by definition:
  // a terminal gap column scores nothing and would simply be dropped. Leading
  // gap columns also displace the reported start coordinate.
  const rnd = prng(1947);
  for (let t = 0; t < 300; t++) {
    const core = randSeq(12 + Math.floor(rnd() * 20), 'ACGT', rnd);
    const a = randSeq(Math.floor(rnd() * 15), 'ACGT', rnd) + core + randSeq(Math.floor(rnd() * 10), 'ACGT', rnd);
    const b = randSeq(Math.floor(rnd() * 15), 'ACGT', rnd) + core + randSeq(Math.floor(rnd() * 10), 'ACGT', rnd);
    const r = align(a, b, { mode: 'local' });
    if (r.alignmentLength === 0) continue;
    for (const [name, s] of [['A', r.alignedA], ['B', r.alignedB]]) {
      assert.notEqual(s[0], '-', `local alignment of ${name} starts with a gap: ${s}`);
      assert.notEqual(s[s.length - 1], '-', `local alignment of ${name} ends with a gap: ${s}`);
    }
    // The reported span must address the residues actually aligned.
    assert.equal(a.slice(r.span.aStart - 1, r.span.aEnd), r.alignedA.replace(/-/g, ''));
    assert.equal(b.slice(r.span.bStart - 1, r.span.bEnd), r.alignedB.replace(/-/g, ''));
  }
});

test('ORACLE: no designed primer overlaps the target it is meant to flank', () => {
  // A target is the region the product must contain. A primer lying inside it
  // is not a flanking primer, and its 3' end would sit within the sequence the
  // user asked to amplify.
  const template = parseFasta(EXAMPLES.find((e) => e.id === 'primer-demo').fasta)[0].seq;
  let pairs = 0;
  for (let start = 300; start < 700; start += 23) {
    const end = start + 150;
    const res = designPrimers(template, { targetStart: start, targetEnd: end });
    for (const p of res.pairs) {
      pairs++;
      assert.ok(p.forward.end < start,
        `forward primer ${p.forward.start}-${p.forward.end} runs into target ${start}-${end}`);
      assert.ok(p.reverse.start > end,
        `reverse primer ${p.reverse.start}-${p.reverse.end} runs into target ${start}-${end}`);
    }
  }
  assert.ok(pairs > 50, `only ${pairs} pairs examined; the check is not exercising the design`);
});

test('ORACLE: the CAI reference set is the published Sharp & Li index', () => {
  // CAI is defined only relative to its reference set, so a value is
  // meaningless unless the reference is identifiable. These are the relative
  // adaptiveness values of Sharp & Li (1987), Table 1, as distributed with
  // Biopython and EMBOSS. Checked here against the defining property rather
  // than by copying the table: every synonymous family must contain exactly
  // the published maximum, and the published values for a sample of codons
  // whose relative ranking is the point of the index.
  const w = relativeAdaptiveness(ECOLI_HIGH_EXPRESSION, 1);
  for (const [codon, value] of Object.entries({
    CTG: 1, CTA: 0.007, TTA: 0.02, CGT: 1, CGC: 0.356, AGG: 0.002,
    GCT: 1, GCA: 0.586, GCC: 0.122, AAC: 1, AAT: 0.051, GGT: 1, GGA: 0.01
  })) {
    assert.ok(Math.abs(w[codon] - value) < 1e-9,
      `w(${codon}) is ${w[codon]}, the published index gives ${value}`);
  }
  // A table of weights is already normalised, so deriving weights from it is
  // the identity: the reference cannot drift by being passed through the
  // pipeline twice.
  for (const [codon, value] of Object.entries(ECOLI_HIGH_EXPRESSION)) {
    if (GENETIC_CODES['1'].codons[codon] === '*') continue;
    assert.ok(Math.abs(w[codon] - value) < 1e-12, `${codon} changed on normalisation`);
  }
  // Stop codons carry no weight and are excluded from CAI by definition.
  for (const stop of ['TAA', 'TAG', 'TGA']) {
    assert.equal(ECOLI_HIGH_EXPRESSION[stop], undefined, `${stop} is in the reference index`);
  }
});

test('ORACLE: PROSITE terminal anchors denote what the syntax defines', () => {
  // "<" anchors to the N-terminus and ">" to the C-terminus. Translating them
  // after the element rules left the anchor character in front of the element,
  // so the element rule no longer matched and the pattern compiled to a
  // regular expression that did not denote it.
  for (const [pattern, expected] of Object.entries({
    '<A-x-[ST]': '^A.[ST]',
    '<{P}-A': '^[^P]A',
    '<x(3)-G': '^.{3}G',
    'A-x(2)-G>': 'A.{2}G$',
    '<M-A-[KR]>': '^MA[KR]$'
  })) {
    assert.equal(prositeToRegexSource(pattern), expected, `PROSITE pattern ${pattern}`);
    assert.doesNotThrow(() => new RegExp(prositeToRegexSource(pattern)));
  }
  // An anchored pattern matches only at the terminus it names.
  const hits = (p, s) => findMotifs(s, p, { syntax: 'prosite', bothStrands: false }).hits.length;
  assert.equal(hits('<M-A-K', 'MAKGGGMAK'), 1, 'an N-terminal anchor matched elsewhere');
  assert.equal(hits('<M-A-K', 'GGMAK'), 0, 'an N-terminal anchor matched off the terminus');
  assert.equal(hits('A-K-G>', 'AKGGGAKG'), 1, 'a C-terminal anchor matched elsewhere');
});

test('ORACLE: bundled examples are what their headers and labels say they are', () => {
  // An example is the first thing a new user runs and the last thing anyone
  // tests. A record whose header states a length or a molecule it does not
  // have teaches the wrong expectation, silently.
  for (const ex of EXAMPLES) {
    for (const rec of parseFasta(ex.fasta)) {
      const isProtein = ex.type === 'protein';
      const guessed = guessSequenceType(rec.seq);
      assert.equal(guessed, isProtein ? 'protein' : 'dna',
        `example "${ex.id}" is declared ${ex.type} but infers as ${guessed}`);
      // A length stated in the header must be the length of the record under
      // it, in the units the header uses: "1542bp" of a nucleotide record is
      // its own length, while "150aa" of a nucleotide record is the length of
      // what it encodes, which is the same claim one translation away.
      const stated = /_(\d+)(aa|bp|nt)\b/.exec(rec.header);
      if (stated) {
        const claimed = Number(stated[1]);
        const measured = stated[2] === 'aa' && !isProtein
          ? Math.max(0, ...findOrfs(rec.seq, { minAa: 1 }).map((o) => o.aaLength))
          : rec.seq.length;
        assert.equal(measured, claimed,
          `"${rec.header}" states ${claimed} ${stated[2]} but holds ${measured}`);
      }
    }
  }
});
