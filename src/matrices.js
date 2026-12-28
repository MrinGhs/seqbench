/**
 * Substitution matrices.
 * BLOSUM62: Henikoff S & Henikoff JG (1992) PNAS 89:10915-10919.
 * NUC.4.4 (EDNAFULL): NCBI/EMBOSS default nucleotide matrix, IUPAC-aware.
 */

const BLOSUM62_ORDER = 'ARNDCQEGHILKMFPSTWYVBZX*'.split('');

// Lower-triangular rows of BLOSUM62 in BLOSUM62_ORDER.
const BLOSUM62_ROWS = [
  [4],
  [-1, 5],
  [-2, 0, 6],
  [-2, -2, 1, 6],
  [0, -3, -3, -3, 9],
  [-1, 1, 0, 0, -3, 5],
  [-1, 0, 0, 2, -4, 2, 5],
  [0, -2, 0, -1, -3, -2, -2, 6],
  [-2, 0, 1, -1, -3, 0, 0, -2, 8],
  [-1, -3, -3, -3, -1, -3, -3, -4, -3, 4],
  [-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4],
  [-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5],
  [-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5],
  [-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6],
  [-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7],
  [1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4],
  [0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5],
  [-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11],
  [-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7],
  [0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4],
  [-2, -1, 3, 4, -3, 0, 1, -1, 0, -3, -4, 0, -3, -3, -2, 0, -1, -4, -3, -3, 4],
  [-1, 0, 0, 1, -3, 3, 4, -2, 0, -3, -3, 1, -1, -3, -1, 0, -1, -3, -2, -2, 1, 4],
  [0, -1, -1, -1, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -2, 0, 0, -2, -1, -1, -1, -1, -1],
  [-4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, 1]
];

function expand(order, rows) {
  const m = {};
  for (const a of order) m[a] = {};
  for (let i = 0; i < order.length; i++) {
    for (let j = 0; j <= i; j++) {
      const v = rows[i][j];
      m[order[i]][order[j]] = v;
      m[order[j]][order[i]] = v;
    }
  }
  return m;
}

export const BLOSUM62 = Object.freeze(expand(BLOSUM62_ORDER, BLOSUM62_ROWS));

/** EDNAFULL / NUC.4.4 — match +5, mismatch -4, with ambiguity averaging. */
const NUC_ORDER = 'ATGCSWRYKMBVHDN'.split('');
const NUC_ROWS = [
  [5],
  [-4, 5],
  [-4, -4, 5],
  [-4, -4, -4, 5],
  [-4, -4, 1, 1, -1],
  [1, 1, -4, -4, -4, -1],
  [1, -4, 1, -4, -2, -2, -1],
  [-4, 1, -4, 1, -2, -2, -4, -1],
  [-4, 1, 1, -4, -2, -2, -2, -2, -1],
  [1, -4, -4, 1, -2, -2, -2, -2, -4, -1],
  [-4, -1, -1, -1, -1, -3, -3, -1, -1, -3, -1],
  [-1, -4, -1, -1, -1, -3, -1, -3, -3, -1, -2, -1],
  [-1, -1, -4, -1, -3, -1, -3, -1, -3, -1, -2, -2, -1],
  [-1, -1, -1, -4, -3, -1, -1, -3, -1, -3, -2, -2, -2, -1],
  [-2, -2, -2, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1]
];

export const EDNAFULL = Object.freeze(expand(NUC_ORDER, NUC_ROWS));

/** Simple identity matrix generator (match/mismatch). */
export function identityMatrix(alphabet, match = 1, mismatch = -1) {
  const m = {};
  for (const a of alphabet) {
    m[a] = {};
    for (const b of alphabet) m[a][b] = a === b ? match : mismatch;
  }
  return m;
}

export const MATRICES = Object.freeze({
  EDNAFULL: { name: 'EDNAFULL (NUC.4.4)', type: 'dna', matrix: EDNAFULL, gapOpen: 10, gapExtend: 0.5 },
  BLOSUM62: { name: 'BLOSUM62', type: 'protein', matrix: BLOSUM62, gapOpen: 11, gapExtend: 1 },
  IDENTITY_DNA: { name: 'Identity (+1/-1)', type: 'dna', matrix: identityMatrix('ACGTN'), gapOpen: 5, gapExtend: 1 }
});
