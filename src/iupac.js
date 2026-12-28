/**
 * IUPAC nucleotide ambiguity handling.
 * Reference: Cornish-Bowden A. (1985) Nucleic Acids Res 13:3021-3030.
 */

/** Canonical unambiguous DNA bases. */
export const DNA_BASES = ['A', 'C', 'G', 'T'];

/** Map of IUPAC code -> set of bases it represents. */
export const IUPAC_DNA = Object.freeze({
  A: 'A', C: 'C', G: 'G', T: 'T', U: 'T',
  R: 'AG', Y: 'CT', S: 'CG', W: 'AT', K: 'GT', M: 'AC',
  B: 'CGT', D: 'AGT', H: 'ACT', V: 'ACG',
  N: 'ACGT'
});

/** Watson-Crick complement, ambiguity-aware, case preserving. */
export const COMPLEMENT = Object.freeze({
  A: 'T', C: 'G', G: 'C', T: 'A', U: 'A',
  R: 'Y', Y: 'R', S: 'S', W: 'W', K: 'M', M: 'K',
  B: 'V', V: 'B', D: 'H', H: 'D',
  N: 'N', '-': '-', '.': '.'
});

const AMBIG_ENTRIES = Object.entries(IUPAC_DNA)
  .filter(([code]) => code !== 'U')
  .map(([code, bases]) => [code, bases.split('').sort().join('')]);

/** Reverse lookup: sorted base set -> IUPAC code (e.g. "AG" -> "R"). */
export const BASES_TO_IUPAC = Object.freeze(
  Object.fromEntries(AMBIG_ENTRIES.map(([code, bases]) => [bases, code]))
);

/**
 * True if `code` (an IUPAC symbol) can represent `base` (an unambiguous base).
 * @param {string} code
 * @param {string} base
 * @returns {boolean}
 */
export function matchesBase(code, base) {
  const set = IUPAC_DNA[code.toUpperCase()];
  return set ? set.includes(base.toUpperCase()) : false;
}

/**
 * Convert an IUPAC pattern into a regular-expression source string.
 * Used by motif search and restriction-site scanning.
 * @param {string} pattern
 * @returns {string}
 */
export function iupacToRegexSource(pattern) {
  return pattern
    .toUpperCase()
    .split('')
    .map((code) => {
      const set = IUPAC_DNA[code];
      if (!set) throw new Error(`Invalid IUPAC code in pattern: "${code}"`);
      return set.length === 1 ? set : `[${set}]`;
    })
    .join('');
}

/** Number of distinct sequences an IUPAC pattern can match. */
export function degeneracy(pattern) {
  return pattern
    .toUpperCase()
    .split('')
    .reduce((acc, code) => {
      const set = IUPAC_DNA[code];
      if (!set) throw new Error(`Invalid IUPAC code in pattern: "${code}"`);
      return acc * set.length;
    }, 1);
}
