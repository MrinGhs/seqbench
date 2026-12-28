/**
 * Genetic codes and translation.
 * Codon tables follow the NCBI translation-table numbering
 * (https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi).
 */
import { backTranscribe, clean, reverseComplement } from './sequence.js';
import { IUPAC_DNA } from './iupac.js';

const BASES = ['T', 'C', 'A', 'G'];

/** Build a codon->aa map from the 64-character NCBI AA string (TTT..GGG order). */
function buildTable(aaString, startString) {
  const map = {};
  const starts = new Set();
  let i = 0;
  for (const b1 of BASES) {
    for (const b2 of BASES) {
      for (const b3 of BASES) {
        const codon = b1 + b2 + b3;
        map[codon] = aaString[i];
        if (startString[i] === 'M') starts.add(codon);
        i++;
      }
    }
  }
  return { map, starts };
}

const RAW_TABLES = {
  1: {
    name: 'Standard',
    aa: 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',
    st: '---M------**--*----M---------------M----------------------------'
  },
  2: {
    name: 'Vertebrate mitochondrial',
    aa: 'FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG',
    st: '----------**--------------------MMMM----------**---M------------'
  },
  4: {
    name: 'Mold / protozoan mitochondrial; Mycoplasma',
    aa: 'FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',
    st: '--MM------**-------M------------MMMM---------------M------------'
  },
  5: {
    name: 'Invertebrate mitochondrial',
    aa: 'FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG',
    st: '---M------**--------------------MMMM---------------M------------'
  },
  11: {
    name: 'Bacterial, archaeal and plant plastid',
    aa: 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',
    st: '---M------**--*----M------------MMMM---------------M------------'
  }
};

/** Available genetic codes, keyed by NCBI table id. */
export const GENETIC_CODES = Object.freeze(
  Object.fromEntries(
    Object.entries(RAW_TABLES).map(([id, t]) => {
      const { map, starts } = buildTable(t.aa, t.st);
      return [id, Object.freeze({ id: Number(id), name: t.name, codons: Object.freeze(map), starts: Object.freeze([...starts]) })];
    })
  )
);

/** Three-letter codes, for the pretty-printed protein view. */
export const AA3 = Object.freeze({
  A: 'Ala', R: 'Arg', N: 'Asn', D: 'Asp', C: 'Cys', Q: 'Gln', E: 'Glu', G: 'Gly',
  H: 'His', I: 'Ile', L: 'Leu', K: 'Lys', M: 'Met', F: 'Phe', P: 'Pro', S: 'Ser',
  T: 'Thr', W: 'Trp', Y: 'Tyr', V: 'Val', '*': 'Ter', X: 'Xaa'
});

/**
 * Translate a single codon, resolving IUPAC ambiguity when every expansion
 * gives the same residue (e.g. GGN -> Gly); otherwise "X".
 * @param {string} codon
 * @param {number|string} [codeId=1]
 */
export function translateCodon(codon, codeId = 1) {
  const code = GENETIC_CODES[String(codeId)] || GENETIC_CODES['1'];
  const c = backTranscribe(codon);
  if (c.length !== 3) return '';
  const direct = code.codons[c];
  if (direct) return direct;

  const sets = c.split('').map((b) => IUPAC_DNA[b]);
  if (sets.some((s) => !s)) return 'X';
  const combos = sets[0].length * sets[1].length * sets[2].length;
  if (combos > 64) return 'X';
  let aa = null;
  for (const b1 of sets[0]) {
    for (const b2 of sets[1]) {
      for (const b3 of sets[2]) {
        const r = code.codons[b1 + b2 + b3];
        if (aa === null) aa = r;
        else if (aa !== r) return 'X';
      }
    }
  }
  return aa ?? 'X';
}

/**
 * Translate a nucleotide sequence in one frame.
 * @param {string} seq
 * @param {Object} [opts]
 * @param {number} [opts.frame=1]        1, 2 or 3 (offset = frame-1).
 * @param {number|string} [opts.code=1]  NCBI table id.
 * @param {boolean} [opts.toStop=false]  Stop at the first terminator.
 * @returns {string}
 */
export function translate(seq, opts = {}) {
  const { frame = 1, code = 1, toStop = false } = opts;
  const s = backTranscribe(clean(seq)).slice(frame - 1);
  let out = '';
  for (let i = 0; i + 3 <= s.length; i += 3) {
    const aa = translateCodon(s.slice(i, i + 3), code);
    if (toStop && aa === '*') break;
    out += aa;
  }
  return out;
}

/**
 * All six reading frames.
 * @param {string} seq
 * @param {number|string} [code=1]
 * @returns {{frame: string, strand: "+"|"-", offset: number, protein: string}[]}
 */
export function sixFrames(seq, code = 1) {
  const fwd = backTranscribe(clean(seq));
  const rev = reverseComplement(fwd);
  const frames = [];
  for (let f = 1; f <= 3; f++) frames.push({ frame: `+${f}`, strand: '+', offset: f - 1, protein: translate(fwd, { frame: f, code }) });
  for (let f = 1; f <= 3; f++) frames.push({ frame: `-${f}`, strand: '-', offset: f - 1, protein: translate(rev, { frame: f, code }) });
  return frames;
}

/** Protein molecular weight (average isotopic masses, Da). */
const AA_MW = {
  A: 71.0788, R: 156.1875, N: 114.1038, D: 115.0886, C: 103.1388, Q: 128.1307,
  E: 129.1155, G: 57.0519, H: 137.1411, I: 113.1594, L: 113.1594, K: 128.1741,
  M: 131.1926, F: 147.1766, P: 97.1167, S: 87.0782, T: 101.1051, W: 186.2132,
  Y: 163.176, V: 99.1326, X: 110.0
};

/** pKa values (Lehninger) for isoelectric-point estimation. */
const PKA = { Cterm: 3.65, Nterm: 8.2, D: 3.65, E: 4.25, C: 8.18, Y: 10.07, H: 6.0, K: 10.53, R: 12.48 };

/** Average molecular weight of a polypeptide in daltons. */
export function proteinMolecularWeight(protein) {
  const p = protein.replace(/[^A-Z]/g, '').replace(/\*/g, '');
  if (!p) return 0;
  let mw = 18.01528; // water
  for (const aa of p) mw += AA_MW[aa] ?? AA_MW.X;
  return mw;
}

/** Theoretical pI by bisection on net charge. */
export function isoelectricPoint(protein) {
  const p = protein.replace(/\*/g, '').replace(/[^A-Z]/g, '');
  if (!p) return NaN;
  const count = (aa) => (p.match(new RegExp(aa, 'g')) || []).length;
  const n = { D: count('D'), E: count('E'), C: count('C'), Y: count('Y'), H: count('H'), K: count('K'), R: count('R') };
  const charge = (pH) => {
    const pos = (pk, num) => num * (1 / (1 + 10 ** (pH - pk)));
    const neg = (pk, num) => -num * (1 / (1 + 10 ** (pk - pH)));
    return (
      pos(PKA.Nterm, 1) + pos(PKA.K, n.K) + pos(PKA.R, n.R) + pos(PKA.H, n.H) +
      neg(PKA.Cterm, 1) + neg(PKA.D, n.D) + neg(PKA.E, n.E) + neg(PKA.C, n.C) + neg(PKA.Y, n.Y)
    );
  };
  let lo = 0;
  let hi = 14;
  for (let i = 0; i < 100; i++) {
    const mid = (lo + hi) / 2;
    if (charge(mid) > 0) lo = mid;
    else hi = mid;
  }
  return (lo + hi) / 2;
}

/** GRAVY index (Kyte & Doolittle 1982, J Mol Biol 157:105-132). */
const HYDROPATHY = {
  A: 1.8, R: -4.5, N: -3.5, D: -3.5, C: 2.5, Q: -3.5, E: -3.5, G: -0.4, H: -3.2,
  I: 4.5, L: 3.8, K: -3.9, M: 1.9, F: 2.8, P: -1.6, S: -0.8, T: -0.7, W: -0.9,
  Y: -1.3, V: 4.2
};

export function gravy(protein) {
  const p = protein.replace(/[^A-Z]/g, '').replace(/\*/g, '');
  if (!p) return NaN;
  let sum = 0;
  let n = 0;
  for (const aa of p) {
    if (HYDROPATHY[aa] !== undefined) { sum += HYDROPATHY[aa]; n++; }
  }
  return n ? sum / n : NaN;
}

/** Amino-acid composition counts and percentages. */
export function aaComposition(protein) {
  const p = protein.replace(/[^A-Z*]/g, '');
  const counts = {};
  for (const aa of p) counts[aa] = (counts[aa] || 0) + 1;
  const total = p.length || 1;
  return Object.entries(counts)
    .sort((a, b) => b[1] - a[1])
    .map(([aa, count]) => ({ aa, name: AA3[aa] ?? aa, count, percent: (count / total) * 100 }));
}
