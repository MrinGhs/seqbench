/**
 * Oligonucleotide melting-temperature models.
 *
 * Primary model: unified nearest-neighbour thermodynamics
 *   SantaLucia J Jr (1998) PNAS 95:1460-1465.
 * Salt correction:
 *   SantaLucia J Jr (1998), entropic form: dS + 0.368 * (N-1) * ln([Na+]).
 * Divalent-cation to monovalent conversion:
 *   von Ahsen N et al. (2001) Clin Chem 47:1956-1961
 *   ([Na+]eq = [monovalent] + 120 * sqrt([Mg2+] - [dNTP]), concentrations in mM).
 * Comparative models: Wallace rule (Wallace RB et al. 1979, NAR 6:3543) and
 * the GC-content formula of Marmur & Doty (1962) J Mol Biol 5:109.
 */
import { backTranscribe, gcContent, reverseComplement } from './sequence.js';

const R = 1.987; // cal·K⁻¹·mol⁻¹

/** ΔH (kcal/mol), ΔS (cal/mol·K) for Watson-Crick nearest neighbours. */
const NN = Object.freeze({
  AA: [-7.9, -22.2], TT: [-7.9, -22.2],
  AT: [-7.2, -20.4],
  TA: [-7.2, -21.3],
  CA: [-8.5, -22.7], TG: [-8.5, -22.7],
  GT: [-8.4, -22.4], AC: [-8.4, -22.4],
  CT: [-7.8, -21.0], AG: [-7.8, -21.0],
  GA: [-8.2, -22.2], TC: [-8.2, -22.2],
  CG: [-10.6, -27.2],
  GC: [-9.8, -24.4],
  GG: [-8.0, -19.9], CC: [-8.0, -19.9]
});

const INIT_GC = [0.1, -2.8];
const INIT_AT = [2.3, 4.1];

/** Symmetry correction for a self-complementary duplex, cal mol⁻¹ K⁻¹ (SantaLucia 1998). */
const SYM_DS = -1.4;

/**
 * Nearest-neighbour Tm (°C).
 *
 * Self-complementary sequences are detected and handled as SantaLucia (1998)
 * prescribes: the symmetry correction ΔS°(sym) = −1.4 cal mol⁻¹ K⁻¹ is applied
 * and the concentration term uses the total strand concentration C_T rather
 * than C_T/4, because both strands of such a duplex are the same molecule.
 *
 * @param {string} seq  Primer sequence (DNA).
 * @param {Object} [opts]
 * @param {number} [opts.primerConc=500]  Total strand concentration, nM.
 * @param {number} [opts.na=50]           Monovalent cation, mM.
 * @param {number} [opts.mg=0]            Mg²⁺, mM (converted to Na⁺ equivalent).
 * @param {number} [opts.dntp=0]          dNTP total, mM (chelates Mg²⁺).
 * @returns {{tm: number, dH: number, dS: number, naEff: number}}
 */
export function tmNearestNeighbour(seq, opts = {}) {
  const { primerConc = 500, na = 50, mg = 0, dntp = 0 } = opts;
  const s = backTranscribe(seq).replace(/[^ACGT]/g, '');
  if (s.length < 2) return { tm: NaN, dH: NaN, dS: NaN, naEff: NaN };

  let dH = 0;
  let dS = 0;
  for (let i = 0; i < s.length - 1; i++) {
    const pair = NN[s.slice(i, i + 2)];
    if (!pair) continue;
    dH += pair[0];
    dS += pair[1];
  }
  for (const end of [s[0], s[s.length - 1]]) {
    const init = end === 'G' || end === 'C' ? INIT_GC : INIT_AT;
    dH += init[0];
    dS += init[1];
  }

  // Free Mg2+ after dNTP chelation (1:1 stoichiometry), converted to monovalent
  // equivalents by the relation von Ahsen et al. (2001) fit to 475 duplexes:
  //
  //   [Na+]eq = [monovalent] + 120 * sqrt([Mg2+] - [dNTP])        (mmol/L)
  //
  // The square root is not decoration: divalent screening of the phosphate
  // backbone does not scale linearly with concentration. An earlier version
  // here used a linear 140 x ([Mg2+] - [dNTP]), which is the form quoted for a
  // *single* condition rather than the published relation; at the interface
  // defaults (1.5 mM Mg2+, 0.2 mM dNTP) it overstates [Na+]eq by 45 mM and the
  // melting temperature by about 1 degC, in the direction that makes a primer
  // look more stable than it is. Where dNTPs chelate all the Mg2+ there is no
  // divalent contribution at all.
  const freeMg = Math.max(0, mg - dntp);
  const naEff = na + (freeMg > 0 ? 120 * Math.sqrt(freeMg) : 0); // mM Na+ equivalents
  const naMol = Math.max(naEff, 1e-6) / 1000;
  const dSsalt = dS + 0.368 * (s.length - 1) * Math.log(naMol);

  // A self-complementary duplex is formed from two copies of one molecule, so
  // the bimolecular concentration term is C_T, not C_T/4, and SantaLucia's
  // symmetry correction applies. Omitting both shifts such oligonucleotides by
  // about 1 °C - small, plausible, and wrong. Palindromes are not unusual in
  // practice: restriction sites are palindromic by definition.
  const selfComplementary = s.length > 1 && s === reverseComplement(s);
  const dSfinal = selfComplementary ? dSsalt + SYM_DS : dSsalt;
  const ct = selfComplementary ? primerConc * 1e-9 : (primerConc * 1e-9) / 4;
  const tm = (dH * 1000) / (dSfinal + R * Math.log(ct)) - 273.15;
  return { tm, dH, dS: dSfinal, naEff, selfComplementary };
}

/** Wallace rule: 2(A+T) + 4(G+C). Valid only for 14-20 nt primers. */
export function tmWallace(seq) {
  const s = backTranscribe(seq);
  const at = (s.match(/[AT]/g) || []).length;
  const gc = (s.match(/[GC]/g) || []).length;
  return 2 * at + 4 * gc;
}

/** Marmur-Doty / salt-adjusted GC formula for longer duplexes. */
export function tmGcFormula(seq, na = 50) {
  const s = backTranscribe(seq).replace(/[^ACGT]/g, '');
  const n = s.length;
  if (n === 0) return NaN;
  const gc = gcContent(s);
  return 81.5 + 16.6 * Math.log10(Math.max(na, 1e-6) / 1000) + 0.41 * gc - 600 / n;
}

/** All three models at once, for the Tm comparison table. */
export function tmAll(seq, opts = {}) {
  const nn = tmNearestNeighbour(seq, opts);
  return {
    nearestNeighbour: nn.tm,
    wallace: tmWallace(seq),
    gcFormula: tmGcFormula(seq, opts.na ?? 50),
    dH: nn.dH,
    dS: nn.dS,
    naEff: nn.naEff
  };
}
