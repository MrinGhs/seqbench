/**
 * Pairwise sequence alignment with affine gap penalties (Gotoh 1982,
 * J Mol Biol 162:705-708) in both global (Needleman & Wunsch 1970,
 * J Mol Biol 48:443-453) and local (Smith & Waterman 1981,
 * J Mol Biol 147:195-197) modes.
 *
 * Memory is O(m*n) over three byte-level traceback arrays, which keeps
 * ~3 kb x 3 kb alignments comfortably inside a browser tab.
 */
import { MATRICES } from './matrices.js';

const NEG = -1e9;

/**
 * @typedef {Object} AlignmentResult
 * @property {string} alignedA
 * @property {string} alignedB
 * @property {string} midline      "|" identity, ":" positive score, " " otherwise
 * @property {number} score
 * @property {number} identities
 * @property {number} similarities
 * @property {number} gaps
 * @property {number} alignmentLength
 * @property {number} identityPercent
 * @property {number} similarityPercent
 * @property {number} gapPercent
 * @property {{aStart:number,aEnd:number,bStart:number,bEnd:number}} span 1-based
 */

/**
 * @param {string} a
 * @param {string} b
 * @param {Object} [opts]
 * @param {"global"|"local"} [opts.mode="global"]
 * @param {string|Object} [opts.matrix="EDNAFULL"] Key of MATRICES or a matrix object.
 * @param {number} [opts.gapOpen]
 * @param {number} [opts.gapExtend]
 * @param {boolean} [opts.freeEndGaps=false] Semi-global: do not penalise terminal gaps.
 * @returns {AlignmentResult}
 */
export function align(a, b, opts = {}) {
  const mode = opts.mode === 'local' ? 'local' : 'global';
  const preset = typeof opts.matrix === 'string' ? MATRICES[opts.matrix] : null;
  const matrix = preset ? preset.matrix : (opts.matrix || MATRICES.EDNAFULL.matrix);
  const gapOpen = Math.abs(opts.gapOpen ?? preset?.gapOpen ?? 10);
  const gapExtend = Math.abs(opts.gapExtend ?? preset?.gapExtend ?? 0.5);
  const freeEndGaps = !!opts.freeEndGaps && mode === 'global';

  const s1 = String(a).toUpperCase().replace(/[^A-Z*]/g, '');
  const s2 = String(b).toUpperCase().replace(/[^A-Z*]/g, '');
  const m = s1.length;
  const n = s2.length;
  if (m === 0 || n === 0) {
    return emptyResult(s1, s2);
  }

  const sub = (x, y) => {
    const row = matrix[x];
    const v = row ? row[y] : undefined;
    if (v !== undefined) return v;
    const rowN = matrix.N ?? matrix.X;
    return rowN ? (rowN[y] ?? rowN.N ?? rowN.X ?? -1) : (x === y ? 1 : -1);
  };

  const width = n + 1;
  const M = new Float64Array(width * (m + 1));
  const Ix = new Float64Array(width * (m + 1)); // gap in b (vertical)
  const Iy = new Float64Array(width * (m + 1)); // gap in a (horizontal)
  const tbM = new Uint8Array(width * (m + 1));
  const tbIx = new Uint8Array(width * (m + 1));
  const tbIy = new Uint8Array(width * (m + 1));

  const at = (i, j) => i * width + j;

  // Initialisation
  M[0] = 0;
  Ix[0] = NEG;
  Iy[0] = NEG;
  for (let j = 1; j <= n; j++) {
    const k = at(0, j);
    M[k] = NEG;
    Ix[k] = NEG;
    Iy[k] = mode === 'local' || freeEndGaps ? 0 : -gapOpen - (j - 1) * gapExtend;
    tbIy[k] = 2; // extend
  }
  for (let i = 1; i <= m; i++) {
    const k = at(i, 0);
    M[k] = NEG;
    Iy[k] = NEG;
    Ix[k] = mode === 'local' || freeEndGaps ? 0 : -gapOpen - (i - 1) * gapExtend;
    tbIx[k] = 2;
  }

  let best = { score: mode === 'local' ? 0 : NEG, i: 0, j: 0, state: 0 };

  for (let i = 1; i <= m; i++) {
    const ci = s1[i - 1];
    for (let j = 1; j <= n; j++) {
      const k = at(i, j);
      const kd = at(i - 1, j - 1);
      const score = sub(ci, s2[j - 1]);

      // M: diagonal from best of the three states
      let bestPrev = M[kd];
      let st = 0;
      if (Ix[kd] > bestPrev) { bestPrev = Ix[kd]; st = 1; }
      if (Iy[kd] > bestPrev) { bestPrev = Iy[kd]; st = 2; }
      let mv = bestPrev + score;
      if (mode === 'local' && mv < 0) { mv = 0; st = 3; }
      M[k] = mv;
      tbM[k] = st;

      // Ix: gap in b, consume s1[i-1]
      const ku = at(i - 1, j);
      const openX = M[ku] - gapOpen;
      const extX = Ix[ku] - gapExtend;
      if (extX > openX) { Ix[k] = extX; tbIx[k] = 1; } else { Ix[k] = openX; tbIx[k] = 0; }
      // A terminal gap is free in semi-global mode, so the state may also be
      // entered at no cost. The traceback pointer has to record that, or the
      // emitted alignment is not the one the reported score describes: the
      // score took a free entry the traceback then refuses to take.
      if (freeEndGaps && j === n) {
        if (M[ku] > Ix[k]) { Ix[k] = M[ku]; tbIx[k] = 0; }
        if (Ix[ku] > Ix[k]) { Ix[k] = Ix[ku]; tbIx[k] = 1; }
      }

      // Iy: gap in a, consume s2[j-1]
      const kl = at(i, j - 1);
      const openY = M[kl] - gapOpen;
      const extY = Iy[kl] - gapExtend;
      if (extY > openY) { Iy[k] = extY; tbIy[k] = 1; } else { Iy[k] = openY; tbIy[k] = 0; }
      if (freeEndGaps && i === m) {
        if (M[kl] > Iy[k]) { Iy[k] = M[kl]; tbIy[k] = 0; }
        if (Iy[kl] > Iy[k]) { Iy[k] = Iy[kl]; tbIy[k] = 1; }
      }

      if (mode === 'local' && M[k] > best.score) best = { score: M[k], i, j, state: 0 };
    }
  }

  if (mode === 'global') {
    const k = at(m, n);
    best = { score: M[k], i: m, j: n, state: 0 };
    if (Ix[k] > best.score) best = { score: Ix[k], i: m, j: n, state: 1 };
    if (Iy[k] > best.score) best = { score: Iy[k], i: m, j: n, state: 2 };
  }

  // Traceback
  let i = best.i;
  let j = best.j;
  let state = best.state;
  const outA = [];
  const outB = [];
  while (i > 0 || j > 0) {
    const k = at(i, j);
    // A local alignment cannot be extended past the start of either sequence,
    // so the traceback stops there. Without this the loop ran on while one
    // index was still positive and emitted leading gap columns, giving every
    // local alignment a spurious "-" column against the longer sequence.
    if (mode === 'local' && (i === 0 || j === 0)) break;
    if (mode === 'local' && state === 0 && M[k] <= 0) break;
    if (state === 0) {
      if (i === 0) { state = 2; continue; }
      if (j === 0) { state = 1; continue; }
      outA.push(s1[i - 1]);
      outB.push(s2[j - 1]);
      const next = tbM[k];
      i--; j--;
      state = next === 3 ? 0 : next;
      if (next === 3) break;
    } else if (state === 1) {
      outA.push(s1[i - 1]);
      outB.push('-');
      const next = tbIx[k];
      i--;
      state = next === 1 ? 1 : 0;
      if (i === 0 && j > 0) state = 2;
    } else {
      outA.push('-');
      outB.push(s2[j - 1]);
      const next = tbIy[k];
      j--;
      state = next === 1 ? 2 : 0;
      if (j === 0 && i > 0) state = 1;
    }
  }

  const alignedA = outA.reverse().join('');
  const alignedB = outB.reverse().join('');
  const aStart = i + 1;
  const bStart = j + 1;

  let identities = 0;
  let similarities = 0;
  let gaps = 0;
  let midline = '';
  for (let p = 0; p < alignedA.length; p++) {
    const x = alignedA[p];
    const y = alignedB[p];
    if (x === '-' || y === '-') { gaps++; midline += ' '; continue; }
    if (x === y) { identities++; similarities++; midline += '|'; }
    else if (sub(x, y) > 0) { similarities++; midline += ':'; }
    else midline += ' ';
  }
  const L = alignedA.length || 1;

  return {
    alignedA,
    alignedB,
    midline,
    score: best.score,
    identities,
    similarities,
    gaps,
    alignmentLength: alignedA.length,
    identityPercent: (identities / L) * 100,
    similarityPercent: (similarities / L) * 100,
    gapPercent: (gaps / L) * 100,
    span: { aStart, aEnd: best.i, bStart, bEnd: best.j },
    mode
  };
}

function emptyResult(s1, s2) {
  return {
    alignedA: s1, alignedB: s2, midline: '', score: 0, identities: 0, similarities: 0,
    gaps: 0, alignmentLength: 0, identityPercent: NaN, similarityPercent: NaN,
    gapPercent: NaN, span: { aStart: 0, aEnd: 0, bStart: 0, bEnd: 0 }, mode: 'global'
  };
}

/**
 * Format an alignment as a BLAST-style block.
 * @param {AlignmentResult} res
 * @param {Object} [opts]
 */
export function formatAlignment(res, opts = {}) {
  const { width = 60, nameA = 'Query', nameB = 'Sbjct' } = opts;
  const pad = Math.max(nameA.length, nameB.length);
  const lines = [];
  let posA = res.span.aStart;
  let posB = res.span.bStart;
  for (let i = 0; i < res.alignedA.length; i += width) {
    const chunkA = res.alignedA.slice(i, i + width);
    const chunkB = res.alignedB.slice(i, i + width);
    const chunkM = res.midline.slice(i, i + width);
    const usedA = chunkA.replace(/-/g, '').length;
    const usedB = chunkB.replace(/-/g, '').length;
    const startA = posA;
    const startB = posB;
    posA += usedA;
    posB += usedB;
    lines.push(`${nameA.padEnd(pad)} ${String(startA).padStart(6)} ${chunkA} ${posA - 1}`);
    lines.push(`${''.padEnd(pad)} ${''.padStart(6)} ${chunkM}`);
    lines.push(`${nameB.padEnd(pad)} ${String(startB).padStart(6)} ${chunkB} ${posB - 1}`);
    lines.push('');
  }
  return lines.join('\n');
}

/** Pairwise identity matrix for N sequences (global alignment, all pairs). */
export function identityMatrixForSet(records, opts = {}) {
  const n = records.length;
  const mat = Array.from({ length: n }, () => new Array(n).fill(0));
  for (let i = 0; i < n; i++) {
    mat[i][i] = 100;
    for (let j = i + 1; j < n; j++) {
      const r = align(records[i].seq, records[j].seq, opts);
      mat[i][j] = r.identityPercent;
      mat[j][i] = r.identityPercent;
    }
  }
  return { labels: records.map((r) => r.id), matrix: mat };
}
