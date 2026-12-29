/**
 * Open reading frame detection on both strands.
 */
import { backTranscribe, clean, reverseComplement } from './sequence.js';
import { GENETIC_CODES, translate } from './translate.js';

/**
 * @typedef {Object} Orf
 * @property {"+"|"-"} strand
 * @property {number} frame      1..3 relative to its own strand
 * @property {number} start      1-based start on the FORWARD strand (inclusive)
 * @property {number} end        1-based end on the FORWARD strand (inclusive)
 * @property {number} length     nucleotides, stop codon included when present
 * @property {number} aaLength   residues, stop excluded
 * @property {boolean} hasStop   false => ORF runs off the sequence end
 * @property {string} startCodon
 * @property {string} nt
 * @property {string} protein
 */

/**
 * Find ORFs.
 * @param {string} seq
 * @param {Object} [opts]
 * @param {number} [opts.minAa=30]         Minimum protein length in residues.
 * @param {number|string} [opts.code=1]    NCBI genetic code id.
 * @param {boolean} [opts.bothStrands=true]
 * @param {boolean} [opts.requireStart=true] Require a start codon.
 * @param {boolean} [opts.altStarts=false]   Also accept the table's alternative
 *   initiation codons (e.g. TTG/CTG in table 1, GTG in table 11). Off by
 *   default, matching NCBI ORFfinder's "ATG only" default.
 *
 * Within a frame the scan opens at the first initiation codon after each
 * terminator, so each stop is reported once, with its 5'-most start. An
 * unused `longestOnly` option previously documented a choice the code did
 * not offer; it has been removed rather than left to imply one.
 * @returns {Orf[]}
 */
export function findOrfs(seq, opts = {}) {
  const {
    minAa = 30,
    code = 1,
    bothStrands = true,
    requireStart = true,
    altStarts = false
  } = opts;

  const fwd = backTranscribe(clean(seq));
  const table = GENETIC_CODES[String(code)] || GENETIC_CODES['1'];
  const startSet = new Set(altStarts ? table.starts : table.starts.filter((c) => c === 'ATG'));
  if (startSet.size === 0) table.starts.forEach((c) => startSet.add(c));
  const n = fwd.length;
  /** @type {Orf[]} */
  const orfs = [];

  const scan = (strandSeq, strand) => {
    for (let frame = 1; frame <= 3; frame++) {
      const offset = frame - 1;
      let openStart = -1; // index on strandSeq
      for (let i = offset; i + 3 <= strandSeq.length; i += 3) {
        const codon = strandSeq.slice(i, i + 3);
        const aa = table.codons[codon];
        const isStart = requireStart ? startSet.has(codon) : codon === codon; // any codon when not required
        if (openStart === -1 && isStart && aa !== '*') {
          openStart = i;
          continue;
        }
        if (openStart !== -1 && aa === '*') {
          push(strandSeq, strand, frame, openStart, i + 3, true);
          openStart = -1;
          continue;
        }
      }
      if (openStart !== -1) {
        const usable = openStart + Math.floor((strandSeq.length - openStart) / 3) * 3;
        push(strandSeq, strand, frame, openStart, usable, false);
      }
    }
  };

  const push = (strandSeq, strand, frame, from, to, hasStop) => {
    const nt = strandSeq.slice(from, to);
    const protein = translate(nt, { code, toStop: true });
    if (protein.length < minAa) return;
    const start = strand === '+' ? from + 1 : n - to + 1;
    const end = strand === '+' ? to : n - from;
    orfs.push({
      strand,
      frame,
      start,
      end,
      length: nt.length,
      aaLength: protein.length,
      hasStop,
      startCodon: nt.slice(0, 3),
      nt,
      protein
    });
  };

  scan(fwd, '+');
  if (bothStrands) scan(reverseComplement(fwd), '-');

  orfs.sort((a, b) => b.aaLength - a.aaLength || a.start - b.start);
  return orfs;
}

/**
 * Positions of every stop codon per frame — drives the frame-map track.
 * @param {string} seq
 * @param {number|string} [code=1]
 * @returns {{frame: string, stops: number[], starts: number[]}[]}
 */
export function frameMap(seq, code = 1, altStarts = false) {
  const fwd = backTranscribe(clean(seq));
  const rev = reverseComplement(fwd);
  const table = GENETIC_CODES[String(code)] || GENETIC_CODES['1'];
  const startSet = new Set(altStarts ? table.starts : table.starts.filter((c) => c === 'ATG'));
  const n = fwd.length;
  const out = [];

  const collect = (s, strand) => {
    for (let frame = 1; frame <= 3; frame++) {
      const stops = [];
      const starts = [];
      for (let i = frame - 1; i + 3 <= s.length; i += 3) {
        const codon = s.slice(i, i + 3);
        const pos = strand === '+' ? i + 1 : n - (i + 3) + 1;
        if (table.codons[codon] === '*') stops.push(pos);
        else if (startSet.has(codon)) starts.push(pos);
      }
      out.push({ frame: `${strand}${frame}`, stops, starts });
    }
  };
  collect(fwd, '+');
  collect(rev, '-');
  return out;
}
