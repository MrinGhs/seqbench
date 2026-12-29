/**
 * FASTA parsing and sequence-type inference.
 * Tolerates CRLF, blank lines, leading whitespace, ";" comments (original
 * Pearson FASTA), and bare (headerless) sequence input.
 */

const WHITESPACE_RE = /\s+/g;

/**
 * @typedef {Object} FastaRecord
 * @property {string} id      First whitespace-delimited token of the header.
 * @property {string} header  Full header line without ">".
 * @property {string} seq     Concatenated, whitespace-stripped sequence.
 * @property {number} line    1-based line number of the header in the input.
 */

/**
 * Parse FASTA / multi-FASTA text.
 * @param {string} text
 * @returns {FastaRecord[]}
 */
export function parseFasta(text) {
  if (typeof text !== 'string') throw new TypeError('parseFasta expects a string');
  const lines = text.split(/\r\n|\r|\n/);
  /** @type {FastaRecord[]} */
  const records = [];
  let current = null;
  const bare = [];
  let bareLine = 1;

  lines.forEach((raw, i) => {
    const line = raw.trim();
    if (line === '' || line.startsWith(';')) return;
    if (line.startsWith('>')) {
      if (current) records.push(finalise(current));
      const header = line.slice(1).trim();
      current = { id: header.split(WHITESPACE_RE)[0] || `seq${records.length + 1}`, header, chunks: [], line: i + 1 };
    } else if (current) {
      current.chunks.push(line);
    } else {
      if (bare.length === 0) bareLine = i + 1;
      bare.push(line);
    }
  });
  if (current) records.push(finalise(current));

  // Lines that precede any header are kept as an unnamed record rather than
  // discarded. Dropping them loses pasted sequence without telling anyone,
  // which is the one outcome that silently changes what gets analysed; if the
  // text is not sequence, invalidCharacters() reports it. This is the same
  // treatment headerless input already received - it was applied only when the
  // input contained no header at all, so identical lines were kept or dropped
  // depending on whether a header happened to follow them.
  if (bare.length > 0) {
    records.unshift({
      id: 'unnamed',
      header: 'unnamed',
      seq: bare.join('').replace(WHITESPACE_RE, '').toUpperCase(),
      line: bareLine
    });
  }
  return records;
}

function finalise(rec) {
  return {
    id: rec.id,
    header: rec.header,
    seq: rec.chunks.join('').replace(WHITESPACE_RE, '').toUpperCase(),
    line: rec.line
  };
}

/**
 * Serialise records back to FASTA with fixed line width.
 * @param {{header?: string, id?: string, seq: string}[]} records
 * @param {number} width
 * @returns {string}
 */
export function toFasta(records, width = 60) {
  return records
    .map((r) => {
      const head = r.header || r.id || 'sequence';
      const body = (r.seq.match(new RegExp(`.{1,${width}}`, 'g')) || ['']).join('\n');
      return `>${head}\n${body}`;
    })
    .join('\n') + '\n';
}

const PROTEIN_ONLY = /[EFILPQZJX*]/i; // residues with no DNA/RNA meaning

/**
 * Heuristic sequence-type inference.
 * Returns "dna", "rna", "protein", or "unknown".
 * @param {string} seq
 * @returns {"dna"|"rna"|"protein"|"unknown"}
 */
export function guessSequenceType(seq) {
  const s = seq.replace(/[\s\-.*]/g, '').toUpperCase();
  if (s.length === 0) return 'unknown';
  // Counting only ACGTUN as nucleotide made a heavily degenerate but entirely
  // valid DNA record look like protein, because every remaining IUPAC code
  // (R, Y, S, W, K, M, B, D, H, V) is also an amino-acid letter and the
  // nucleotide fraction fell below the threshold. The bundled ambiguity
  // example was itself classified as protein on load. Ambiguity codes are
  // therefore counted as nucleotide, but only as a minority: the unambiguous
  // bases must still carry the sequence, or a protein of A/C/G/T/N/R/S/...
  // residues would be read as DNA.
  const core = (s.match(/[ACGTU]/g) || []).length;
  const ambiguous = (s.match(/[RYSWKMBDHVN]/g) || []).length;
  const ntFraction = (core + ambiguous) / s.length;
  if (ntFraction >= 0.95 && core / s.length >= 0.5 && !PROTEIN_ONLY.test(s)) {
    const u = (s.match(/U/g) || []).length;
    const t = (s.match(/T/g) || []).length;
    return u > t ? 'rna' : 'dna';
  }
  const aa = (s.match(/[ACDEFGHIKLMNPQRSTVWY*X]/g) || []).length;
  if (aa / s.length >= 0.9) return 'protein';
  return 'unknown';
}

/**
 * Report characters that are not valid for the given alphabet.
 * @param {string} seq
 * @param {"dna"|"rna"|"protein"} type
 * @returns {{char: string, count: number, positions: number[]}[]}
 */
export function invalidCharacters(seq, type) {
  const allowed =
    type === 'protein' ? /[ACDEFGHIKLMNPQRSTVWYBZXU*\-.]/i
      : type === 'rna' ? /[ACGURYSWKMBDHVN\-.]/i
        : /[ACGTURYSWKMBDHVN\-.]/i;
  const found = new Map();
  for (let i = 0; i < seq.length; i++) {
    const c = seq[i];
    if (!allowed.test(c)) {
      if (!found.has(c)) found.set(c, { char: c, count: 0, positions: [] });
      const e = found.get(c);
      e.count++;
      if (e.positions.length < 10) e.positions.push(i + 1);
    }
  }
  return [...found.values()];
}
