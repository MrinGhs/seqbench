/**
 * Restriction-enzyme site mapping and virtual digestion.
 *
 * Recognition sequences and cut coordinates follow REBASE
 * (Roberts RJ et al., Nucleic Acids Res 2023, gkac975).
 *
 * Enzyme record:
 *   site  - recognition sequence, IUPAC, 5'->3' on the top strand
 *   cut5  - cut offset on the top strand, counted from the first base of the
 *           recognition site (0 = immediately 5' of the site)
 *   cut3  - cut offset on the bottom strand, same coordinate frame
 *   For type IIS enzymes the offsets lie outside the site and may be negative
 *   or greater than site.length.
 */
import { iupacToRegexSource } from './iupac.js';
import { backTranscribe, clean, reverseComplement } from './sequence.js';

/**
 * The enzyme panel. Recognition sites and cut offsets are taken from REBASE
 * (EMBOSS files version 404, 2024) and are pinned against it, enzyme by enzyme,
 * in test/oracles.test.js.
 *
 * `cut5` and `cut3` are the cut positions on the top and bottom strands, each
 * counted as the number of bases from the first base of the recognition site.
 * For a type IIS enzyme, which cuts outside its site, both exceed the site
 * length.
 *
 * `isoschizomers` share the recognition sequence AND the cut position;
 * `neoschizomers` share the sequence but cut elsewhere, so they leave
 * different ends. The distinction is enforced by test.
 *
 * @type {{name: string, site: string, cut5: number, cut3: number,
 *         isoschizomers?: string[], neoschizomers?: string[]}[]}
 */
export const ENZYMES = Object.freeze([
  { name: 'AatII', site: 'GACGTC', cut5: 5, cut3: 1 },
  { name: 'AccI', site: 'GTMKAC', cut5: 2, cut3: 4 },
  { name: 'AclI', site: 'AACGTT', cut5: 2, cut3: 4 },
  { name: 'AfeI', site: 'AGCGCT', cut5: 3, cut3: 3 },
  { name: 'AflII', site: 'CTTAAG', cut5: 1, cut3: 5 },
  { name: 'AgeI', site: 'ACCGGT', cut5: 1, cut3: 5 },
  { name: 'ApaI', site: 'GGGCCC', cut5: 5, cut3: 1 },
  { name: 'ApaLI', site: 'GTGCAC', cut5: 1, cut3: 5 },
  { name: 'AscI', site: 'GGCGCGCC', cut5: 2, cut3: 6 },
  { name: 'AseI', site: 'ATTAAT', cut5: 2, cut3: 4 },
  { name: 'AvrII', site: 'CCTAGG', cut5: 1, cut3: 5 },
  { name: 'BamHI', site: 'GGATCC', cut5: 1, cut3: 5 },
  { name: 'BbsI', site: 'GAAGAC', cut5: 8, cut3: 12 },
  { name: 'BclI', site: 'TGATCA', cut5: 1, cut3: 5 },
  { name: 'BglI', site: 'GCCNNNNNGGC', cut5: 7, cut3: 4 },
  { name: 'BglII', site: 'AGATCT', cut5: 1, cut3: 5 },
  { name: 'BsaI', site: 'GGTCTC', cut5: 7, cut3: 11 },
  { name: 'BsmBI', site: 'CGTCTC', cut5: 7, cut3: 11 },
  { name: 'BspEI', site: 'TCCGGA', cut5: 1, cut3: 5 },
  { name: 'BsrGI', site: 'TGTACA', cut5: 1, cut3: 5 },
  { name: 'BssHII', site: 'GCGCGC', cut5: 1, cut3: 5 },
  { name: 'BstEII', site: 'GGTNACC', cut5: 1, cut3: 6 },
  { name: 'BstXI', site: 'CCANNNNNNTGG', cut5: 8, cut3: 4 },
  { name: 'ClaI', site: 'ATCGAT', cut5: 2, cut3: 4 },
  { name: 'DpnI', site: 'GATC', cut5: 2, cut3: 2 },
  { name: 'DraI', site: 'TTTAAA', cut5: 3, cut3: 3 },
  { name: 'EagI', site: 'CGGCCG', cut5: 1, cut3: 5 },
  { name: 'EcoRI', site: 'GAATTC', cut5: 1, cut3: 5 },
  { name: 'EcoRV', site: 'GATATC', cut5: 3, cut3: 3 },
  { name: 'FseI', site: 'GGCCGGCC', cut5: 6, cut3: 2 },
  { name: 'FspI', site: 'TGCGCA', cut5: 3, cut3: 3 },
  { name: 'HaeIII', site: 'GGCC', cut5: 2, cut3: 2 },
  { name: 'HhaI', site: 'GCGC', cut5: 3, cut3: 1 },
  { name: 'HincII', site: 'GTYRAC', cut5: 3, cut3: 3 },
  { name: 'HindIII', site: 'AAGCTT', cut5: 1, cut3: 5 },
  { name: 'HinfI', site: 'GANTC', cut5: 1, cut3: 4 },
  { name: 'HpaI', site: 'GTTAAC', cut5: 3, cut3: 3 },
  { name: 'HpaII', site: 'CCGG', cut5: 1, cut3: 3, isoschizomers: ['MspI'] },
  { name: 'KpnI', site: 'GGTACC', cut5: 5, cut3: 1 },
  { name: 'MfeI', site: 'CAATTG', cut5: 1, cut3: 5 },
  { name: 'MluI', site: 'ACGCGT', cut5: 1, cut3: 5 },
  { name: 'MscI', site: 'TGGCCA', cut5: 3, cut3: 3 },
  { name: 'MseI', site: 'TTAA', cut5: 1, cut3: 3 },
  { name: 'NaeI', site: 'GCCGGC', cut5: 3, cut3: 3 },
  { name: 'NarI', site: 'GGCGCC', cut5: 2, cut3: 4 },
  { name: 'NcoI', site: 'CCATGG', cut5: 1, cut3: 5 },
  { name: 'NdeI', site: 'CATATG', cut5: 2, cut3: 4 },
  { name: 'NheI', site: 'GCTAGC', cut5: 1, cut3: 5 },
  { name: 'NotI', site: 'GCGGCCGC', cut5: 2, cut3: 6 },
  { name: 'NruI', site: 'TCGCGA', cut5: 3, cut3: 3 },
  { name: 'NsiI', site: 'ATGCAT', cut5: 5, cut3: 1 },
  { name: 'PacI', site: 'TTAATTAA', cut5: 5, cut3: 3 },
  { name: 'PmeI', site: 'GTTTAAAC', cut5: 4, cut3: 4 },
  { name: 'PmlI', site: 'CACGTG', cut5: 3, cut3: 3 },
  { name: 'PstI', site: 'CTGCAG', cut5: 5, cut3: 1 },
  { name: 'PvuI', site: 'CGATCG', cut5: 4, cut3: 2 },
  { name: 'PvuII', site: 'CAGCTG', cut5: 3, cut3: 3 },
  { name: 'SacI', site: 'GAGCTC', cut5: 5, cut3: 1 },
  { name: 'SacII', site: 'CCGCGG', cut5: 4, cut3: 2 },
  { name: 'SalI', site: 'GTCGAC', cut5: 1, cut3: 5 },
  { name: 'SbfI', site: 'CCTGCAGG', cut5: 6, cut3: 2 },
  { name: 'ScaI', site: 'AGTACT', cut5: 3, cut3: 3 },
  { name: 'SfiI', site: 'GGCCNNNNNGGCC', cut5: 8, cut3: 5 },
  { name: 'SmaI', site: 'CCCGGG', cut5: 3, cut3: 3, neoschizomers: ['XmaI'] },
  { name: 'SnaBI', site: 'TACGTA', cut5: 3, cut3: 3 },
  { name: 'SpeI', site: 'ACTAGT', cut5: 1, cut3: 5 },
  { name: 'SphI', site: 'GCATGC', cut5: 5, cut3: 1 },
  { name: 'SspI', site: 'AATATT', cut5: 3, cut3: 3 },
  { name: 'StuI', site: 'AGGCCT', cut5: 3, cut3: 3 },
  { name: 'StyI', site: 'CCWWGG', cut5: 1, cut3: 5 },
  { name: 'SwaI', site: 'ATTTAAAT', cut5: 4, cut3: 4 },
  { name: 'TaqI', site: 'TCGA', cut5: 1, cut3: 3 },
  { name: 'XbaI', site: 'TCTAGA', cut5: 1, cut3: 5 },
  { name: 'XhoI', site: 'CTCGAG', cut5: 1, cut3: 5 },
  { name: 'XmaI', site: 'CCCGGG', cut5: 1, cut3: 5, neoschizomers: ['SmaI'] }
]);

/** Enzymes that leave blunt ends. */
export function overhangType(enz) {
  if (enz.cut5 === enz.cut3) return 'blunt';
  return enz.cut5 < enz.cut3 ? "5' overhang" : "3' overhang";
}

/** Palindromic recognition sequence? */
export function isPalindromic(site) {
  return site === reverseComplement(site);
}

/**
 * Find all recognition sites for one enzyme.
 * Non-palindromic sites are also searched on the bottom strand.
 * @param {string} seq
 * @param {{name:string, site:string, cut5:number, cut3:number}} enz
 * @param {boolean} [circular=false]
 * @returns {{position: number, strand: "+"|"-", cutTop: number, cutBottom: number}[]}
 */
export function findSites(seq, enz, circular = false) {
  const s = backTranscribe(clean(seq));
  const n = s.length;
  const target = circular && n > enz.site.length ? s + s.slice(0, enz.site.length - 1) : s;
  const hits = [];
  const seen = new Set();

  const scan = (pattern, strand) => {
    const re = new RegExp(`(?=(${iupacToRegexSource(pattern)}))`, 'g');
    let m;
    while ((m = re.exec(target)) !== null) {
      const idx = m.index;
      if (idx >= n) break;
      const pos = idx + 1; // 1-based start of recognition site
      // For a site on the minus strand the enzyme reads its own recognition
      // sequence 5'->3' leftwards in top-strand coordinates, beginning at
      // idx + L, so an enzyme-frame offset p lies at top coordinate
      // idx + L - p. The strands also exchange roles: the enzyme's own
      // top-strand cut (cut5) falls on OUR bottom strand, and its
      // bottom-strand cut (cut3) falls on OUR top strand. Both the mapping
      // and the exchange are needed; applying the mapping alone inverts the
      // overhang polarity.
      const cutTop = strand === '+'
        ? idx + enz.cut5
        : idx + enz.site.length - enz.cut3;
      const cutBottom = strand === '+'
        ? idx + enz.cut3
        : idx + enz.site.length - enz.cut5;
      // A site straddling the origin of a circular molecule is found in the
      // extended target, so its cuts can fall past the end of the sequence.
      // A circle has no such position: bring them back onto it. Cut
      // coordinates count the bases before the cut, so the range is [0, n),
      // 0 being the origin itself - the same normalisation digest() applies.
      const wrap = (c) => (circular ? ((c % n) + n) % n : c);
      const key = `${strand}:${pos}`;
      if (!seen.has(key)) {
        seen.add(key);
        hits.push({ position: pos, strand, cutTop: wrap(cutTop), cutBottom: wrap(cutBottom) });
      }
      re.lastIndex = idx + 1;
    }
  };

  scan(enz.site, '+');
  if (!isPalindromic(enz.site)) scan(reverseComplement(enz.site), '-');

  return hits.sort((a, b) => a.position - b.position);
}

/**
 * Map a panel of enzymes over a sequence.
 * @param {string} seq
 * @param {Object} [opts]
 * @param {string[]} [opts.names]       Restrict to these enzyme names.
 * @param {boolean} [opts.circular=false]
 * @param {number|null} [opts.maxCuts=null]  Only report enzymes cutting <= maxCuts times.
 * @param {boolean} [opts.includeNonCutters=false]
 */
export function mapEnzymes(seq, opts = {}) {
  const { names = null, circular = false, maxCuts = null, includeNonCutters = false } = opts;
  const panel = names ? ENZYMES.filter((e) => names.includes(e.name)) : ENZYMES;
  const results = panel.map((enz) => {
    const sites = findSites(seq, enz, circular);
    return {
      enzyme: enz.name,
      site: enz.site,
      overhang: overhangType(enz),
      palindromic: isPalindromic(enz.site),
      count: sites.length,
      sites
    };
  });
  return results
    .filter((r) => (includeNonCutters || r.count > 0) && (maxCuts === null || r.count <= maxCuts))
    .sort((a, b) => a.count - b.count || a.enzyme.localeCompare(b.enzyme));
}

/**
 * Virtual digest: fragment lengths produced by a set of enzymes.
 * @param {string} seq
 * @param {string[]} enzymeNames
 * @param {boolean} [circular=false]
 * @returns {{fragments: {start: number, end: number, length: number}[], cuts: number[]}}
 */
export function digest(seq, enzymeNames, circular = false) {
  const s = backTranscribe(clean(seq));
  const n = s.length;
  const panel = ENZYMES.filter((e) => enzymeNames.includes(e.name));
  const cuts = new Set();
  for (const enz of panel) {
    for (const hit of findSites(s, enz, circular)) {
      const c = circular ? ((hit.cutTop % n) + n) % n : hit.cutTop;
      if (c > 0 && c < n) cuts.add(c);
      else if (circular) cuts.add(c);
    }
  }
  const sorted = [...cuts].sort((a, b) => a - b);
  const fragments = [];

  if (sorted.length === 0) {
    fragments.push({ start: 1, end: n, length: n });
  } else if (circular) {
    for (let i = 0; i < sorted.length; i++) {
      const start = sorted[i];
      const end = sorted[(i + 1) % sorted.length];
      const length = i === sorted.length - 1 ? n - start + end : end - start;
      fragments.push({ start: start + 1, end: end === 0 ? n : end, length });
    }
  } else {
    let prev = 0;
    for (const c of sorted) {
      fragments.push({ start: prev + 1, end: c, length: c - prev });
      prev = c;
    }
    fragments.push({ start: prev + 1, end: n, length: n - prev });
  }
  return { fragments: fragments.filter((f) => f.length > 0), cuts: sorted };
}
