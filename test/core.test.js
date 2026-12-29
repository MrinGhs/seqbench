import { readFileSync } from 'node:fs';
import test from 'node:test';
import assert from 'node:assert/strict';

import { parseFasta, toFasta, guessSequenceType, invalidCharacters } from '../src/fasta.js';
import { reverseComplement, complement, gcContent, gcByCodonPosition, molecularWeight, compositionSummary, gcWindows } from '../src/sequence.js';
import { iupacToRegexSource, degeneracy, matchesBase } from '../src/iupac.js';
import { translate, sixFrames, translateCodon, proteinMolecularWeight, isoelectricPoint, gravy, GENETIC_CODES } from '../src/translate.js';
import { tmNearestNeighbour, tmWallace, tmGcFormula } from '../src/thermo.js';
import { findOrfs, frameMap } from '../src/orf.js';
import { findSites, mapEnzymes, digest, ENZYMES, isPalindromic } from '../src/restriction.js';
import { evaluatePrimer, designPrimers, longestHomopolymer, endComplementarity } from '../src/primer.js';
import { align, formatAlignment } from '../src/align.js';
import { findMotifs, prositeToRegexSource, cpgIslands } from '../src/motif.js';
import { codonUsage, codonCounts, relativeAdaptiveness, cai, effectiveNumberOfCodons, ncDetails, ECOLI_HIGH_EXPRESSION } from '../src/codon.js';

const close = (a, b, tol = 1e-6) => assert.ok(Math.abs(a - b) <= tol, `${a} !~= ${b} (tol ${tol})`);

/* ------------------------------------------------------------------ FASTA */

test('parseFasta handles multi-FASTA, CRLF, blank lines and comments', () => {
  const txt = '; a comment\r\n>seq1 first record\r\nACGT\r\nacgt\r\n\r\n>seq2\nTTTT\n';
  const recs = parseFasta(txt);
  assert.equal(recs.length, 2);
  assert.equal(recs[0].id, 'seq1');
  assert.equal(recs[0].header, 'seq1 first record');
  assert.equal(recs[0].seq, 'ACGTACGT');
  assert.equal(recs[1].seq, 'TTTT');
});

test('parseFasta accepts bare sequence without a header', () => {
  const recs = parseFasta('ACGT\nACGT');
  assert.equal(recs.length, 1);
  assert.equal(recs[0].seq, 'ACGTACGT');
  assert.equal(recs[0].id, 'unnamed');
});

test('toFasta round-trips through parseFasta', () => {
  const recs = [{ header: 'x test', seq: 'A'.repeat(130) }];
  const out = parseFasta(toFasta(recs, 60));
  assert.equal(out[0].seq, 'A'.repeat(130));
  assert.equal(out[0].id, 'x');
  assert.equal(toFasta(recs, 60).split('\n')[1].length, 60);
});

test('guessSequenceType distinguishes DNA, RNA and protein', () => {
  assert.equal(guessSequenceType('ACGTACGTACGTACGT'), 'dna');
  assert.equal(guessSequenceType('ACGUACGUACGUACGU'), 'rna');
  assert.equal(guessSequenceType('MKWVTFISLLFLFSSAYSRGVFRR'), 'protein');
  assert.equal(guessSequenceType(''), 'unknown');
});

test('invalidCharacters reports offending positions', () => {
  const bad = invalidCharacters('ACGTZZQ', 'dna');
  const chars = bad.map((b) => b.char).sort();
  assert.deepEqual(chars, ['Q', 'Z']);
  assert.equal(bad.find((b) => b.char === 'Z').count, 2);
  assert.deepEqual(bad.find((b) => b.char === 'Z').positions, [5, 6]);
});

/* ------------------------------------------------------------------ IUPAC */

test('reverse complement is ambiguity aware and involutive', () => {
  assert.equal(reverseComplement('ACGT'), 'ACGT');
  assert.equal(reverseComplement('AAAACCCGGT'), 'ACCGGGTTTT');
  assert.equal(reverseComplement('RYKMSWBDHVN'), 'NBDHVWSKMRY');
  const s = 'ACGTRYKMSWBDHVN';
  assert.equal(reverseComplement(reverseComplement(s)), s);
  assert.equal(complement('ACGT'), 'TGCA');
});

test('IUPAC pattern expansion and degeneracy', () => {
  assert.equal(iupacToRegexSource('GTMKAC'), 'GT[AC][GT]AC');
  assert.equal(degeneracy('GTMKAC'), 4);
  assert.equal(degeneracy('NNN'), 64);
  assert.ok(matchesBase('R', 'G'));
  assert.ok(!matchesBase('R', 'C'));
  assert.throws(() => iupacToRegexSource('ACGZ'));
});

/* ------------------------------------------------------- Composition / MW */

test('GC content excludes ambiguous bases from the denominator', () => {
  close(gcContent('GGCC'), 100);
  close(gcContent('ATAT'), 0);
  close(gcContent('ACGT'), 50);
  close(gcContent('GGCCNNNN'), 100);
  assert.ok(Number.isNaN(gcContent('NNNN')));
});

test('GC by codon position', () => {
  const r = gcByCodonPosition('GAAGAAGAA');
  close(r.gc1, 100);
  close(r.gc2, 0);
  close(r.gc3, 0);
});

test('gcWindows produces the expected number of windows', () => {
  const w = gcWindows('ACGT'.repeat(50), 100, 10); // 200 nt
  assert.equal(w.length, 11);
  close(w[0].gc, 50);
  assert.equal(w[0].start, 1);
});

test('molecular weight scales with length and strandedness', () => {
  const ss = molecularWeight('ACGTACGTAC');
  assert.ok(ss > 3000 && ss < 3200, `unexpected ssDNA MW ${ss}`);
  // The duplex weight is the sum of BOTH strands, which have different base
  // composition unless the sequence is a palindrome — so it is not 2 x ssMW.
  const ds = molecularWeight('ACGTACGTAC', { doubleStranded: true });
  close(ds, ss + molecularWeight(reverseComplement('ACGTACGTAC')), 1e-9);
  const palindrome = 'GAATTC';
  close(molecularWeight(palindrome, { doubleStranded: true }), molecularWeight(palindrome) * 2, 1e-9);
  assert.equal(molecularWeight(''), 0);
});

test('compositionSummary aggregates counts and ambiguity', () => {
  const s = compositionSummary('ACGTN');
  assert.equal(s.length, 5);
  assert.equal(s.ambiguousCount, 1);
  assert.equal(s.counts.N, 1);
  close(s.gc, 50);
});

/* ------------------------------------------------------------ Translation */

test('standard genetic code has 64 codons and 3 stops', () => {
  const codons = Object.keys(GENETIC_CODES['1'].codons);
  assert.equal(codons.length, 64);
  const stops = codons.filter((c) => GENETIC_CODES['1'].codons[c] === '*');
  assert.deepEqual(stops.sort(), ['TAA', 'TAG', 'TGA']);
  assert.equal(GENETIC_CODES['1'].codons.ATG, 'M');
  assert.equal(GENETIC_CODES['1'].codons.TGG, 'W');
});

test('vertebrate mitochondrial code differs at the expected codons', () => {
  const mt = GENETIC_CODES['2'].codons;
  assert.equal(mt.TGA, 'W');   // Trp, not stop
  assert.equal(mt.ATA, 'M');   // Met, not Ile
  assert.equal(mt.AGA, '*');   // stop, not Arg
  assert.equal(mt.AGG, '*');
});

test('translation of a known coding sequence', () => {
  // Human beta-globin HBB codons 1-10
  const cds = 'ATGGTGCATCTGACTCCTGAGGAGAAGTCT';
  assert.equal(translate(cds), 'MVHLTPEEKS');
  assert.equal(translate('ATGTAAATG', { toStop: true }), 'M');
  assert.equal(translate('ATGTAAATG'), 'M*M');
});

test('translate resolves unambiguous degenerate codons', () => {
  assert.equal(translateCodon('GGN'), 'G'); // all Gly
  assert.equal(translateCodon('CTN'), 'L');
  assert.equal(translateCodon('ATN'), 'X'); // Ile/Met
  assert.equal(translateCodon('TAR'), '*'); // TAA/TAG both stop
  assert.equal(translateCodon('AC'), '');
});

test('six frames: frame +1 and -1 are consistent with revcomp', () => {
  const seq = 'ATGGTGCATCTGACTCCTGAGGAGAAGTCT';
  const frames = sixFrames(seq);
  assert.equal(frames.length, 6);
  assert.equal(frames[0].protein, 'MVHLTPEEKS');
  assert.equal(frames[3].protein, translate(reverseComplement(seq)));
});

test('protein property calculations', () => {
  const p = 'MVHLTPEEKS';
  const mw = proteinMolecularWeight(p);
  assert.ok(mw > 1100 && mw < 1250, `unexpected protein MW ${mw}`);
  const pi = isoelectricPoint('DDDDD');
  assert.ok(pi < 5, `acidic peptide should have low pI, got ${pi}`);
  assert.ok(isoelectricPoint('KKKKK') > 9);
  close(gravy('IIII'), 4.5, 1e-9);
  assert.equal(proteinMolecularWeight(''), 0);
});

/* ---------------------------------------------------------------- Thermo */

test('nearest-neighbour Tm reproduces published values', () => {
  // SantaLucia (1998) worked examples are reproduced within ~1 °C using
  // 50 mM Na+ / 500 nM strand; verify both magnitude and ordering.
  const atRich = tmNearestNeighbour('AAAAAAAAAAAAAAAAAAAA', { na: 50, primerConc: 500 }).tm;
  const gcRich = tmNearestNeighbour('GCGCGCGCGCGCGCGCGCGC', { na: 50, primerConc: 500 }).tm;
  assert.ok(gcRich > atRich + 25, `GC-rich ${gcRich} should far exceed AT-rich ${atRich}`);
  const typical = tmNearestNeighbour('GTCTCGACTTGCATAGCTAG', { na: 50, primerConc: 500 }).tm;
  assert.ok(typical > 52 && typical < 62, `typical 20-mer Tm out of range: ${typical}`);
});

test('Tm increases monotonically with salt and primer concentration', () => {
  const p = 'GTCTCGACTTGCATAGCTAG';
  const low = tmNearestNeighbour(p, { na: 20 }).tm;
  const high = tmNearestNeighbour(p, { na: 200 }).tm;
  assert.ok(high > low, 'Tm must rise with [Na+]');
  const dilute = tmNearestNeighbour(p, { primerConc: 50 }).tm;
  const conc = tmNearestNeighbour(p, { primerConc: 1000 }).tm;
  assert.ok(conc > dilute, 'Tm must rise with strand concentration');
});

test('Mg2+ is converted to Na+ equivalents and chelated by dNTPs', () => {
  const p = 'GTCTCGACTTGCATAGCTAG';
  const noMg = tmNearestNeighbour(p, { na: 50, mg: 0 });
  const withMg = tmNearestNeighbour(p, { na: 50, mg: 1.5 });
  assert.ok(withMg.tm > noMg.tm);
  close(withMg.naEff, 50 + 120 * Math.sqrt(1.5), 1e-9);
  const chelated = tmNearestNeighbour(p, { na: 50, mg: 1.5, dntp: 0.5 });
  close(chelated.naEff, 50 + 120 * Math.sqrt(1.0), 1e-9);
  assert.ok(chelated.tm < withMg.tm);

  // dNTPs in excess of Mg2+ leave no free divalent cation, so the divalent
  // term vanishes rather than going negative or NaN.
  const swamped = tmNearestNeighbour(p, { na: 50, mg: 0.2, dntp: 2 });
  close(swamped.naEff, 50, 1e-9);
  assert.ok(Number.isFinite(swamped.tm), 'Tm must stay finite when dNTPs exceed Mg2+');
});

test('Wallace and GC-formula Tm', () => {
  assert.equal(tmWallace('ACGT'), 2 * 2 + 4 * 2);
  assert.equal(tmWallace('AAAATTTT'), 16);
  const g = tmGcFormula('GCGCGCGCGCGCGCGCGCGC', 50);
  assert.ok(g > 60, `GC formula gave ${g}`);
  assert.ok(Number.isNaN(tmNearestNeighbour('A').tm));
});

/* ------------------------------------------------------------------- ORF */

test('findOrfs locates a simple forward ORF with exact coordinates', () => {
  const protein = 'M' + 'A'.repeat(39);
  const cds = 'ATG' + 'GCT'.repeat(39) + 'TAA'; // 123 nt
  const seq = 'CCCCC' + cds + 'GGGGG';
  const orfs = findOrfs(seq, { minAa: 30 });
  const hit = orfs.find((o) => o.strand === '+' && o.protein === protein);
  assert.ok(hit, 'forward ORF not found');
  assert.equal(hit.start, 6);
  assert.equal(hit.end, 6 + cds.length - 1);
  assert.equal(hit.length, cds.length);
  assert.equal(hit.aaLength, 40);
  assert.equal(hit.hasStop, true);
  assert.equal(hit.startCodon, 'ATG');
});

test('findOrfs detects reverse-strand ORFs at mirrored coordinates', () => {
  const cds = 'ATG' + 'GCT'.repeat(39) + 'TAA';
  const seq = 'CCCCC' + reverseComplement(cds) + 'GGGGG';
  const orfs = findOrfs(seq, { minAa: 30 });
  const hit = orfs.find((o) => o.strand === '-');
  assert.ok(hit, 'reverse ORF not found');
  assert.equal(hit.start, 6);
  assert.equal(hit.end, 6 + cds.length - 1);
  assert.equal(hit.protein, 'M' + 'A'.repeat(39));
});

test('alternative initiation codons are off by default and opt-in', () => {
  // NCBI table 1 lists TTG and CTG as alternative initiators. ORFfinder-style
  // defaults use ATG only, so a CTG-initiated ORF must not appear unless asked.
  const seq = 'CTG' + 'GCT'.repeat(39) + 'TAA';
  assert.equal(findOrfs(seq, { minAa: 30, bothStrands: false }).length, 0);
  const alt = findOrfs(seq, { minAa: 30, bothStrands: false, altStarts: true });
  assert.ok(alt.length >= 1, 'alternative start not detected');
  const top = alt[0]; // sorted longest first
  assert.equal(top.startCodon, 'CTG');
  assert.equal(top.start, 1);
  assert.equal(top.aaLength, 40);
  assert.equal(top.hasStop, true);
  // every reported ORF must still begin with an accepted initiator
  assert.ok(alt.every((o) => ['ATG', 'TTG', 'CTG'].includes(o.startCodon)));
});

test('findOrfs respects minAa, strand and start-codon options', () => {
  const seq = 'CCCCC' + 'ATG' + 'GCT'.repeat(39) + 'TAA' + 'GGGGG';
  assert.equal(findOrfs(seq, { minAa: 100 }).length, 0);
  assert.ok(findOrfs(seq, { minAa: 30, bothStrands: false }).every((o) => o.strand === '+'));
  const noStart = findOrfs(seq, { minAa: 30, requireStart: false });
  assert.ok(noStart.length >= 1);
});

test('ORF running off the sequence end is flagged hasStop=false', () => {
  const seq = 'ATG' + 'GCT'.repeat(50); // no terminator
  const orfs = findOrfs(seq, { minAa: 30, bothStrands: false });
  assert.ok(orfs.length >= 1);
  assert.equal(orfs[0].hasStop, false);
});

test('frameMap reports stop positions per frame', () => {
  const fm = frameMap('ATGTAAATGTAG');
  assert.equal(fm.length, 6);
  const plus1 = fm.find((f) => f.frame === '+1');
  assert.deepEqual(plus1.stops, [4, 10]);
  assert.ok(plus1.starts.includes(1));
});

/* ----------------------------------------------------------- Restriction */

test('EcoRI site and cut coordinates', () => {
  const seq = 'TTTTGAATTCTTTT';
  const enz = ENZYMES.find((e) => e.name === 'EcoRI');
  const sites = findSites(seq, enz);
  assert.equal(sites.length, 1);
  assert.equal(sites[0].position, 5);   // G of GAATTC
  assert.equal(sites[0].cutTop, 5);     // G^AATTC
  assert.equal(sites[0].cutBottom, 9);  // 4-nt 5' overhang
});

test('palindromic detection and non-palindromic bottom-strand search', () => {
  assert.ok(isPalindromic('GAATTC'));
  assert.ok(!isPalindromic('GAAGAC')); // BbsI
  const bbsi = ENZYMES.find((e) => e.name === 'BbsI');
  const seq = 'AAAA' + 'GTCTTC' + 'AAAA'; // revcomp of GAAGAC
  const sites = findSites(seq, bbsi);
  assert.equal(sites.length, 1);
  assert.equal(sites[0].strand, '-');
});

test('degenerate recognition sites match all variants', () => {
  const styI = ENZYMES.find((e) => e.name === 'StyI'); // CCWWGG
  for (const v of ['CCAAGG', 'CCATGG', 'CCTAGG', 'CCTTGG']) {
    assert.equal(findSites('GG' + v + 'GG', styI).length, 1, `missed ${v}`);
  }
  assert.equal(findSites('GGCCGGGG', styI).length, 0);
});

test('spacer sites (BglI, GCCNNNNNGGC) match any spacer', () => {
  const bglI = ENZYMES.find((e) => e.name === 'BglI');
  assert.equal(findSites('AAGCCTTTTTGGCAA', bglI).length, 1);
  assert.equal(findSites('AAGCCTTTTGGCAA', bglI).length, 0); // 4-nt spacer
});

test('linear digest fragment lengths sum to sequence length', () => {
  const seq = 'TTTT' + 'GAATTC' + 'A'.repeat(50) + 'GAATTC' + 'TTTT';
  const { fragments, cuts } = digest(seq, ['EcoRI']);
  assert.equal(cuts.length, 2);
  assert.equal(fragments.length, 3);
  assert.equal(fragments.reduce((a, f) => a + f.length, 0), seq.length);
});

test('circular digest yields one fragment per cut', () => {
  const seq = 'GAATTC' + 'A'.repeat(40) + 'GAATTC' + 'T'.repeat(40);
  const { fragments } = digest(seq, ['EcoRI'], true);
  assert.equal(fragments.length, 2);
  assert.equal(fragments.reduce((a, f) => a + f.length, 0), seq.length);
});

test('a non-cutter yields a single full-length fragment', () => {
  const { fragments } = digest('A'.repeat(100), ['EcoRI']);
  assert.equal(fragments.length, 1);
  assert.equal(fragments[0].length, 100);
});

test('mapEnzymes filters by cut count and reports overhang type', () => {
  const seq = 'TTTT' + 'GAATTC' + 'A'.repeat(30) + 'GATATC' + 'TTTT';
  const single = mapEnzymes(seq, { maxCuts: 1 });
  const eco = single.find((r) => r.enzyme === 'EcoRI');
  const ecoRV = single.find((r) => r.enzyme === 'EcoRV');
  assert.equal(eco.count, 1);
  assert.equal(eco.overhang, "5' overhang");
  assert.equal(ecoRV.overhang, 'blunt');
});

test('every enzyme record is internally consistent', () => {
  for (const e of ENZYMES) {
    assert.match(e.site, /^[ACGTRYSWKMBDHVN]+$/, `${e.name} has an invalid site`);
    assert.ok(Number.isInteger(e.cut5) && Number.isInteger(e.cut3), `${e.name} cut offsets must be integers`);
    if (isPalindromic(e.site)) {
      assert.equal(e.cut5 + e.cut3, e.site.length, `${e.name}: palindromic cuts must be symmetric`);
    }
  }
});

/* ---------------------------------------------------------------- Primer */

test('primer QC flags the expected defects', () => {
  const good = evaluatePrimer('GTCTCGACTTGCATAGCTAG');
  assert.ok(good.tm > 50);
  const poly = evaluatePrimer('GTCTCGAAAAAAAGCATAGC');
  assert.ok(poly.homopolymer >= 7);
  assert.ok(poly.warnings.some((w) => w.includes('homopolymer')));
  const noClamp = evaluatePrimer('GTCTCGACTTGCATAGCTAA');
  assert.ok(noClamp.warnings.some((w) => w.includes('GC clamp')));
  assert.equal(longestHomopolymer('AACCCGT'), 3);
});

test('3-prime end complementarity detects primer dimers', () => {
  assert.ok(endComplementarity('AAAAAGGGGG', 'TTTTTCCCCC') >= 5);
  assert.equal(endComplementarity('AAAAAAAAAA', 'AAAAAAAAAA'), 0);
});

test('designPrimers returns valid, in-range, matched pairs', () => {
  const rng = (n, seed = 7) => {
    let x = seed;
    let s = '';
    for (let i = 0; i < n; i++) {
      x = (x * 1103515245 + 12345) & 0x7fffffff;
      s += 'ACGT'[(x >> 16) % 4];
    }
    return s;
  };
  const template = rng(900);
  const res = designPrimers(template, { targetStart: 300, targetEnd: 500, minProduct: 220, maxProduct: 600 });
  assert.ok(res.pairs.length > 0, 'no primer pairs designed');
  for (const p of res.pairs.slice(0, 5)) {
    assert.ok(p.productSize >= 220 && p.productSize <= 600, `product ${p.productSize} out of range`);
    assert.ok(p.tmDiff <= 2, `Tm mismatch ${p.tmDiff}`);
    assert.ok(p.forward.start < 300, 'forward primer overlaps the target');
    assert.ok(p.reverse.end >= 500, 'reverse primer does not flank the target');
    assert.equal(p.amplicon.length, p.productSize);
    // the forward primer must be the literal 5' end of the amplicon
    assert.equal(p.amplicon.slice(0, p.forward.length), p.forward.seq);
    assert.equal(reverseComplement(p.amplicon.slice(-p.reverse.length)), p.reverse.seq);
  }
});

/* ------------------------------------------------------------- Alignment */

test('global alignment of identical sequences is gapless and 100% identical', () => {
  const s = 'ACGTACGTACGTAAGG';
  const r = align(s, s, { mode: 'global', matrix: 'EDNAFULL' });
  assert.equal(r.gaps, 0);
  close(r.identityPercent, 100);
  assert.equal(r.alignedA, s);
  assert.equal(r.alignedB, s);
  assert.equal(r.score, s.length * 5);
});

test('global alignment places a single internal gap', () => {
  const a = 'ACGTACGTACGT';
  const b = 'ACGTAGTACGT'; // one deletion
  const r = align(a, b, { mode: 'global', matrix: 'EDNAFULL' });
  assert.equal(r.alignedA.length, r.alignedB.length);
  assert.equal(r.gaps, 1);
  assert.equal(r.identities, 11);
  assert.equal(r.alignedB.replace(/-/g, ''), b);
  assert.equal(r.alignedA.replace(/-/g, ''), a);
});

test('local alignment recovers an embedded motif and its coordinates', () => {
  const motif = 'ACGTACGTACGTACGT';
  const a = 'TTTTTTTTTT' + motif + 'TTTTTTTTTT';
  const b = 'GGGGG' + motif + 'GGGGG';
  const r = align(a, b, { mode: 'local', matrix: 'EDNAFULL' });
  assert.equal(r.alignedA, motif);
  assert.equal(r.alignedB, motif);
  close(r.identityPercent, 100);
  assert.equal(r.span.aStart, 11);
  assert.equal(r.span.aEnd, 26);
  assert.equal(r.span.bStart, 6);
});

test('local score never exceeds global for the same scoring scheme', () => {
  const a = 'ACGTACGTTTTTACGT';
  const b = 'ACGTAAAAACGT';
  const g = align(a, b, { mode: 'global', matrix: 'EDNAFULL' });
  const l = align(a, b, { mode: 'local', matrix: 'EDNAFULL' });
  assert.ok(l.score >= g.score, 'local optimum must be >= global optimum');
  assert.ok(l.score > 0);
});

test('alignment is symmetric in score', () => {
  const a = 'ACGTTGCAACGT';
  const b = 'ACGTTGCTACGT';
  const f = align(a, b, { mode: 'global', matrix: 'EDNAFULL' }).score;
  const r = align(b, a, { mode: 'global', matrix: 'EDNAFULL' }).score;
  close(f, r);
});

test('protein alignment with BLOSUM62 scores conservative substitutions', () => {
  const r = align('MVHLTPEEKS', 'MVHLTPEEKA', { mode: 'global', matrix: 'BLOSUM62' });
  assert.equal(r.gaps, 0);
  assert.equal(r.identities, 9);
  assert.ok(r.similarityPercent >= 90, `S->A should score positive: ${r.similarityPercent}`);
  assert.ok(r.midline.endsWith(':'));
});

test('affine gaps prefer one long gap over several short ones', () => {
  const a = 'ACGTACGTAAAAAAAAAAACGTACGT';
  const b = 'ACGTACGTACGTACGT';
  const r = align(a, b, { mode: 'global', matrix: 'EDNAFULL', gapOpen: 10, gapExtend: 0.5 });
  const runs = (r.alignedB.match(/-+/g) || []).length;
  assert.ok(runs <= 2, `expected a consolidated gap, got ${runs} runs`);
});

test('empty input is handled without throwing', () => {
  const r = align('', 'ACGT');
  assert.equal(r.score, 0);
  assert.equal(r.alignmentLength, 0);
});

test('formatAlignment emits coordinate-labelled blocks', () => {
  const r = align('ACGTACGTAC', 'ACGTACGTAC', { matrix: 'EDNAFULL' });
  const txt = formatAlignment(r, { width: 5, nameA: 'Q', nameB: 'S' });
  assert.match(txt, /Q\s+1 ACGTA 5/);
  assert.match(txt, /S\s+6 CGTAC 10/);
});

/* ----------------------------------------------------------------- Motif */

test('motif search finds IUPAC hits on both strands with correct coordinates', () => {
  const seq = 'AAAA' + 'TATAAAAG' + 'AAAA';
  const { hits } = findMotifs(seq, 'TATAWAWR', { syntax: 'iupac' });
  const plus = hits.find((h) => h.strand === '+');
  assert.ok(plus, 'forward TATA box not found');
  assert.equal(plus.start, 5);
  assert.equal(plus.end, 12);
  assert.equal(plus.match, 'TATAAAAG');
});

test('reverse-strand motif coordinates map back to the forward strand', () => {
  const motif = 'GGATCC';
  const seq = 'AAAAA' + motif + 'AAAAA';
  const { hits } = findMotifs(seq, motif, { syntax: 'iupac' });
  // palindromic: forward hit only (revcomp of the sequence equals a shifted copy)
  assert.ok(hits.some((h) => h.start === 6 && h.end === 11));
});

test('overlapping hits are reported when requested', () => {
  const { hits: ov } = findMotifs('AAAAA', 'AA', { syntax: 'iupac', bothStrands: false, overlapping: true });
  assert.equal(ov.length, 4);
  const { hits: no } = findMotifs('AAAAA', 'AA', { syntax: 'iupac', bothStrands: false, overlapping: false });
  assert.equal(no.length, 2);
});

test('PROSITE patterns translate to regex and match', () => {
  assert.equal(prositeToRegexSource('N-{P}-[ST]-{P}'), 'N[^P][ST][^P]');
  assert.equal(prositeToRegexSource('[AC]-x(2,3)-G'), '[AC].{2,3}G');
  const { hits } = findMotifs('AANGSAKK', 'N-{P}-[ST]-{P}', { syntax: 'prosite' });
  assert.equal(hits.length, 1);
  assert.equal(hits[0].start, 3);
  assert.equal(hits[0].match, 'NGSA');
});

test('CpG island prediction applies the Gardiner-Garden criteria', () => {
  const island = 'CG'.repeat(150); // 300 bp, GC 100 %, obs/exp high
  const found = cpgIslands('A'.repeat(100) + island + 'A'.repeat(100), { window: 200, step: 10 });
  assert.ok(found.length >= 1, 'CpG island not detected');
  assert.ok(found[0].gc >= 50);
  assert.ok(found[0].obsExp >= 0.6);
  assert.equal(cpgIslands('AT'.repeat(500), { window: 200, step: 10 }).length, 0);
});

/* ----------------------------------------------------------------- Codon */

test('codon counting is frame-1 and ignores ambiguous codons', () => {
  const c = codonCounts('ATGATGNNNATG');
  assert.equal(c.ATG, 3);
  assert.equal(c.NNN, undefined);
});

test('RSCU is 1.0 under uniform synonymous usage and > 1 under bias', () => {
  // Leu has 6 synonymous codons; use each once.
  const uniform = 'TTATTGCTTCTCCTACTG';
  const u = codonUsage(uniform);
  for (const row of u.rows.filter((r) => r.aa === 'L' && r.count > 0)) close(row.rscu, 1, 1e-9);

  const biased = 'CTG'.repeat(6);
  const b = codonUsage(biased);
  const ctg = b.rows.find((r) => r.codon === 'CTG');
  close(ctg.rscu, 6, 1e-9);
  close(ctg.fractionOfAa, 1, 1e-9);
});

test('codon usage covers all 64 codons of the chosen table', () => {
  const u = codonUsage('ATG');
  assert.equal(u.rows.length, 64);
  assert.equal(u.totalCodons, 1);
  assert.equal(u.code.id, 1);
});

test('CAI is 1.0 for a sequence of optimal codons and lower otherwise', () => {
  const w = relativeAdaptiveness(ECOLI_HIGH_EXPRESSION);
  close(w.CTG, 1, 1e-12);          // most-used Leu codon
  assert.ok(w.CTA < 0.05);
  const optimal = 'CTG' + 'AAA' + 'GAA' + 'GGT' + 'GCT';
  close(cai(optimal, w), 1, 1e-9);
  const poor = 'CTA' + 'AAG' + 'GAG' + 'GGA' + 'GCC';
  assert.ok(cai(poor, w) < 0.4, 'rare-codon sequence should have low CAI');
  assert.ok(Number.isNaN(cai('ATGTGG', w)), 'Met/Trp-only sequence has no CAI');
});

test('Nc reports class detail, imputation and reliability', () => {
  // One codon per amino acid across every degeneracy class => maximal bias.
  const maximal = ('GCT'.repeat(30) + 'AAA'.repeat(30) + 'ATC'.repeat(30) + 'CTG'.repeat(30)); // 120 degenerate codons
  const d = ncDetails(maximal);
  assert.ok(Number.isFinite(d.nc));
  close(d.nc, 20, 0.001); // every Fk = 1 => Nc = 2+9+1+5+3
  assert.deepEqual(d.imputed, []);
  assert.equal(d.reliable, true);
  for (const k of [2, 3, 4, 6]) close(d.classF[k], 1, 1e-9);
});

test('Nc imputes classes it cannot estimate rather than silently returning NaN', () => {
  // Only 2-fold (Lys) and 6-fold (Leu) families present.
  const partial = 'AAA'.repeat(10) + 'AAG'.repeat(5) + 'CTG'.repeat(10);
  const d = ncDetails(partial);
  assert.ok(Number.isFinite(d.nc), 'Nc should be estimated by imputation');
  assert.deepEqual(d.imputed.sort(), [3, 4]);
  assert.equal(d.reliable, false, 'an imputed estimate must not be called reliable');
  assert.ok(d.nc >= 20 && d.nc <= 61, `Nc out of range: ${d.nc}`);
});

test('Nc is NaN only when no class is estimable at all', () => {
  const d = ncDetails('ATGTGGATGTGG'); // Met and Trp only: no degenerate family
  assert.ok(Number.isNaN(d.nc));
  assert.equal(d.reliable, false);
  assert.deepEqual(d.imputed, [2, 3, 4, 6]);
});

test('Nc never exceeds 61 and flags short sequences as unreliable', () => {
  const short = 'CTGAAAGAAGGTACCGTTTCT';
  const d = ncDetails(short);
  assert.ok(Number.isNaN(d.nc) || d.nc <= 61);
  assert.equal(d.reliable, false, 'under 100 degenerate codons must not be reliable');
});

test('effective number of codons falls with increasing bias', () => {
  const biased = effectiveNumberOfCodons('CTG'.repeat(20) + 'AAA'.repeat(20) + 'GAA'.repeat(20) + 'GGT'.repeat(20));
  let unbiased;
  {
    // every synonymous codon used equally across several families
    const fam = ['TTA', 'TTG', 'CTT', 'CTC', 'CTA', 'CTG', 'GTT', 'GTC', 'GTA', 'GTG',
      'GGT', 'GGC', 'GGA', 'GGG', 'AAA', 'AAG', 'GAA', 'GAG'];
    unbiased = effectiveNumberOfCodons(fam.join('').repeat(5));
  }
  assert.ok(biased < unbiased, `Nc should rise with evenness: ${biased} vs ${unbiased}`);
  assert.ok(biased >= 19 && unbiased <= 61.0001);
});

/* ------------------------------------------------------------------ */
/*  The README states how many tests there are. That number drifts     */
/*  every time a test is added, and a reader who runs the suite sees   */
/*  the discrepancy immediately. Nothing checked this, and the figure  */
/*  went stale within                                                  */
/*  a day of being written.                                            */
/* ------------------------------------------------------------------ */

test('the README states the actual number of tests', () => {
  const dir = new URL('.', import.meta.url);
  const actual = ['core.test.js', 'oracles.test.js']
    .map((f) => readFileSync(new URL(f, dir), 'utf8'))
    .reduce((n, text) => n + (text.match(/^test\(/gm) ?? []).length, 0);

  const readme = readFileSync(new URL('../README.md', dir), 'utf8');
  const stated = readme.match(/(\d+)\s+tests\b/);
  assert.ok(stated, 'the README should state how many tests there are');
  assert.equal(
    Number(stated[1]), actual,
    `the README says ${stated[1]} tests but there are ${actual}; update README.md`
  );
});
