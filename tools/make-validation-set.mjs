/**
 * Generate the external-validation package.
 *
 *   node tools/make-validation-set.mjs
 *
 * Writes docs/validation/ : input files for established tools, plus SeqEnclave's
 * own values for each, so that comparison is a mechanical diff rather than a
 * re-derivation. Nothing here contacts the network; the external tools are run
 * by hand and their output pasted into the results column.
 */
import { mkdirSync, writeFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';

import { tmAll, tmNearestNeighbour } from '../src/thermo.js';
import { align } from '../src/align.js';
import { mapEnzymes, digest, ENZYMES, isPalindromic, findSites } from '../src/restriction.js';
import { codonUsage, cai, ncDetails, relativeAdaptiveness, ECOLI_HIGH_EXPRESSION } from '../src/codon.js';
import { gcContent, reverseComplement, molecularWeight, extinctionCoefficient } from '../src/sequence.js';
import { translate } from '../src/translate.js';
import { parseFasta, toFasta } from '../src/fasta.js';
import { EXAMPLES } from '../src/examples.js';

const here = dirname(fileURLToPath(import.meta.url));
const outDir = join(here, '..', 'docs', 'validation');
mkdirSync(outDir, { recursive: true });

const write = (name, text) => {
  writeFileSync(join(outDir, name), text);
  console.log(`  wrote docs/validation/${name}`);
};

const seqOf = (id) => parseFasta(EXAMPLES.find((e) => e.id === id).fasta)[0].seq;

/* ------------------------------------------------------------- 1. Tm ---- */
// Conditions are stated explicitly because every tool defaults differently.
const TM_CONDITIONS = { primerConc: 500, na: 50, mg: 0, dntp: 0 };
const TM_OLIGOS = [
  'GTCTCGACTTGCATAGCTAG',
  'ATGGTGCATCTGACTCCTGA',
  'GCGCGCGCGCGCGCGCGCGC',
  'AAAAAAAAAAAAAAAAAAAA',
  'ACGTACGTACGTACGT',
  'CGTTGCAACCTGGAATTCGC',
  'TTGACCTGCAGGCATGCAAG',
  'GGATCCTCTAGAGTCGACCT',
  'CAGTCAGTCAGTCAGTCAGTCAGT',
  'ATCGATCGATCGATCG',
  'TGCATGCATGCATGCATGCA',
  'GACCTGCAGGCATGCAAGCTTGGC'
];

let tm = `# Validation 1 — melting temperature

Compare against IDT OligoAnalyzer, Primer3 (\`oligotm\`), or any tool implementing
SantaLucia (1998) unified nearest-neighbour parameters.

**Conditions must be matched exactly or the comparison is meaningless:**

- Oligo (total strand) concentration: ${TM_CONDITIONS.primerConc} nM
- Na+ : ${TM_CONDITIONS.na} mM
- Mg2+ : ${TM_CONDITIONS.mg} mM
- dNTPs: ${TM_CONDITIONS.dntp} mM
- Nearest-neighbour parameter set: SantaLucia 1998 (unified)
- Salt correction: SantaLucia 1998 entropic

In IDT OligoAnalyzer set Target Type = DNA, Oligo Conc = 0.5 uM, Na+ = 50 mM,
Mg2+ = 0 mM, dNTPs = 0 mM. In Primer3 \`oligotm\` use \`-tp 1 -sc 1 -n 0 -d 0 -mv 50 -dv 0\`.

**Acceptance:** agreement within 1.0 degC. A systematic offset across all oligos
indicates a salt-correction or concentration mismatch, not a parameter error.

| # | Oligo (5'->3') | nt | GC % | SeqEnclave NN Tm (degC) | External Tm | Delta |
|---|---|---|---|---|---|---|
`;
TM_OLIGOS.forEach((o, i) => {
  const t = tmAll(o, TM_CONDITIONS);
  tm += `| ${i + 1} | \`${o}\` | ${o.length} | ${gcContent(o).toFixed(1)} | **${t.nearestNeighbour.toFixed(2)}** | | |\n`;
});
tm += `
### Secondary check: thermodynamic parameters

Published dH / dS can be compared directly where the tool exposes them.

| Oligo | SeqEnclave dH (kcal/mol) | SeqEnclave dS (cal/mol/K, salt-corrected) |
|---|---|---|
`;
for (const o of TM_OLIGOS.slice(0, 4)) {
  const r = tmNearestNeighbour(o, TM_CONDITIONS);
  tm += `| \`${o}\` | ${r.dH.toFixed(1)} | ${r.dS.toFixed(1)} |\n`;
}
tm += `
### Salt and divalent-cation behaviour

These rows test the von Ahsen (2001) conversion, [Na+]eq = [monovalent] + 120 * sqrt([Mg2+] - [dNTP]).

| Na+ (mM) | Mg2+ (mM) | dNTP (mM) | [Na+]eq (mM) | SeqEnclave Tm (degC) | External Tm |
|---|---|---|---|---|---|
`;
for (const c of [
  { na: 50, mg: 0, dntp: 0 }, { na: 50, mg: 1.5, dntp: 0 },
  { na: 50, mg: 1.5, dntp: 0.2 }, { na: 50, mg: 3, dntp: 0.2 }, { na: 200, mg: 0, dntp: 0 }
]) {
  const r = tmNearestNeighbour(TM_OLIGOS[0], { primerConc: 500, ...c });
  tm += `| ${c.na} | ${c.mg} | ${c.dntp} | ${r.naEff.toFixed(0)} | **${r.tm.toFixed(2)}** | |\n`;
}
write('01-melting-temperature.md', tm);

/* ------------------------- 1b. Mass and extinction coefficient ---------- */
//
// Molecular weight is directly comparable against any oligonucleotide
// calculator and is quoted on every supplier's spec sheet, so it is cheap to
// check and easy to get wrong: the end correction distinguishes the 5'-OH form
// that synthesis delivers from the 5'-phosphate form, and the two differ by
// 79.98 g/mol. SeqEnclave reported the wrong form until this was caught.
let mass = `# Validation 1b — molecular weight and extinction coefficient

Compare against IDT OligoAnalyzer (https://www.idtdna.com/calc/analyzer) or OligoCalc
(http://biotools.nubic.northwestern.edu/OligoCalc.html).

**Select the 5\u2032-OH (unmodified, unphosphorylated) form**, which is what standard
phosphoramidite synthesis delivers and what both calculators report by default. A
5\u2032-phosphorylated oligonucleotide is heavier by 79.98 g/mol; if every row is off by
about 79, the wrong form is selected on one side or the other.

**Acceptance:** molecular weight within 1 g/mol, extinction coefficient exact for the
additive model. OligoAnalyzer uses a nearest-neighbour extinction model by default and
will differ by a few per cent; compare against OligoCalc, or against OligoAnalyzer's
additive setting, or record the model used.

| Oligonucleotide | Length | SeqEnclave MW, 5\u2032-OH (g/mol) | SeqEnclave \u03b5\u2082\u2086\u2080 (L\u00b7mol\u207b\u00b9\u00b7cm\u207b\u00b9) | \u00b5g per A\u2082\u2086\u2080 | External MW | External \u03b5\u2082\u2086\u2080 | Match? |
|---|---|---|---|---|---|---|---|
`;
for (const o of TM_OLIGOS) {
  const mw = molecularWeight(o);
  const ext = extinctionCoefficient(o);
  mass += `| \`${o}\` | ${o.length} | ${mw.toFixed(2)} | ${ext} | ${((mw / ext) * 1e3).toFixed(1)} | | | |\n`;
}
mass += `
### Double-stranded mass

| Duplex | bp | SeqEnclave dsDNA MW (g/mol) | g/mol per bp | External | Match? |
|---|---|---|---|---|---|
`;
for (const o of TM_OLIGOS.slice(0, 4)) {
  const ds = molecularWeight(o, { doubleStranded: true });
  mass += `| \`${o}\` | ${o.length} | ${ds.toFixed(2)} | ${(ds / o.length).toFixed(1)} | | |\n`;
}
mass += `
An A:T pair weighs 617.41 and a G:C pair 618.39. The per-base-pair figure above is
slightly lower because each strand carries an end correction of -61.96, so a duplex of
n bp is 123.92 lighter than n times the paired-residue mass: about 6.2 per bp at n = 20,
falling to 1.2 at n = 100. The figure therefore approaches 617-618 from below as the
duplex lengthens, and a short duplex legitimately reads lower. A figure near 650
indicates a calculator reporting the sodium salt rather than the free acid.
`;
write('01b-mass-extinction.md', mass);

/* ------------------------------------------------------ 2. Alignment ---- */
const pair = parseFasta(EXAMPLES.find((e) => e.id === 'pair-demo').fasta);
write('02-alignment-A.fasta', toFasta([pair[0]]));
write('02-alignment-B.fasta', toFasta([pair[1]]));

const prot = [
  { header: 'protein_A', seq: translate(seqOf('orf-demo').slice(10, 460), { toStop: true }) },
  { header: 'protein_B', seq: translate(seqOf('orf-demo').slice(10, 460), { toStop: true }).replace(/A/g, (m, i) => (i % 7 === 0 ? 'S' : m)) }
];
write('02-alignment-protein.fasta', toFasta(prot));

const gGlobal = align(pair[0].seq, pair[1].seq, { mode: 'global', matrix: 'EDNAFULL', gapOpen: 10, gapExtend: 0.5 });
const gLocal = align(pair[0].seq, pair[1].seq, { mode: 'local', matrix: 'EDNAFULL', gapOpen: 10, gapExtend: 0.5 });
const pGlobal = align(prot[0].seq, prot[1].seq, { mode: 'global', matrix: 'BLOSUM62', gapOpen: 11, gapExtend: 1 });

write('02-alignment.md', `# Validation 2 — pairwise alignment

Compare against EMBOSS \`needle\` (global) and \`water\` (local). EMBOSS uses the same
EDNAFULL and BLOSUM62 matrices and the same affine gap model, so scores should match
**exactly**, not approximately.

\`\`\`bash
needle -asequence 02-alignment-A.fasta -bsequence 02-alignment-B.fasta \\
       -gapopen 10.0 -gapextend 0.5 -datafile EDNAFULL -outfile needle.txt

water  -asequence 02-alignment-A.fasta -bsequence 02-alignment-B.fasta \\
       -gapopen 10.0 -gapextend 0.5 -datafile EDNAFULL -outfile water.txt

needle -asequence 02-alignment-protein.fasta:protein_A \\
       -bsequence 02-alignment-protein.fasta:protein_B \\
       -gapopen 11.0 -gapextend 1.0 -datafile EBLOSUM62 -outfile needle_prot.txt
\`\`\`

**Acceptance:** identical score and identical identity/gap counts. A different but
equal-scoring traceback is acceptable where co-optimal alignments exist; a different
*score* is a defect.

| Comparison | Metric | SeqEnclave | EMBOSS | Match? |
|---|---|---|---|---|
| DNA global (needle) | Score | **${gGlobal.score.toFixed(1)}** | | |
| DNA global | Length | ${gGlobal.alignmentLength} | | |
| DNA global | Identity | ${gGlobal.identities}/${gGlobal.alignmentLength} (${gGlobal.identityPercent.toFixed(1)} %) | | |
| DNA global | Gaps | ${gGlobal.gaps} (${gGlobal.gapPercent.toFixed(1)} %) | | |
| DNA local (water) | Score | **${gLocal.score.toFixed(1)}** | | |
| DNA local | Length | ${gLocal.alignmentLength} | | |
| DNA local | Identity | ${gLocal.identities}/${gLocal.alignmentLength} (${gLocal.identityPercent.toFixed(1)} %) | | |
| Protein global | Score | **${pGlobal.score.toFixed(1)}** | | |
| Protein global | Identity | ${pGlobal.identities}/${pGlobal.alignmentLength} (${pGlobal.identityPercent.toFixed(1)} %) | | |

> Note on EMBOSS end-gap handling: \`needle\` penalises terminal gaps by default
> (\`-endweight\` controls this). SeqEnclave's default global mode does the same; its
> "free end gaps" option corresponds to \`needle -endweight N\`. Compare like with like.
`);

/* ----------------------------------------------------- 3. Restriction --- */
const plasmid = seqOf('plasmid-demo');
write('03-restriction.fasta', toFasta([{ header: 'synthetic_plasmid_1p8kb circular', seq: plasmid }]));

const mapped = mapEnzymes(plasmid, { circular: true, maxCuts: 3 });
let re = `# Validation 3 — restriction mapping

Compare against NEBcutter v3 (https://nc3.neb.com/NEBcutter/) or EMBOSS \`restrict\`.

\`\`\`bash
restrict -sequence 03-restriction.fasta -enzymes all -sitelen 4 -outfile restrict.txt
\`\`\`

**Set the molecule to CIRCULAR in NEBcutter.** Positions below are 1-based and refer to
the first base of the recognition sequence. Note that NEBcutter reports the *cut*
position rather than the site start for some displays; compare the column you mean.

**Acceptance:** identical enzyme set and identical positions. A missing enzyme is
expected where it is absent from SeqEnclave's 75-enzyme panel; an enzyme present in both
with a different position is a defect.

| Enzyme | Site | Ends | SeqEnclave sites (n) | SeqEnclave positions | Top-strand cuts | External positions | Match? |
|---|---|---|---|---|---|---|---|
`;
for (const m of mapped) {
  re += `| ${m.enzyme} | \`${m.site}\` | ${m.overhang} | ${m.count} | ${m.sites.map((x) => x.position).join(', ')} | ${m.sites.map((x) => x.cutTop).join(', ')} | | |\n`;
}

const dg = digest(plasmid, ['EcoRI', 'HindIII'], true);
re += `
### Virtual digest, EcoRI + HindIII, circular

Molecule length ${plasmid.length} bp. Fragment lengths must sum to the molecule length.

| Fragment | From | To | Length (bp) |
|---|---|---|---|
`;
dg.fragments.sort((a, b) => b.length - a.length).forEach((f, i) => {
  re += `| ${i + 1} | ${f.start} | ${f.end} | **${f.length}** |\n`;
});
re += `\nSum = ${dg.fragments.reduce((a, f) => a + f.length, 0)} bp (expected ${plasmid.length}).\n`;

// --- Orientation check for non-palindromic enzymes ---------------------------
//
// A non-palindromic site occurs in either orientation, and the minus-strand
// case is handled by a separate code path. A transposition there displaces the
// cut by the overhang length and inverts the overhang polarity; this was a real
// defect, found by an internal oracle. The main plasmid above happens to carry
// these sites on the plus strand only, so it cannot exercise that path. This
// construct places every non-palindromic site in BOTH orientations so that the
// external comparison covers it too.
const nonPalindromic = ENZYMES.filter((e) => !isPalindromic(e.site));
const SPACER = 'TATGCAGTCAATGCAGTTAC'; // 20 nt, carries no panel site
let orient = SPACER;
const expected = [];
for (const enz of nonPalindromic) {
  for (const orientation of ['+', '-']) {
    const site = orientation === '+' ? enz.site : reverseComplement(enz.site);
    expected.push({ enz, orientation, start: orient.length + 1 });
    orient += site + SPACER;
  }
}
write('03b-orientation.fasta', toFasta([{ header: 'synthetic_orientation_check linear', seq: orient }]));

let ori = `# Validation 3b — non-palindromic enzymes in both orientations

Compare against NEBcutter v3 or EMBOSS \`restrict\`.

\`\`\`bash
restrict -sequence 03b-orientation.fasta -enzymes BbsI,BsaI,BsmBI -outfile restrict_orientation.txt
\`\`\`

**Set the molecule to LINEAR.** This construct exists because a non-palindromic
recognition site can occur on either strand, and the two are not equivalent: when the
site is on the minus strand the enzyme reads it leftwards and the strands exchange
roles, so the enzyme's own top-strand cut falls on the molecule's bottom strand. An
implementation that reflects the coordinates without exchanging the strands displaces
the cut by the overhang length and reports a 5' overhang as a 3' overhang. That is a
real defect this project had, and the main plasmid fixture carries these sites on the
plus strand only, so it cannot detect it.

Positions are 1-based. "Site" is the first base of the recognition sequence as it
appears on the given strand; "top cut" and "bottom cut" are the cut positions in
top-strand coordinates.

**Acceptance:** identical cut positions on both strands, and the same overhang
polarity in both orientations — the enzyme makes the same cut whichever strand it
binds.

| Enzyme | Site | Strand | Site position | SeqEnclave top cut | SeqEnclave bottom cut | Overhang | External top cut | External bottom cut | Match? |
|---|---|---|---|---|---|---|---|---|---|
`;
for (const e of expected) {
  const hit = findSites(orient, e.enz).find((h) => h.position === e.start);
  const ov = hit ? hit.cutBottom - hit.cutTop : null;
  const polarity = ov === 0 ? 'blunt' : ov < 0 ? `${-ov} nt 3'` : `${ov} nt 5'`;
  ori += `| ${e.enz.name} | \`${e.enz.site}\` | ${e.orientation} | ${e.start} | ${hit ? hit.cutTop : '—'} | ${hit ? hit.cutBottom : '—'} | ${polarity} | | | |\n`;
}
ori += `
Molecule length ${orient.length} bp.

If an external tool reports only one cut position per site, compare it against the
top-strand column. If the two orientations of the same enzyme disagree in overhang
polarity, that is the defect described above.
`;
write('03b-orientation.md', ori);

write('03-restriction.md', re);

/* ------------------------------------------------------ 4. Codon/CAI --- */
const orfNt = (() => {
  const s = seqOf('orf-demo');
  const i = s.indexOf('ATG');
  return s.slice(i, i + Math.floor((s.length - i) / 3) * 3);
})();
write('04-codon.fasta', toFasta([{ header: 'synthetic_orf_cds', seq: orfNt }]));

const w = relativeAdaptiveness(ECOLI_HIGH_EXPRESSION);
const usage = codonUsage(orfNt);
const nc = ncDetails(orfNt);
const top = usage.rows.filter((r) => r.count > 0).sort((a, b) => b.count - a.count);

write('04-codon-usage.md', `# Validation 4 — codon usage, CAI and Nc

Compare against EMBOSS \`cai\` / \`chips\` or CodonW.

\`\`\`bash
# CAI against a reference codon-usage table (Eco_h.cut ships with EMBOSS)
cai -seqall 04-codon.fasta -cfile Eco_h.cut -outfile cai.txt

# Effective number of codons
chips -seqall 04-codon.fasta -outfile chips.txt

# CodonW equivalent
codonw 04-codon.fasta -nomenu -cai -enc -gc3s
\`\`\`

**Important caveat on CAI:** the value depends entirely on the reference set. SeqEnclave
bundles an abridged highly-expressed *E. coli* table; EMBOSS \`Eco_h.cut\` is a
different tabulation of the same organism. Expect the same *ranking* of sequences and
a similar magnitude, **not** an identical number. To compare exactly, export SeqEnclave's
reference weights and supply the identical table to both tools.

Nc has no such dependency and should agree closely.

| Metric | SeqEnclave | External | Notes |
|---|---|---|---|
| Codons analysed | ${usage.totalCodons} | | excludes ambiguous codons |
| CAI (bundled E. coli ref) | **${cai(orfNt, w).toFixed(4)}** | | reference-set dependent |
| Nc | **${Number.isFinite(nc.nc) ? nc.nc.toFixed(2) : 'undefined'}** | | ${nc.reliable ? 'flagged reliable' : 'flagged UNRELIABLE: ' + (nc.imputed.length ? 'imputed classes ' + nc.imputed.join(', ') : 'fewer than 100 degenerate codons')} |
| GC3s | ${gcContent(orfNt.split('').filter((_, i) => i % 3 === 2).join('')).toFixed(2)} % | | |

### Most-used codons (for spot-checking the count and RSCU columns)

| Codon | AA | Count | Per 1000 | Fraction of AA | RSCU |
|---|---|---|---|---|---|
${top.slice(0, 15).map((r) => `| ${r.codon} | ${r.aa} | ${r.count} | ${r.per1000.toFixed(1)} | ${r.fractionOfAa.toFixed(3)} | ${r.rscu.toFixed(3)} |`).join('\n')}
`);

/* ------------------------------------------------- 5. Translation/ORF --- */
write('05-orf.fasta', toFasta([{ header: 'synthetic_orf_record', seq: seqOf('orf-demo') }]));
write('05-orf.md', `# Validation 5 — ORF detection and translation

Compare against NCBI ORFfinder (https://www.ncbi.nlm.nih.gov/orffinder/) and EMBOSS
\`getorf\` / \`transeq\`.

\`\`\`bash
getorf -sequence 05-orf.fasta -table 0 -minsize 90 -find 1 -outfile getorf.txt
transeq -sequence 05-orf.fasta -frame 6 -table 0 -outfile transeq.txt
\`\`\`

**Match the settings:** ORFfinder "minimal ORF length" in nt (90 nt = 30 aa);
genetic code 1; "ATG only" to match the SeqEnclave default. EMBOSS \`getorf -find 1\`
returns translations between stops, which is **not** the same definition as an
ATG-initiated ORF — use \`-find 3\` for ATG-initiated regions if comparing like with
like.

**Acceptance:** identical coordinates for every ORF above the threshold. A reverse-strand
coordinate discrepancy that equals (sequence length - reported position + 1) indicates a
strand-convention difference rather than a defect.

| Field | SeqEnclave (default: ATG only, >=30 aa, both strands) |
|---|---|
| See \`docs/validation/05-orf-results.csv\`, exported from the ORFs panel | |

Export the ORF table from the application (ORFs tab -> Download CSV) into this
directory before comparing, so the diff is against a file rather than a screenshot.
`);

console.log('\nValidation package written to docs/validation/');
