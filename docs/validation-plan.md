# Validation plan

> **Tier 2 status (2026-12-28).** Checks 1, 2, 3, 3b, 4 (N_c) and 5 have been RUN
> against EMBOSS 6.6.0.0 and primer3 2.6.1, both installable from the Ubuntu archive
> (`apt-get install emboss`, which also provides primer3). Alignment, restriction
> mapping and N_c agree exactly; melting temperature agrees exactly after a defect this
> comparison found; ORF coordinates differ only by the stop-codon convention. Per-check
> results are recorded in each file under `docs/validation/`. Still open: NEBcutter and
> NCBI ORFfinder (web tools, needing a browser) as a second opinion, and CAI against a
> tool supplied with SeqBench's own reference table.


Validation is organised in two tiers.

**Tier 1 — oracle and differential tests (automated, no network required).**
`test/oracles.test.js` checks the production code against *independent* sources of
truth that are not themselves derived from the implementation: a separately
published quantity, or a naive reference implementation written from the textbook
recurrence with no shared code. These run in CI on every push. They are described
in "Tier 1" below and are already complete.

**Tier 2 — agreement with established tools (manual).**
Tier 1 cannot establish *agreement with the tools a reviewer already trusts*, which
is the first thing a reviewer of a software paper will ask about. That requires
EMBOSS, NEBcutter, ORFfinder, IDT OligoAnalyzer and CodonW, and must be run by hand
on a machine with network access and those tools installed.

This directory holds everything needed to answer the Tier 2 question. Each check ships with
the input file, the exact command line or tool settings, SeqBench's own values
pre-filled, and an explicit acceptance criterion. Running them is a mechanical diff,
not a re-derivation.

Regenerate the package after any change to the analytical modules:

```bash
node tools/make-validation-set.mjs
```

## Tier 1 — oracle and differential tests (complete)

Run with `npm test`. No network or external tool is required.

| Oracle | What it checks against | Why it is independent |
|---|---|---|
| NN thermodynamics | the published dG37 column of SantaLucia (1998) Table 1 | dG37 = dH - T*dS is an identity, and dG37 is published *separately* from the dH and dS values the code stores, so any transcription slip in either breaks it |
| NN table symmetry | the reverse complement of each stack | a stack and its reverse complement are the same physical base-pair stack; a transposed digit breaks the identity |
| EDNAFULL | the canonical NUC.4.4 matrix, all 225 cells | a second, independent transcription of the published matrix |
| Global alignment | a naive Gotoh implementation, 200 random pairs | written from the textbook recurrence, sharing no code with `src/align.js` |
| Local alignment | a naive Smith-Waterman, 200 random pairs | as above |
| Protein alignment | the naive implementation under BLOSUM62, 120 random pairs | as above |
| Traceback consistency | the emitted alignment columns, rescored directly | a correct score with an inconsistent traceback is a real and easily missed defect |
| Affine gap machinery | a linear-gap DP with open == extend | the linear recurrence has no gap-state bookkeeping to get wrong |
| Restriction search | a naive character-by-character IUPAC scanner, every enzyme x 5 sequences | avoids the regex path entirely |
| Genetic code tables | per-codon table lookup, all 64 codons of all 5 codes | checks the translation path against the table it claims to implement |
| ORF finding | a naive finder written from the definition, no shared code | 240 runs; coordinates additionally verified by slicing the original sequence, and the ORF set checked to be preserved under reverse complement |
| Codon statistics | the published definitions of RSCU, CAI and Nc | recomputed independently; family sums, bounds and the reliability criterion also pinned |
| Mass and ε₂₆₀ | the published 5'-OH oligonucleotide formula and the additive extinction model | this found a real defect, below |
| Primer design | the template itself | each primer is sliced back out of the template, and the amplicon must begin with the forward primer and end with the reverse complement of the reverse primer — the practical statement of whether a pair amplifies what is reported |
| Motif search | the PROSITE syntax definition and constructed instances | all 11 presets; coordinates verified on both strands |
| CpG islands | the island's own interval | reported GC and obs/exp must describe the island, not the windows it was merged from; this found a real defect, below |
| Genetic codes | the NCBI tables as distributed in Biopython | all 64 codons and every initiation codon of tables 1, 2, 4, 5 and 11; this found a real defect, below. Re-run with `npm run audit-codons` |
| IUPAC codes | the published definitions, and the complement table derived from each code's base set | all 15 codes; two independent resolution paths cross-checked |
| Protein properties | the Kyte & Doolittle scale and published residue masses | all 20 residues; pI checked by requiring zero net charge at the reported pH |
| Circular topology | rotational symmetry: a plasmid has no privileged origin | 25 constructs x 5 rotations; origin-spanning sites planted for all 75 enzymes; this found a real defect, below |
| FASTA parsing | the input itself: no residue outside a header or comment may vanish | 60 round trips; six malformed inputs; CRLF, CR and LF |
| Restriction panel | REBASE EMBOSS files v404 (2024), all 75 enzymes, site and both cut offsets | a mistyped cut offset yields a plausible fragment pattern rather than an error, and the scanner oracle checks only where sites are, not where they are cut |
| Schizomer annotations | the cut offsets themselves | an isoschizomer shares the cut position, a neoschizomer does not; conflating them misstates what ends a digest leaves |
| Strand symmetry of cutting | the physical invariant that a duplex has no privileged strand | every top-strand cut must reappear as a bottom-strand cut at the mirrored coordinate in the reverse complement; the only check that constrains the minus-strand branch |
| Digest partition | the fragments themselves | they must tile the molecule with no gap or overlap, linear and circular; confirms the audited cut offsets are also *applied* correctly |

The restriction panel was audited against REBASE in full: **all 75 enzymes match on
recognition site and on both cut offsets**. The reference used is Biopython's
`Bio/Restriction/Restriction_Dictionary.py`, which is generated directly from the
REBASE EMBOSS files with no hand transcription. `npm run audit-enzymes` re-runs the
comparison against the current REBASE release (this needs network access);
`node tools/audit-enzymes.mjs --fixture` regenerates the offline fixture that pins
the panel in CI. The audit did correct one annotation: SmaI and XmaI were labelled
isoschizomers when they are neoschizomers — they share the recognition sequence
CCCGGG but cut at different positions, so SmaI leaves blunt ends and XmaI a 5'
overhang. The field was not displayed, so no result was ever affected, but the
distinction is now enforced by test.

**These tests found six real defects.**

The first was in minus-strand cut coordinates. A non-palindromic site can occur in
either orientation; when it lies on the minus strand the two strands exchange roles,
so the enzyme's own top-strand cut falls on the molecule's bottom strand. The code
reflected the coordinates but did not exchange the strands, transposing the two cut
positions. Fragment boundaries were displaced by the overhang length (4 nt) and the
overhang polarity was inverted. Only three panel enzymes have non-palindromic sites,
but they are BbsI, BsaI and BsmBI — the Golden Gate enzymes, where the position of a
cut outside the recognition site is the whole point. No unit test had reached that
branch, because every restriction test used a palindromic enzyme.

The second was in molecular weight. The code applied both the water and the
metaphosphate corrections at once, and used 79.0 for metaphosphate where the value is
79.98, so it reported a figure 79.00 g/mol above the 5'-OH mass and 0.98 below the
5'-phosphate mass — neither species. For a 20-mer that is 1.3 %, and it carried into
the micrograms-per-A260 figure used to resuspend oligonucleotides. The default is now
the 5'-OH form that synthesis delivers, the phosphorylated form is available
explicitly, and the interface says which it reports.

The third was in CpG island statistics. Windows were merged correctly but their
statistics were combined pairwise as the merge proceeded, weighting the last window at
one half and the one before at one quarter, so the reported GC described the island's
trailing edge — which always sits near the selection threshold. A 940 bp island of
78.7 % GC was reported as 50.5 %. Statistics are now recomputed over the island.

The fourth was an omitted initiation codon. NCBI table 2 (vertebrate mitochondrial)
lacked GTG, which NCBI lists as an initiator, so a GTG-initiated reading frame under
that code was not reported at all when alternative initiators were enabled - a
silently absent result rather than a wrong one. The other 320 codon assignments across
the five tables were correct. Two hand transcriptions of NCBI's printed tables put
errors into the reference rather than finding this one, so the comparison is now
scripted against machine-readable NCBI data and pinned in the suite.

The fifth was in circular coordinates. A site straddling the origin of a plasmid is
found in a sequence extended by L-1 bases, and the resulting cut coordinates were
reported without being brought back onto the circle: BsaI on a 206 bp circle was
reported as cutting at 211 and 215 rather than 5 and 9. Fragment lengths were correct
throughout, because the digest normalises separately; the error was confined to the
site table, and therefore to the type IIS enzymes whose cut position outside the
recognition site is the reason they are chosen.

The sixth was in the substitution matrix. The EDNAFULL R/S cell was -4; the
published NUC.4.4 value is -2. It affected only alignments in which one sequence carried a
purine ambiguity code (R) opposite a strong ambiguity code (S) — rare, but silently
wrong when it occurred, and invisible to every test that used unambiguous sequence.
It was corrected and the full 15 x 15 matrix is now pinned cell by cell.

## Tier 2 — the external checks

| # | Area | Compare against | Acceptance | File |
|---|---|---|---|---|
| 1 | Melting temperature | IDT OligoAnalyzer, Primer3 `oligotm` | within 1.0 °C | `validation/01-melting-temperature.md` |
| 1b | Molecular weight, ε₂₆₀ | IDT OligoAnalyzer, OligoCalc | MW within 1 g/mol | `validation/01b-mass-extinction.md` |
| 2 | Pairwise alignment | EMBOSS `needle`, `water` | **exact** score match | `validation/02-alignment.md` |
| 3 | Restriction mapping | NEBcutter v3, EMBOSS `restrict` | identical positions | `validation/03-restriction.md` |
| 3b | Non-palindromic enzymes, both orientations | NEBcutter v3, EMBOSS `restrict` | identical cut positions; same overhang polarity in both orientations | `validation/03b-orientation.md` |
| 4 | Codon usage, CAI, Nc | EMBOSS `cai`/`chips`, CodonW | Nc close; CAI ranking | `validation/04-codon-usage.md` |
| 5 | ORFs and translation | NCBI ORFfinder, EMBOSS `getorf` | identical coordinates | `validation/05-orf.md` |

## Why these five external checks

They are the analyses where a wrong answer is both plausible and consequential, and
where an authoritative reference implementation exists.

Check 3b exists because of a defect found during development. The main plasmid
fixture carries every non-palindromic site on the plus strand, so it cannot exercise
the minus-strand code path at all — the path where the cut coordinates were
transposed. A fixture that cannot reach the branch where a bug lives provides no
assurance about it, however many enzymes it covers. 3b places each of BbsI, BsaI and
BsmBI in both orientations and asks the external tool to confirm the overhang
polarity is the same either way.

Check 1b exists because molecular weight is quoted on every supplier's spec sheet, so
a user will compare it within minutes of opening the tool — and because the end
correction that distinguishes the 5'-OH form from the 5'-phosphate form is exactly the
kind of detail that is easy to get wrong and impossible to notice from the number
alone. SeqBench did get it wrong.

Composition statistics and motif search are omitted: they are
arithmetically shallow, already pinned by unit tests, and have no single authoritative
implementation to compare against. Protein pI and GRAVY are omitted for the same
reason, with the caveat that pI values differ systematically between tools according to
the pKa set used — if a reviewer raises this, the answer is that SeqBench uses
Lehninger values and the figure should be compared only against tools using the same
set.

## Order of work

Do **check 2 first**. EMBOSS implements the same algorithms with the same matrices and
gap model, so the scores should match exactly rather than approximately. It is
therefore the only check that gives a clean pass/fail signal, and a failure there would
indicate a defect in the dynamic-programming core that every other result depends on.

Then **checks 3 and 3b**, which are pure lookup-and-coordinate comparisons and will
expose any systematic off-by-one in the cut-position convention. Run 3b even though
the enzyme panel has been audited against REBASE in full: that audit confirms the
stored cut offsets are correct, not that they are applied correctly to a site found
on either strand, which is a different question and is where the one defect in this
area actually was.

Then **check 1**. Expect this to need the most care: a constant offset across all twelve
oligonucleotides means a salt-correction or concentration mismatch in how the external
tool was configured, not a parameter error. Resolve the configuration before concluding
anything about the implementation.

**Checks 4 and 5** last, because both involve definitional differences that are not
defects. EMBOSS `getorf -find 1` reports stop-to-stop regions, which is a different
definition from an ATG-initiated ORF; and CAI is meaningless across tools unless both
are given the identical reference codon table.

## Recording the outcome

Fill the empty columns in each file, commit them, and summarise in the manuscript's
Implementation section under *Validation*. Report disagreements as well as agreements:
a stated and explained discrepancy is far stronger in review than silence, and a
reviewer who finds an unmentioned one will doubt the rest.

Where a check reveals a genuine defect, fix it, add a regression test to
`test/core.test.js` that would have caught it, and note it in Results alongside the
three defects already reported there.

## Environment note

These comparisons require network access or local installations of EMBOSS, CodonW and
a browser pointed at IDT and NEBcutter. They are therefore run by hand outside this
repository's CI, which deliberately has no dependencies and no network requirements.
Record the tool versions used — EMBOSS and REBASE in particular are versioned and their
outputs change between releases.
