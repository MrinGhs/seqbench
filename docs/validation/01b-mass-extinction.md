# Validation 1b — molecular weight and extinction coefficient

Compare against IDT OligoAnalyzer (https://www.idtdna.com/calc/analyzer) or OligoCalc
(http://biotools.nubic.northwestern.edu/OligoCalc.html).

**Select the 5′-OH (unmodified, unphosphorylated) form**, which is what standard
phosphoramidite synthesis delivers and what both calculators report by default. A
5′-phosphorylated oligonucleotide is heavier by 79.98 g/mol; if every row is off by
about 79, the wrong form is selected on one side or the other.

**Acceptance:** molecular weight within 1 g/mol, extinction coefficient exact for the
additive model. OligoAnalyzer uses a nearest-neighbour extinction model by default and
will differ by a few per cent; compare against OligoCalc, or against OligoAnalyzer's
additive setting, or record the model used.

| Oligonucleotide | Length | SeqEnclave MW, 5′-OH (g/mol) | SeqEnclave ε₂₆₀ (L·mol⁻¹·cm⁻¹) | µg per A₂₆₀ | External MW | External ε₂₆₀ | Match? |
|---|---|---|---|---|---|---|---|
| `GTCTCGACTTGCATAGCTAG` | 20 | 6108.03 | 208300 | 29.3 | | | |
| `ATGGTGCATCTGACTCCTGA` | 20 | 6108.03 | 208300 | 29.3 | | | |
| `GCGCGCGCGCGCGCGCGCGC` | 20 | 6121.94 | 189000 | 32.4 | | | |
| `AAAAAAAAAAAAAAAAAAAA` | 20 | 6202.24 | 308000 | 20.1 | | | |
| `ACGTACGTACGTACGT` | 16 | 4881.24 | 172000 | 28.4 | | | |
| `CGTTGCAACCTGGAATTCGC` | 20 | 6093.01 | 207000 | 29.4 | | | |
| `TTGACCTGCAGGCATGCAAG` | 20 | 6142.05 | 217800 | 28.2 | | | |
| `GGATCCTCTAGAGTCGACCT` | 20 | 6093.01 | 207000 | 29.4 | | | |
| `CAGTCAGTCAGTCAGTCAGTCAGT` | 24 | 7352.84 | 258000 | 28.5 | | | |
| `ATCGATCGATCGATCG` | 16 | 4881.24 | 172000 | 28.4 | | | |
| `TGCATGCATGCATGCATGCA` | 20 | 6117.04 | 215000 | 28.5 | | | |
| `GACCTGCAGGCATGCAAGCTTGGC` | 24 | 7378.83 | 255600 | 28.9 | | | |

### Double-stranded mass

| Duplex | bp | SeqEnclave dsDNA MW (g/mol) | g/mol per bp | External | Match? |
|---|---|---|---|---|---|
| `GTCTCGACTTGCATAGCTAG` | 20 | 12234.08 | 611.7 | | |
| `ATGGTGCATCTGACTCCTGA` | 20 | 12234.08 | 611.7 | | |
| `GCGCGCGCGCGCGCGCGCGC` | 20 | 12243.88 | 612.2 | | |
| `AAAAAAAAAAAAAAAAAAAA` | 20 | 12224.28 | 611.2 | | |

An A:T pair weighs 617.41 and a G:C pair 618.39. The per-base-pair figure above is
slightly lower because each strand carries an end correction of -61.96, so a duplex of
n bp is 123.92 lighter than n times the paired-residue mass: about 6.2 per bp at n = 20,
falling to 1.2 at n = 100. The figure therefore approaches 617-618 from below as the
duplex lengthens, and a short duplex legitimately reads lower. A figure near 650
indicates a calculator reporting the sodium salt rather than the free acid.
