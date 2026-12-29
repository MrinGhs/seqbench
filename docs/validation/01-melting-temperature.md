# Validation 1 — melting temperature

Compare against IDT OligoAnalyzer, Primer3 (`oligotm`), or any tool implementing
SantaLucia (1998) unified nearest-neighbour parameters.

**Conditions must be matched exactly or the comparison is meaningless:**

- Oligo (total strand) concentration: 500 nM
- Na+ : 50 mM
- Mg2+ : 0 mM
- dNTPs: 0 mM
- Nearest-neighbour parameter set: SantaLucia 1998 (unified)
- Salt correction: SantaLucia 1998 entropic

In IDT OligoAnalyzer set Target Type = DNA, Oligo Conc = 0.5 uM, Na+ = 50 mM,
Mg2+ = 0 mM, dNTPs = 0 mM. In Primer3 `oligotm` use `-tp 1 -sc 1 -n 0 -d 0 -mv 50 -dv 0`.

**RUN 2026-12-28, primer3 2.6.1 `oligotm -tp 1 -sc 1 -n 0 -d 500 -mv 50 -dv 0`.
Result: PASS after a fix — agreement is now exact (0.00 degC) on every oligo.**

This check found a real defect. On the first run, 9 of 12 oligos agreed to 0.00 degC and
three disagreed by 0.88-1.12 degC: `GCGCGCGCGCGCGCGCGCGC`, `ACGTACGTACGTACGT` and
`TGCATGCATGCATGCATGCA` - every one of them self-complementary, and no others. SeqEnclave
applied the C_T/4 concentration term unconditionally and omitted SantaLucia's symmetry
correction, so palindromic oligonucleotides read about 1 degC low. Both strands of a
self-complementary duplex are the same molecule, so the term is C_T and
dS(sym) = -1.4 cal/mol/K applies. After the fix, agreement is exact across 160 random
oligonucleotides (40 of them self-complementary) and a six-point salt series.

**Acceptance:** agreement within 1.0 degC. A systematic offset across all oligos
indicates a salt-correction or concentration mismatch, not a parameter error.

| # | Oligo (5'->3') | nt | GC % | SeqEnclave NN Tm (degC) | External Tm | Delta |
|---|---|---|---|---|---|---|
| 1 | `GTCTCGACTTGCATAGCTAG` | 20 | 50.0 | **52.96** | 52.96 | 0.00 |
| 2 | `ATGGTGCATCTGACTCCTGA` | 20 | 50.0 | **55.74** | 55.74 | 0.00 |
| 3 | `GCGCGCGCGCGCGCGCGCGC` | 20 | 100.0 | **80.97** | 80.97 | 0.00 |
| 4 | `AAAAAAAAAAAAAAAAAAAA` | 20 | 0.0 | **39.00** | 39.00 | 0.00 |
| 5 | `ACGTACGTACGTACGT` | 16 | 50.0 | **51.08** | 51.08 | 0.00 |
| 6 | `CGTTGCAACCTGGAATTCGC` | 20 | 55.0 | **58.18** | 58.18 | 0.00 |
| 7 | `TTGACCTGCAGGCATGCAAG` | 20 | 55.0 | **58.89** | 58.89 | 0.00 |
| 8 | `GGATCCTCTAGAGTCGACCT` | 20 | 55.0 | **54.40** | 54.40 | 0.00 |
| 9 | `CAGTCAGTCAGTCAGTCAGTCAGT` | 24 | 50.0 | **58.50** | 58.50 | 0.00 |
| 10 | `ATCGATCGATCGATCG` | 16 | 50.0 | **48.28** | 48.28 | 0.00 |
| 11 | `TGCATGCATGCATGCATGCA` | 20 | 50.0 | **60.90** | 60.90 | 0.00 |
| 12 | `GACCTGCAGGCATGCAAGCTTGGC` | 24 | 62.5 | **65.97** | 65.97 | 0.00 |

### Secondary check: thermodynamic parameters

Published dH / dS can be compared directly where the tool exposes them.

| Oligo | SeqEnclave dH (kcal/mol) | SeqEnclave dS (cal/mol/K, salt-corrected) |
|---|---|---|
| `GTCTCGACTTGCATAGCTAG` | -156.9 | -449.5 |
| `ATGGTGCATCTGACTCCTGA` | -151.1 | -427.8 |
| `GCGCGCGCGCGCGCGCGCGC` | -193.2 | -515.3 |
| `AAAAAAAAAAAAAAAAAAAA` | -145.5 | -434.5 |

### Salt and divalent-cation behaviour

These rows test the von Ahsen (2001) conversion,

    [Na+]eq = [monovalent] + 120 * sqrt([Mg2+] - [dNTP])      (concentrations in mmol/L)

**RUN 2026-12-29, primer3 2.6.1 `calc_tm` (SantaLucia parameters and salt
correction, 500 nM oligo). Result: PASS after a fix.**

This check found a second real defect, and the first run of it could not have.
SeqEnclave used a linear conversion, [Na+]eq = [Na+] + 140 x ([Mg2+] - [dNTP]). The
published relation is sub-linear. The earlier comparison in this file was run at
[Mg2+] = 0 by design, to isolate the nearest-neighbour parameters and the
monovalent correction from the divalent conversion - and so could not see the
divalent conversion at all, at any oligo. Repeating it in PCR buffer exposed a
systematic offset of about +1 degC, in the direction that makes a primer look more
stable than it is:

| Oligo (5'->3') | SeqEnclave, linear 140x | SeqEnclave, published 120*sqrt | primer3 | Delta after fix |
|---|---|---|---|---|
| `GTCTCGACTTGCATAGCTAG` | 60.40 | **59.33** | 59.326 | 0.00 |
| `ATGGTGCATCTGACTCCTGA` | 63.60 | **62.47** | 62.469 | 0.00 |
| `CGTTGCAACCTGGAATTCGC` | 65.62 | **64.55** | 64.555 | 0.00 |
| `GCGCGCGCGCGCGCGCGCGC` | 88.07 | **87.06** | 87.057 | 0.00 |

Conditions: 500 nM oligo, 50 mM Na+, 1.5 mM Mg2+, 0.2 mM dNTP - the interface
defaults. Agreement is now exact at both [Mg2+] = 0 and in PCR buffer, and the
relation itself is pinned at four buffer compositions in `test/oracles.test.js`,
including the case where dNTPs chelate all the magnesium and the divalent term
must vanish rather than go negative.

| Na+ (mM) | Mg2+ (mM) | dNTP (mM) | [Na+]eq (mM) | SeqEnclave Tm (degC) | External Tm |
|---|---|---|---|---|---|
| 50 | 0 | 0 | 50.0 | **52.96** | |
| 50 | 1.5 | 0 | 197.0 | **59.59** | |
| 50 | 1.5 | 0.2 | 186.8 | **59.33** | 59.326 |
| 50 | 3 | 0.2 | 250.8 | **60.78** | |
| 200 | 0 | 0 | 200.0 | **59.66** | |
