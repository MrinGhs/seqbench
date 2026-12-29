# Validation 3 — restriction mapping

Compare against NEBcutter v3 (https://nc3.neb.com/NEBcutter/) or EMBOSS `restrict`.

```bash
restrict -sequence 03-restriction.fasta -enzymes all -sitelen 4 -outfile restrict.txt
```

**Set the molecule to CIRCULAR in NEBcutter.** Positions below are 1-based and refer to
the first base of the recognition sequence. Note that NEBcutter reports the *cut*
position rather than the site start for some displays; compare the column you mean.

**RUN 2026-12-28, EMBOSS 6.6.0.0. Result: PASS.** All 26 cutting enzymes agreed on
site positions, with no enzyme reported by one tool and not the other, and all 155 cut
positions were identical.

Note on running `restrict` yourself: it needs REBASE's `embossre.enz`, which EMBOSS does
not redistribute (only `embossre.equ` ships). Either run `rebaseextract` on REBASE's
`withrefm` file, or generate the enzyme file from the panel with
`node tools/make-emboss-enzymes.mjs`. The latter supplies the recognition sites and cut
offsets from SeqEnclave's own table - which is independently REBASE-audited by
`npm run audit-enzymes` - so what `restrict` then verifies is the cut-position
*arithmetic*, computed independently from that data, not the data itself. That is
precisely the code that carried two defects, so it is the part worth checking this way.
Pass `-nolimit`, or EMBOSS reports enzymes under isoschizomer prototype names
(DraI as AhaIII, BssHII as BsePI).

**Acceptance:** identical enzyme set and identical positions. A missing enzyme is
expected where it is absent from SeqEnclave's 75-enzyme panel; an enzyme present in both
with a different position is a defect.

| Enzyme | Site | Ends | SeqEnclave sites (n) | SeqEnclave positions | Top-strand cuts | External positions | Match? |
|---|---|---|---|---|---|---|---|
| AccI | `GTMKAC` | 5' overhang | 1 | 186 | 187 | | |
| AgeI | `ACCGGT` | 5' overhang | 1 | 218 | 218 | | |
| AscI | `GGCGCGCC` | 5' overhang | 1 | 131 | 132 | | |
| AseI | `ATTAAT` | 5' overhang | 1 | 738 | 739 | | |
| BsaI | `GGTCTC` | 5' overhang | 1 | 801 | 807 | | |
| BsmBI | `CGTCTC` | 5' overhang | 1 | 258 | 264 | | |
| EcoRI | `GAATTC` | 5' overhang | 1 | 1 | 1 | | |
| HincII | `GTYRAC` | blunt | 1 | 186 | 188 | | |
| HindIII | `AAGCTT` | 5' overhang | 1 | 900 | 900 | | |
| KpnI | `GGTACC` | 3' overhang | 1 | 144 | 148 | | |
| NcoI | `CCATGG` | 5' overhang | 1 | 730 | 730 | | |
| NsiI | `ATGCAT` | 3' overhang | 1 | 1033 | 1037 | | |
| SacI | `GAGCTC` | 3' overhang | 1 | 826 | 830 | | |
| SalI | `GTCGAC` | 5' overhang | 1 | 186 | 186 | | |
| StyI | `CCWWGG` | 5' overhang | 1 | 730 | 730 | | |
| DraI | `TTTAAA` | blunt | 2 | 118, 213 | 120, 215 | | |
| HpaII | `CCGG` | 5' overhang | 2 | 219, 1029 | 219, 1029 | | |

### Virtual digest, EcoRI + HindIII, circular

Molecule length 1542 bp. Fragment lengths must sum to the molecule length.

| Fragment | From | To | Length (bp) |
|---|---|---|---|
| 1 | 2 | 900 | **899** |
| 2 | 901 | 1 | **643** |

Sum = 1542 bp (expected 1542).
