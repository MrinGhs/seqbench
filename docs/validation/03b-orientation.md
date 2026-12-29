# Validation 3b — non-palindromic enzymes in both orientations

Compare against NEBcutter v3 or EMBOSS `restrict`.

```bash
restrict -sequence 03b-orientation.fasta -enzymes BbsI,BsaI,BsmBI -outfile restrict_orientation.txt
```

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
| BbsI | `GAAGAC` | + | 21 | 28 | 32 | 4 nt 5' | | | |
| BbsI | `GAAGAC` | - | 47 | 40 | 44 | 4 nt 5' | | | |
| BsaI | `GGTCTC` | + | 73 | 79 | 83 | 4 nt 5' | | | |
| BsaI | `GGTCTC` | - | 99 | 93 | 97 | 4 nt 5' | | | |
| BsmBI | `CGTCTC` | + | 125 | 131 | 135 | 4 nt 5' | | | |
| BsmBI | `CGTCTC` | - | 151 | 145 | 149 | 4 nt 5' | | | |

Molecule length 176 bp.

If an external tool reports only one cut position per site, compare it against the
top-strand column. If the two orientations of the same enzyme disagree in overhang
polarity, that is the defect described above.


## Result

**RUN 2026-12-28, EMBOSS 6.6.0.0 `restrict`. Result: PASS.**

| Enzyme | Site | Strand | SeqEnclave cuts | EMBOSS cuts | Match |
|---|---|---|---|---|---|
| BbsI | 21 | + | 28/32 | 28/32 | yes |
| BbsI | 47 | − | 40/44 | 40/44 | yes |
| BsaI | 73 | + | 79/83 | 79/83 | yes |
| BsaI | 99 | − | 93/97 | 93/97 | yes |
| BsmBI | 125 | + | 131/135 | 131/135 | yes |
| BsmBI | 151 | − | 145/149 | 145/149 | yes |

This is the fixture that justifies its own existence. The default check 3 plasmid carries
every non-palindromic site on the plus strand, so it exercised **no** minus-strand site at
all — confirmed by instrumenting the comparison, which reported 0 of 155 cut sites on the
minus strand. The transposed minus-strand coordinates would therefore have passed check 3
unnoticed. On this fixture EMBOSS confirms all three minus-strand cuts; before the fix
SeqEnclave reported them reversed (44/40, 97/93, 149/145), so this check would have caught
the defect.
