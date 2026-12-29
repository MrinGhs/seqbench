# Validation 2 — pairwise alignment

Compare against EMBOSS `needle` (global) and `water` (local). EMBOSS uses the same
EDNAFULL and BLOSUM62 matrices and the same affine gap model, so scores should match
**exactly**, not approximately.

```bash
needle -asequence 02-alignment-A.fasta -bsequence 02-alignment-B.fasta \
       -gapopen 10.0 -gapextend 0.5 -datafile EDNAFULL -outfile needle.txt

water  -asequence 02-alignment-A.fasta -bsequence 02-alignment-B.fasta \
       -gapopen 10.0 -gapextend 0.5 -datafile EDNAFULL -outfile water.txt

needle -asequence 02-alignment-protein.fasta:protein_A \
       -bsequence 02-alignment-protein.fasta:protein_B \
       -gapopen 11.0 -gapextend 1.0 -datafile EBLOSUM62 -outfile needle_prot.txt
```

**Acceptance:** identical score and identical identity/gap counts. A different but
equal-scoring traceback is acceptable where co-optimal alignments exist; a different
*score* is a defect.

**RUN 2026-12-28, EMBOSS 6.6.0.0. Result: PASS — every metric identical.**

| Comparison | Metric | SeqEnclave | EMBOSS | Match? |
|---|---|---|---|---|
| DNA global (needle) | Score | **1333.0** | 1333.0 | yes |
| DNA global | Length | 300 | 300 | yes |
| DNA global | Identity | 279/300 (93.0 %) | 279/300 (93.0 %) | yes |
| DNA global | Gaps | 9 (3.0 %) | 9/300 (3.0 %) | yes |
| DNA local (water) | Score | **1333.0** | 1333.0 | yes |
| DNA local | Length | 300 | 300 | yes |
| DNA local | Identity | 279/300 (93.0 %) | 279/300 (93.0 %) | yes |
| Protein global | Score | **685.0** | 685.0 | yes |
| Protein global | Identity | 148/150 (98.7 %) | 148/150 (98.7 %) | yes |

> Note on EMBOSS end-gap handling: `needle` penalises terminal gaps by default
> (`-endweight` controls this). SeqEnclave's default global mode does the same; its
> "free end gaps" option corresponds to `needle -endweight N`. Compare like with like.
