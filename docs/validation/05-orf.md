# Validation 5 — ORF detection and translation

Compare against NCBI ORFfinder (https://www.ncbi.nlm.nih.gov/orffinder/) and EMBOSS
`getorf` / `transeq`.

```bash
getorf -sequence 05-orf.fasta -table 0 -minsize 90 -find 3 -auto -outseq getorf.fa
transeq -sequence 05-orf.fasta -frame 6 -table 0 -outseq transeq.fa
```

**Match the settings:** ORFfinder "minimal ORF length" in nt (90 nt = 30 aa);
genetic code 1; "ATG only" to match the SeqEnclave default. EMBOSS `getorf -find 1`
returns translations between stops, which is **not** the same definition as an
ATG-initiated ORF — use `-find 3` for ATG-initiated regions if comparing like with
like.

**RUN 2026-12-28, EMBOSS 6.6.0.0. Result: PASS, with a documented convention
difference.** `getorf -find 3` reports `[11 - 460]`; SeqEnclave reports 11–463. The
start coordinate and the 150-residue translation are identical. The 3 nt difference is
exactly the terminal stop codon (TAA at 461–463, confirmed): SeqEnclave includes the stop
in the nucleotide span, as NCBI ORFfinder does, while `getorf` excludes it. This is a
reporting convention, not a disagreement about where the ORF is. Note also that
`getorf` writes sequences, so it takes `-outseq`, not `-outfile`.

**Acceptance:** identical coordinates for every ORF above the threshold. A reverse-strand
coordinate discrepancy that equals (sequence length - reported position + 1) indicates a
strand-convention difference rather than a defect.

| Field | SeqEnclave (default: ATG only, >=30 aa, both strands) |
|---|---|
| See `docs/validation/05-orf-results.csv`, exported from the ORFs panel | |

Export the ORF table from the application (ORFs tab -> Download CSV) into this
directory before comparing, so the diff is against a file rather than a screenshot.
