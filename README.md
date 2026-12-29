# SeqEnclave

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25745276.svg)](https://doi.org/10.5281/zenodo.25745276)

A sequence-analysis workbench for molecular biology that runs entirely in the
browser. No installation, no server, no runtime dependencies, and no network
request after the page loads — sequence data never leave the machine.

## What it does

| Area | Functions |
| :--- | :--- |
| Sequence | FASTA parsing, IUPAC handling, reverse complement, transcription, GC content and skew, molecular weight, extinction coefficient |
| Translation | Six-frame translation, NCBI genetic code tables 1, 2, 4, 5 and 11, ORF detection with alternative initiators |
| Restriction | 75-enzyme panel, site mapping on both strands, virtual digestion of linear and circular molecules, gel simulation |
| Primers | PCR primer design over the whole sequence or a chosen target, with nearest-neighbour melting temperatures, hairpin and dimer screening, and a per-constraint explanation when no pair is found |
| Alignment | Needleman–Wunsch, Smith–Waterman and semi-global alignment with affine gaps, EDNAFULL and BLOSUM62 |
| Motifs | IUPAC, PROSITE and regular-expression search, CpG island detection |
| Codon usage | Codon counts, RSCU, CAI, effective number of codons |

Results can be exported as a single self-contained HTML report that opens
offline and carries the input, every parameter in force, and the output.

## Running it

It is static files, so any web server will do:

```bash
npm run serve
```

Then open <http://localhost:8080>.

Opening `index.html` by double-clicking does **not** work: browsers refuse to
load ES modules from a `file://` URL. For that case, build a single file with
everything inlined, which does open by double-clicking:

```bash
npm run standalone
```

## Tests

```bash
npm test
```

150 tests. They check published worked examples, algorithmic invariants, and
agreement with independent sources of truth — the NCBI genetic code tables and
the REBASE enzyme data as distributed with Biopython, and the published
nearest-neighbour thermodynamic parameters — rather than chasing line coverage.
Several of them exist because they caught a defect that produced plausible but
incorrect output.

External agreement is recorded in `docs/validation-plan.md`, with per-check
protocols and inputs in `docs/validation/`. Alignment scores, restriction cut
positions, codon statistics and melting temperatures were compared against
EMBOSS and primer3; the audits that compare the reference tables against their
upstream sources can be re-run:

```bash
npm run audit-enzymes
```

```bash
npm run audit-codons
```

## Requirements

Node 18 or newer for the tests and tooling. A current browser to use the
application. The enzyme and codon-table audits fetch their reference data and
so need network access; nothing else does.

## Licence

MIT. See `LICENSE`.

## Citation

If SeqEnclave contributed to work you are publishing, please cite the software
together with the primary method references for the analyses you used, listed
in the Methods & citation tab of the application:

> Ghosh, M. (2026). SeqEnclave: a dependency-free client-side workbench for
> molecular biology sequence analysis. Zenodo.
> https://doi.org/10.5281/zenodo.25745276

The DOI above is the concept DOI and always resolves to the latest version.
To cite this specific release, use https://doi.org/10.5281/zenodo.25749886
