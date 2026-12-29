# Validation 4 — codon usage, CAI and Nc

Compare against EMBOSS `cai` / `chips` or CodonW.

```bash
# CAI against a reference codon-usage table (Eco_h.cut ships with EMBOSS)
cai -seqall 04-codon.fasta -cfile Eco_h.cut -outfile cai.txt

# Effective number of codons
chips -seqall 04-codon.fasta -outfile chips.txt

# CodonW equivalent
codonw 04-codon.fasta -nomenu -cai -enc -gc3s
```

**Important caveat on CAI:** the value depends entirely on the reference set. SeqEnclave
bundles an abridged highly-expressed *E. coli* table; EMBOSS `Eco_h.cut` is a
different tabulation of the same organism. Expect the same *ranking* of sequences and
a similar magnitude, **not** an identical number. To compare exactly, export SeqEnclave's
reference weights and supply the identical table to both tools.

Nc has no such dependency and should agree closely.

| Record in `04-codon.fasta` | Codons | CAI (bundled *E. coli* ref) | N~c~ | N~c~ flag | GC3s |
|---|---:|---:|---:|---|---:|
| `uniform_synonymous_usage` | 300 | **0.2137** | **60.882** | reliable | 51.33 % |
| `mild_bias` | 300 | **0.2143** | **42.511** | reliable | 49.00 % |
| `strong_bias` | 300 | **0.2434** | **25.789** | reliable | 49.67 % |
| `near_single_codon` | 300 | **0.2150** | **20.266** | reliable | 46.33 % |

Codon counts exclude ambiguous and frame-breaking codons. CAI is reference-set
dependent and is reported here only so that the four records can be ranked against
each other; it is not compared with an external tool, for the reason given below.

**These four records are the whole of the shipped fixture.** An earlier version of
this file summarised a single 154-codon all-optimal-codon sequence (CAI 1.0000,
N_c 20.00) that was retired when the fixture was replaced — see *Fixture provenance*
below — but the summary table was not updated with it, so it described a sequence the
protocol no longer ships. Anyone running the protocol on the shipped fixture would
have found no such record. The table above is generated from the shipped file.

### Most-used codons of `mild_bias` (for spot-checking the count and RSCU columns)

| Codon | AA | Count | Per 1000 | Fraction of AA | RSCU |
|---|---|---|---|---|---|
| `ATG` | M | 19 | 63.3 | 1.000 | 1.000 |
| `TGG` | W | 17 | 56.7 | 1.000 | 1.000 |
| `AAC` | N | 13 | 43.3 | 0.765 | 1.529 |
| `TAC` | Y | 13 | 43.3 | 0.565 | 1.130 |
| `GAA` | E | 12 | 40.0 | 0.667 | 1.333 |
| `CAA` | Q | 12 | 40.0 | 0.800 | 1.600 |
| `GGA` | G | 11 | 36.7 | 0.733 | 2.933 |
| `AGA` | R | 11 | 36.7 | 0.786 | 4.714 |
| `TGC` | C | 10 | 33.3 | 0.625 | 1.250 |
| `TTC` | F | 10 | 33.3 | 0.714 | 1.429 |

## Result

**RUN 2026-12-28, EMBOSS 6.6.0.0 `chips`. Result: PASS for N_c.**

On the bundled fixture both tools return N_c = 20.000 — but that is the *minimum
possible* value, reached when exactly one codon per amino acid is used, so agreement
there is a boundary case that discriminates very little. The fixture is degenerate for
this purpose. The comparison was therefore repeated on sequences spanning the whole
meaningful range, built so that every amino acid stays represented while the preference
for one codon per family is varied:

| Codon-usage bias | SeqEnclave N_c | EMBOSS `chips` N_c | Delta |
|---|---|---|---|
| even | 61.000 | 61.000 | 0.000 |
| mild | 43.827 | 43.827 | 0.000 |
| strong | 26.638 | 26.638 | 0.000 |
| extreme | 21.547 | 21.547 | 0.000 |

Exact agreement to three decimals across the full range 61 → 21.5.

One divergence is worth recording because it is informative rather than a defect. On a
sequence using only three amino acids, SeqEnclave returned 48.003 and `chips` 38.994.
There, several degeneracy classes are not estimable at all, so both tools are
substituting for missing terms — SeqEnclave imputes from the estimable classes and
**reports `reliable: false`**, while `chips` returns a bare number. N_c is not a
meaningful statistic for such a sequence; the difference reflects two defensible choices
in a regime where the quantity is undefined, and SeqEnclave says so where EMBOSS does not.

CAI is **not** compared here. CAI is defined relative to a reference set of highly
expressed genes, and values from two tools are incomparable unless the reference table
is identical; EMBOSS's shipped `.cut` tables are not the table SeqEnclave carries. Compare
CAI only against a tool given the same reference, or compare rankings rather than values.

## Fixture provenance (corrected 2026-12-28)

An earlier version of this check shipped a single sequence whose N~c~ was
exactly 20.000, the minimum the statistic can take. Any correct implementation
agrees at the floor of a scale, so that fixture could not support the claim
made for it. The file now holds four sequences generated deterministically by
`node tools/make-codon-fixture.mjs`, with synonymous-codon bias graded from
uniform to near-single-codon.

Values printed by EMBOSS `chips` 6.6.0 for the shipped file, and by SeqEnclave:

| Record | EMBOSS `chips` | SeqEnclave | Difference |
| :--- | ---: | ---: | ---: |
| `uniform_synonymous_usage` | 60.882 | 60.882 | 0.000 |
| `mild_bias` | 42.511 | 42.511 | 0.000 |
| `strong_bias` | 25.789 | 25.789 | 0.000 |
| `near_single_codon` | 20.266 | 20.266 | 0.000 |

Command:

```
chips -seqall docs/validation/04-codon.fasta -nosum -outfile chips.txt -auto
```

These four values are pinned in `test/oracles.test.js`, so the shipped fixture
and the published numbers cannot drift apart again.
