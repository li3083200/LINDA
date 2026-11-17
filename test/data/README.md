# Test data (simulated)

Small simulated dataset for checking that LINDA is installed and runs correctly.
It is **not** real citrus data. Made with `test/make_test_data.py --chrom-len 200000 --n-indels 10 --depth 12 --seed 7`.

| File | Content |
|---|---|
| `ref.fa` | random "reference" genome, 3 chromosomes × 200 kb, with two duplicated 3-kb segments per chromosome |
| `sample.hap1.fa` | haplotype 1 of the diploid "sample"; carries all 30 simulated indels (150–350 bp) and SNPs |
| `cultivar2.fa` | another "cultivar" carrying about half of the indels |
| `reads.fq.gz` | HiFi-like reads (10–20 kb, 0.1% errors, about 12× per haplotype) from the two haplotypes of the sample |
| `truth.tsv` | position (0-based), type (in the sample), length and zygosity of each simulated indel |

Run (from the repository root, about 30 s with 4 threads):

```bash
python3 linda.py -g test/data/ref.fa -r test/data/reads.fq.gz \
    -e test/data/sample.hap1.fa test/data/cultivar2.fa -o test_out -k example -t 4
python3 test/check_test.py test/data/truth.tsv test_out/example.markers.tsv
```

Expected result: 25 markers (`test/expected/example.markers.tsv`), of which 22 are amplified in all three genomes
(`test/expected/example.markers_all_genomes.tsv`); the other 5 candidates are rejected (`no_GC_in_3prime_5nt` 3,
`hairpin_or_dimer` 1, `not_single_amplicon` 1; see `test/expected/example.all_candidates.tsv`).
