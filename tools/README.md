# Evaluation scripts / 評価用スクリプト

Scripts used in the evaluations of the LINDA paper (Netsu et al., Hort. J., in preparation).
They do not change LINDA itself. / LINDA 本体は変更しない。

| Script | What it does |
|---|---|
| `eval_primers.py` | Applies Step 4 of LINDA (MFEprimer evaluation and selection criteria) to given primer pairs. / 与えたプライマー対に LINDA の Step 4（MFEprimer による評価・選抜基準）を適用する。 |
| `primer_site_genotype.py` | In silico co-dominant PCR by primer-site search (up to N mismatches, ungapped) in a genome such as one haplotype of a phased assembly. / プライマー結合部位の探索による in silico 共優性 PCR。 |

Input tables / 入力表 (`data/`)

- `markers_ShimadaR2026_LID.tsv`: the 18 primer pairs of Shimada et al. (2026), LID-1 to LID-18 (for LID-17 the reverse primer as it occurs in the 'Wanbaiyou' genome).
- `markers_screening2022.tsv`: the 48 primer pairs screened by PCR in 2022 (R02-R06), with the result and whether the reference carries the longer allele.

Examples / 実行例

```bash
python3 tools/eval_primers.py --linda . --pairs tools/data/markers_ShimadaR2026_LID.tsv \
  -g Wanbaiyou_9chr.fa -e CUNphKi_r2.0.genome.masked.fa CUNphKu_r2.0.genome.masked.fa -o out_eval_LID -k LID -t 12
python3 tools/primer_site_genotype.py CUNphKi_r2.0.genome.masked.fa tools/data/markers_ShimadaR2026_LID.tsv 3 > LID_Ki.tsv
```
