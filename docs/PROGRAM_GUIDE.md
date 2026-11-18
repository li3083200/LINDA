# LINDA program guide / LINDA プログラムの説明

This guide explains what each file and each step does, and the meaning of the main
variables, options and output columns. Comments in the source code give the same
information in English and Japanese.

このガイドでは、各ファイルと各段階の処理、主な変数・オプション・出力列の意味を説明する。
ソースコードの注釈にも、英語と日本語で同じ内容を書いてある。

## 1. Files / ファイル

| File / ファイル | Role (English) | 役割（日本語） |
|---|---|---|
| `linda.py` | Entry point without installation (`python3 linda.py -h`) | インストールせずに実行するための入口 |
| `linda/__init__.py` | Program information and version history | プログラム情報と版の履歴 |
| `linda/cli.py` | Reads the options and runs Steps 1–5 | オプションを読み、段階1〜5を実行する |
| `linda/mapping.py` | Step 1: read mapping | 段階1：リードのマッピング |
| `linda/svcall.py` | Step 2: SV calling and indel selection | 段階2：構造変異の検出とインデルの選抜 |
| `linda/design.py` | Step 3: primer design | 段階3：プライマー設計 |
| `linda/evaluate.py` | Step 4: amplicon prediction with MFEprimer | 段階4：MFEprimer による増幅の予測 |
| `linda/report.py` | Step 5: criteria and result tables | 段階5：判定と結果表 |
| `linda/fasta.py` | Reads segments of an indexed FASTA file | 索引付き FASTA から区間を読み出す |
| `linda/util.py` | Logging, program checks, running commands | ログ、プログラムの確認、コマンドの実行 |
| `linda/runinfo.py` | Writes the run record (`*_run_info.log`) | 実行記録を書く |
| `test/` | Simulated test data and checks | 模擬データと動作確認 |
| `legacy/` | Original scripts by T. Netsu (not maintained) | 根津による元のスクリプト（保守しない） |

## 2. Steps / 処理の段階

```
reads + reference
  │ Step 1  minimap2 -x map-hifi --secondary=no
  │         samtools view -q 60 -F 0x904 -e '![SA]'   (unique, unsplit alignments / 1か所に分割なしで貼り付いたもの)
  ▼         samtools sort, index                        → <name>.sorted.bam
  │ Step 2  sniffles --reference                        → <name>.sniffles.vcf
  ▼         INS/DEL, PASS, -s..-l bp, DR+DV >= -c       → <name>.indels.tsv
  │ Step 3  -a bp segment centred on the indel → Primer3 (one batch run)
  ▼         rank -d pair; 3' G/C in last 5 nt           → <name>.primers.tsv
  │ Step 4  mfeprimer index (each genome, once)
  ▼         mfeprimer, 50 pairs × all genomes per run   → <name>/mfeprimer/*.mfe.json
  │ Step 5  criteria (below)                            → <name>.all_candidates.tsv
  ▼                                                       <name>.markers.tsv
                                                          <name>.markers_all_genomes.tsv
```

Each step is skipped if its output already exists (resumable); `--force` redoes all steps.
各段階は出力が既にあれば省略する（途中から再開できる）。`--force` で全段階をやり直す。

## 3. Criteria in Step 5 / 段階5の判定

Checked in this order; the first reason that applies is written to `STATUS`.
上から順に調べ、最初に当てはまった理由を `STATUS` に書く。

| STATUS | Meaning | 意味 |
|---|---|---|
| `no_primer_pair` / `primer3_error` | Primer3 gave no pair | Primer3 が対を出さなかった |
| `no_GC_in_3prime_5nt` | No G/C in the five 3'-terminal nucleotides | 3' 末端5塩基に G/C がない |
| `indel_too_long_for_template` | Indel too long for the -a segment | インデルが切り出し区間に対して長すぎる |
| `too_close_to_sequence_end` | Segment runs off the sequence end | 区間が配列の端からはみ出す |
| `hairpin_or_dimer` | Hairpin or primer dimer predicted | ヘアピンかダイマーがある |
| `not_single_amplicon` | Not exactly one amplicon in the reference, or ≥ 2 in another genome | リファレンスで増幅が1か所でない、または他のゲノムで2か所以上 |
| `reference_size_mismatch` | Reference amplicon differs from the Primer3 design | リファレンスでの増幅長が設計値と違う |
| `size_differs_within_allele` | Genomes with the same allele differ by > -b bp | 同じアレルのゲノム間で増幅長の差が -b を超える |
| `PASS` | Candidate marker | 候補マーカー |

A genome without an amplicon is allowed (allele `-`); markers amplified in every genome
have `AMPLIFIED_IN_ALL = yes`. Allele: A (insertion) or B (deletion), whichever predicted
size is nearer to the amplicon size.
増幅のないゲノムは許し、アレルを `-` とする。全ゲノムで増幅するものは `AMPLIFIED_IN_ALL = yes`。
アレルは、予測長 A（挿入）と B（欠失）のうち増幅長に近いほう。

## 4. Main variables / 主な変数

| Variable | Meaning | 意味 |
|---|---|---|
| `a` | Parsed options (argparse.Namespace) | コマンドラインのオプション |
| `genomes` | FASTA paths; `genomes[0]` is the reference | ゲノムのパス（先頭がリファレンス） |
| `indels` | Rows of `<name>.indels.tsv` | 選んだインデルの一覧 |
| `designed` | Rows of `<name>.primers.tsv` | 設計したプライマーの一覧 |
| `evals` | `{SV_ID: (hairpins, dimers, {genome: [(chrom, size, primers)]})}` | MFEprimer の結果 |
| `s0, e0, span` | Indel start/end in the reference (0-based) and its length there | リファレンス上のインデルの開始・終了と長さ |
| `ts, te` | Segment given to Primer3 (0-based, half-open) | Primer3 に渡す区間 |
| `tgt_s, tgt_l` | Primer3 SEQUENCE_TARGET (indel + margins) | Primer3 の目標領域（インデル＋余白） |
| `PRED_A, PRED_B` | Predicted sizes of the insertion and deletion alleles | 挿入・欠失アレルの予測増幅長 |
| `n_amp, sizes, alle` | Per genome: number of amplicons, size, allele | ゲノムごとの増幅数・増幅長・アレル |

Options are listed in `README.md` and by `python3 linda.py -h`; they are also explained in
the comments at the top of `linda/cli.py`.
オプションの一覧は `README.md` と `python3 linda.py -h` にあり、`linda/cli.py` の冒頭にも説明がある。

## 5. Output columns / 出力の列

| Column | Meaning | 意味 |
|---|---|---|
| `SV_ID, CHROM, POS` | Sniffles ID and position (1-based) | Sniffles の ID と位置 |
| `SVTYPE, SVLEN` | INS/DEL and length (bp) | 挿入・欠失と長さ |
| `SUPPORT, DEPTH, DR, DV, GT` | Supporting reads, depth (DR+DV), reference/variant reads, genotype | 支持リード、深さ、参照型・変異型リード、遺伝子型 |
| `REF_ALLELE` | `longer` (DEL) or `shorter` (INS) in the reference | リファレンスが長いか短いか |
| `F_PRIMER, R_PRIMER, F_START, R_END, F_TM, R_TM` | Primers, positions in the reference, Tm | プライマー、位置、Tm |
| `REF_AMPLICON, PRED_A, PRED_B` | Reference amplicon and predicted allele sizes | リファレンスでの増幅長と予測アレル長 |
| `<genome>:N_AMP, :SIZE, :ALLELE` | Amplicons, size and allele in each genome | ゲノムごとの増幅数・増幅長・アレル |
| `N_GENOMES_A, _B, _ABSENT, AMPLIFIED_IN_ALL` | Genome counts per allele, without amplicon; all amplified | アレルごとのゲノム数、増幅なしの数、全ゲノムで増幅したか |
| `STATUS` | Result of the criteria (section 3) | 判定（3章） |
