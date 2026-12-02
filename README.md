# LINDA (Large INDel Analyzer)

[![DOI](https://zenodo.org/badge/github/1203408879.svg)](https://doi.org/10.5281/zenodo.24734325)

LINDA designs PCR primer pairs for **large insertion/deletion (indel) markers** from high-fidelity long reads
(e.g., PacBio HiFi). It maps the reads to a reference genome, calls indels of a chosen size range, designs a
primer pair flanking each indel, and keeps only primer pairs that are predicted to amplify **exactly one locus in
the reference genome and at most one locus in each evaluation genome**. The resulting markers can be genotyped by PCR and agarose gel electrophoresis alone.

LINDA was developed for cultivar identification in citrus (pummelo, *Citrus maxima*) and can be applied to any
diploid organism for which a reference genome and long reads are available.

## Workflow

| Step | Program | What is done |
|---|---|---|
| 1. Mapping | minimap2, SAMtools | reads are mapped (`-x map-hifi`); only primary alignments with MAPQ ≥ `-q` and without supplementary/split alignments are kept, so that primers are not designed in repeats |
| 2. Indel detection | Sniffles2 | insertions and deletions of `-s`–`-l` bp at loci covered by ≥ `-c` reads (FILTER = PASS) are selected; `--ref-longer-only` keeps only indels at which the reference carries the longer allele |
| 3. Primer design | Primer3 | a reference segment of `-a` bp centred on each indel is given to Primer3; the pair of rank `-d` is adopted if each primer has a G or C within its five 3′-terminal nucleotides |
| 4. Evaluation | MFEprimer 3 | each pair is checked against the reference and the evaluation genomes (`-e`): no hairpin or primer dimer, exactly one amplicon in the reference and at most one in every other genome (a genome without an amplicon is shown as `-`); each genome is assigned to the longer (A) or shorter (B) allele from its predicted amplicon size, and pairs are rejected if genomes with the same allele differ by > `-b` bp. Markers amplified once in every genome are also written to a separate file (strict set) |

## Installation

Linux or macOS. Using conda (recommended):

```bash
git clone https://github.com/li3083200/LINDA.git
cd LINDA
conda env create -f environment.yml
conda activate linda
./install_mfeprimer.sh            # downloads MFEprimer 3.2.7 into ./bin
export PATH="$(pwd)/bin:$PATH"
python3 linda.py --version
```

Optionally, `pip install .` installs the `linda` command.

Required programs (versions used for testing): Python 3.11, minimap2 2.26/2.31, SAMtools ≥ 1.12 (1.19/1.25),
Sniffles 2.6.3, Primer3 2.6.1, MFEprimer 3.2.7. No additional Python package is needed.

Notes
- **Sniffles 2.6.3 is pinned.** Sniffles 2.8.1 returned no calls on the test data, and Sniffles 2.3 fails on
  Python ≥ 3.12; LINDA stops with an error message if the VCF contains no record.
- **macOS (Apple Silicon or Intel):** the conda environment is created natively. MFEprimer is distributed only as an
  Intel binary, which runs on Apple Silicon through Rosetta 2 (`softwareupdate --install-rosetta` if needed).

## Quick test

```bash
bash test/run_test.sh
```

This runs LINDA on the small simulated dataset in `test/data/` (a 600-kb diploid genome with 30 known indels and
HiFi-like reads; see `test/data/README.md`) and checks the markers against the simulated indels (about 30 s).
The expected output is in `test/expected/` (25 markers; 22 in the strict set). `bash test/run_test.sh --new` simulates a new dataset.

## Usage

```bash
python3 linda.py -g reference.fa -r hifi_reads.fastq.gz \
    -e genome2.fa genome3.fa -o out_dir -k sample1 -t 16
```

- `-g` reference genome used for mapping (it is always also used as the first evaluation genome)
- `-r` long reads (FASTQ/FASTA, gzip allowed; several files allowed)
- `-e` other genomes for primer evaluation (e.g., assemblies of the sequenced cultivar and of other cultivars)

An existing BAM (`--bam`) or Sniffles2 VCF (`--vcf`) can be given instead of reads. Finished steps are skipped
when the command is rerun with the same output directory (`--force` to redo).

### Main options

| Option | Default | Description |
|---|---|---|
| `-x/--preset` | map-hifi | minimap2 preset |
| `-q/--min-mapq` | 60 | minimum mapping quality |
| `-s/--min-len`, `-l/--max-len` | 150, 350 | indel length range (bp) |
| `-c/--min-depth` | 5 | minimum read depth at the indel (reference- plus variant-supporting reads) |
| `--min-support` | 0 | minimum number of variant-supporting reads (in addition to Sniffles' own threshold) |
| `--ref-longer-only` | off | only indels at which the reference carries the longer allele |
| `-a/--template-len` | 700 | reference segment given to Primer3 (bp) |
| `--margin` | 10 | minimum distance between a primer and the indel (bp) |
| `-n/--primer-len` | 20-30 | primer length (nt): `N`, `MIN-MAX`, or a list `N1,N2,...` (equal-length forward and reverse primers; Primer3 is run for each length and the first length that gives a pair passing the 3′ G/C check is adopted) |
| `-d/--primer-rank` | 1 | rank (1–5) of the Primer3 pair adopted |
| `--no-gc-clamp` | – | do not require G/C in the five 3′-terminal nucleotides |
| `-b/--max-size-diff` | 3 | maximum amplicon size difference among genomes with the same allele (bp) |
| `--mfe-kvalue`, `--mfe-mismatch`, `--mfe-tm`, `--mfe-max-size` | 9, 0, 30, 5000 | MFEprimer `-k`, `--misMatch`, `-t`, `-S` |

Run `python3 linda.py -h` for all options.

What each file, step, variable and output column means is explained in English and Japanese in
[docs/PROGRAM_GUIDE.md](docs/PROGRAM_GUIDE.md) and in the comments of the source code
（各ファイル・段階・変数・出力列の説明は、英日併記で docs/PROGRAM_GUIDE.md とソースコードの注釈にある）.

## Output

| File | Content |
|---|---|
| `<name>.markers.tsv` | candidate markers that passed all filters (columns `N_GENOMES_ABSENT` and `AMPLIFIED_IN_ALL` show whether every genome is predicted to amplify) |
| `<name>.markers_all_genomes.tsv` | strict set: markers predicted to amplify exactly once in every evaluation genome |
| `<name>.all_candidates.tsv` | every selected indel with its primer pair, MFEprimer results and `STATUS` (reason for rejection) |
| `<name>.indels.tsv` | indels selected from the VCF |
| `<name>.summary.json` | program versions, parameters, counts per status and run time (JSON) |
| `<YYYYMMDD_HHMMSS>_run_info.log` | human-readable record (one file per run, named by the start time) of the run: program information (version, authors), status (COMPLETED/FAILED and the error), start/end time, computer (OS, CPUs, memory, Python, conda environment), versions and paths of all programs, parameters, input files (size, date), result counts, output files and version history |
| `<name>.sorted.bam`, `<name>.sniffles.vcf` | intermediate files |
| `<name>.log` | log |

Columns of `markers.tsv`: Sniffles2 fields (`SV_ID`, `CHROM`, `POS`, `SVTYPE`, `SVLEN`, `FILTER`, `SUPPORT`, `DEPTH`,
`GT`, `DR`, `DV`); `REF_ALLELE` (whether the reference carries the longer or shorter allele); primers and their
positions (`F_PRIMER`, `R_PRIMER`, `F_START`, `R_END`, 1-based), Tm; `REF_AMPLICON`, the predicted sizes of the
longer (`PRED_A`) and shorter (`PRED_B`) alleles; for each evaluation genome the predicted amplicon size and allele
(`<genome>:SIZE`, `<genome>:ALLELE`); and the number of genomes with each allele.

**Choosing markers for PCR.** Markers whose alleles differ among the evaluation genomes (`N_GENOMES_A` and
`N_GENOMES_B` both > 0) are polymorphic among those genomes. In our evaluation, candidates at which the
reference carries the longer allele (deletions in the reads) were more often successful than the reverse.
A size difference of ≥ 100 bp is easy to resolve on a 2% agarose gel.

## Citation

Netsu, T., T. Watanabe, T. Horiike, K. Shirasawa, S. Isobe, T. Shimada and H. Fujii. LINDA (Large INDel Analyzer):
a program for designing PCR-based large insertion/deletion markers from high-fidelity long reads.
*The Horticulture Journal* (in preparation). Software: LINDA v1.0.0, Zenodo, https://doi.org/10.5281/zenodo.24734326 (all versions: https://doi.org/10.5281/zenodo.24734325).

Please also cite minimap2, SAMtools, Sniffles2, Primer3 and MFEprimer.

## History

Run `python3 linda.py --version` to show the program information and version history.

LINDA was written by Tatsumi Netsu at Shizuoka University in 2022 (development versions 0.1 and 0.2) and
revised until 2026. Version 1.0.0 reimplements the algorithm as a Python package; the last original scripts are
kept in `legacy/`. See `CHANGELOG.md`.

## Authors

Tatsumi NETSU and Hiroshi FUJII, Shizuoka University, Japan. Contact: linda.20250603@gmail.com

## License

MIT License (see `LICENSE`).

---

## 日本語の簡単な説明

LINDAは、PacBio HiFiなどの高精度ロングリードから、100 bpを超える大きな挿入・欠失（インデル）を検出し、
PCRとアガロースゲル電気泳動だけで判定できるマーカーのプライマー対を設計するプログラムです。

1. `conda env create -f environment.yml` と `./install_mfeprimer.sh` で必要なプログラムを入れる
2. `bash test/run_test.sh` で動作確認
3. `python3 linda.py -g リファレンス.fa -r リード.fastq.gz -e 評価用ゲノム.fa ... -o 出力フォルダ -t スレッド数`

結果は `出力フォルダ/linda.markers.tsv` に出ます。不採用になった候補とその理由は `linda.all_candidates.tsv` の
`STATUS` 列で確認できます。
