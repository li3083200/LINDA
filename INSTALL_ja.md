# LINDA v1.0.0 インストールと実行の手順（Ubuntu 24／macOS）

## 手順1　LINDAのZIPを用意する
`LINDA_v1.0.0_repo.zip` を使うマシンのホームフォルダーに置く。
（Macの デスクトップ/261111_Cloude引渡_LINDA関連ファイル にもある。Ubuntuには scp やUSBでコピーする）

## 手順2　conda本体があるか確かめる
```bash
conda --version
```
- 版数が出たら手順4へ
- 「command not found」なら手順3へ

## 手順3　conda本体（Miniforge）を入れる
**Ubuntu 24**
```bash
cd ~
wget https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh -b -p ~/miniforge3
~/miniforge3/bin/conda init bash
exec bash
```
**macOS（Apple Silicon）**
```bash
cd ~
curl -L -O https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-MacOSX-arm64.sh
bash Miniforge3-MacOSX-arm64.sh -b -p ~/miniforge3
~/miniforge3/bin/conda init zsh
exec zsh
softwareupdate --install-rosetta --agree-to-license
```
（Intel Macはファイル名を Miniforge3-MacOSX-x86_64.sh に替える。Rosettaは不要）

## 手順4　ZIPを展開する
```bash
mkdir -p ~/tools
unzip ~/LINDA_v1.0.0_repo.zip -d ~/tools
cd ~/tools/LINDA
ls
```
`environment.yml`、`linda.py`、`install_mfeprimer.sh` などが見えればよい。

## 手順5　LINDA用のconda環境を作る
```bash
cd ~/tools/LINDA
conda env create -f environment.yml
conda activate linda
```
（Python 3.11、minimap2、SAMtools、Sniffles 2.6.3、Primer3 が入る。数分かかる）

## 手順6　MFEprimerを入れてPATHを通す
```bash
cd ~/tools/LINDA
./install_mfeprimer.sh
export PATH="$HOME/tools/LINDA/bin:$PATH"
```
次回から自動でPATHが通るように：
- Ubuntu：`echo 'export PATH="$HOME/tools/LINDA/bin:$PATH"' >> ~/.bashrc`
- Mac　：`echo 'export PATH="$HOME/tools/LINDA/bin:$PATH"' >> ~/.zshrc`

## 手順7　動作テスト
```bash
cd ~/tools/LINDA
bash test/run_test.sh
```
最後に `TEST PASSED` と出れば準備完了（30秒程度）。
同梱のテストデータ（`test/data/`、作り込んだ小さなゲノムとHiFi風リード）を使う。正解の出力は `test/expected/`（25マーカー、うち全ゲノムで増幅22）。

## 手順8　入力ファイルを置く
```
~/linda_run/
├── ref/Wanbaiyou_v1.0.chr.fa     マッピング用リファレンス（-g）
├── reads/tosa_hifi.fastq.gz      HiFiリード（-r）
└── eval/                         プライマー評価用ゲノム（-e）
    ├── Tosa_hifiasm.fa
    ├── Satsuma.fa
    └── Clementine.fa
```
- 評価用ゲノムのファイル名は互いに別の名前にする（結果の列名になる）
- FASTAのあるフォルダーには書き込み権限が必要（索引ファイルが作られる）

## 手順9　実行する
```bash
conda activate linda
cd ~/linda_run
python3 ~/tools/LINDA/linda.py \
  -g ref/Wanbaiyou_v1.0.chr.fa \
  -r reads/tosa_hifi.fastq.gz \
  -e eval/Tosa_hifiasm.fa eval/Satsuma.fa eval/Clementine.fa \
  -o out_tosa -k tosa -t 16 \
  -s 150 -l 350 --ref-longer-only
```
- `--ref-longer-only`：リファレンス側が長いインデルだけ使う（論文のv0.2と同じ条件）
- 途中で止まったら同じコマンドで再開。全部やり直すときは `--force`
- 全オプション：`python3 ~/tools/LINDA/linda.py -h`

## 手順10　結果を見る
```
out_tosa/
├── tosa.markers.tsv         合格したマーカー候補（ブンタン以外などで増幅なし「-」も含む）
├── tosa.markers_all_genomes.tsv  そのうち、全評価ゲノムで1か所増幅するもの（厳しい基準）
├── tosa.all_candidates.tsv  全候補と不採用の理由（STATUS列）
├── tosa.indels.tsv          選んだインデル
├── tosa.summary.json        プログラムの版・条件・件数・実行時間（JSON）
├── 20261117_140741_run_info.log  実行記録（実行開始時刻の名前で毎回1つ）（作者・版、成功/失敗、時刻、計算機、各ソフトの版、条件、入出力、結果）
├── tosa.log                 実行ログ
├── tosa.sorted.bam(.bai)    マッピング結果
├── tosa.sniffles.vcf        Snifflesの結果
├── tosa.primer3.in/.out     Primer3の入出力
└── mfeprimer/               MFEprimerの入出力
```
STATUS：PASS（合格）、not_single_amplicon（リファレンスで1か所でない、またはどれかのゲノムで2か所以上）、hairpin_or_dimer、
no_GC_in_3prime_5nt（3′末端5塩基にG/Cがない）、size_differs_within_allele（同じアレルのゲノム間で3 bp超の差）、
indel_too_long_for_template（700 bpにプライマーが置けない）

## プログラムの中身の説明

各ファイル・各段階の処理、変数、出力の列の意味は `docs/PROGRAM_GUIDE.md`（英日併記）にまとめてある。ソースコード（`linda/` の各ファイル）にも英語と日本語の注釈がある。

## プログラムの情報
`python3 ~/tools/LINDA/linda.py --version` で、作者・版・日付・連絡先・版の履歴が表示される。

## うまくいかないとき
- 手順5で止まる（古いAnaconda／Miniconda）：`conda update -n base conda` のあと再実行。だめならMiniforgeを入れる
- `unzip` や `wget` がない（Ubuntu）：`sudo apt install unzip wget`
- `conda activate` で conda init を求められる：手順3の `conda init` を実行してターミナルを開き直す
- 「VCF contains no SV records」で止まる：Snifflesが2.6.3か確認（`sniffles --version`）
