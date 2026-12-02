"""LINDA (Large INDel Analyzer): design PCR primer pairs for large
insertion/deletion markers from high-fidelity long reads.

Program information (shown by `linda --version`, at the start of every run,
and in <outdir>/run_info.log). Update __version__, __date__ and HISTORY
whenever the program is changed.

LINDA：高精度ロングリードから、大きな挿入・欠失（インデル）マーカー用の PCR プライマー対を設計する。
ここにはプログラムの情報を置く（linda --version、実行の冒頭、run_info.log に表示される）。
プログラムを変更したら、__version__、__date__、HISTORY を更新すること。

Package layout / パッケージの構成:
  cli.py      command line; runs Steps 1-5 / コマンドライン、段階1〜5の実行
  mapping.py  Step 1 read mapping / 段階1 マッピング
  svcall.py   Step 2 SV calling and indel selection / 段階2 SV 検出とインデル選抜
  design.py   Step 3 primer design / 段階3 プライマー設計
  evaluate.py Step 4 MFEprimer evaluation / 段階4 MFEprimer による評価
  report.py   Step 5 criteria and result tables / 段階5 判定と結果表
  fasta.py    reading segments of a FASTA file / FASTA の区間の読み出し
  util.py     logging and running commands / ログとコマンド実行
  runinfo.py  run record (run_info.log) / 実行記録
"""

__program__ = "LINDA (Large INDel Analyzer)"   # program name / プログラム名
__version__ = "1.0.0"                        # version / 版
__date__ = "2026-12-02"                      # date of this version: set to the public release date on GitHub / この版の日付（GitHub 公開日にする）
__created__ = "2022"                          # first version written / 最初の版を書いた年
__author__ = "Tatsumi NETSU and Hiroshi FUJII"   # software authors / ソフトウェアの作者
__affiliation__ = "Shizuoka University, Japan"
__email__ = "linda.20250603@gmail.com"       # GitHub-registered address of the maintainer / 連絡先（GitHub に登録したアドレス）
__maintainer__ = "Hiroshi FUJII"
__license__ = "MIT"
__url__ = "https://github.com/li3083200/LINDA"
__doi__ = ""                                  # Zenodo DOI of this version, when issued / この版の Zenodo DOI（発行後に記入）
__citation__ = ("Netsu, T. et al. LINDA (Large INDel Analyzer): a program for designing PCR-based "
                "large insertion/deletion markers from high-fidelity long reads. "
                "The Horticulture Journal (in preparation).")

# Version history (newest first): (version, date, author(s), changes)
# 版の履歴（新しい順）：（版, 日付, 作者, 変更点）
HISTORY = [
    ("1.0.0", "2026-12-02", "T. NETSU, H. FUJII",
     "First public release. Pipeline reimplemented as a Python package following the published "
     "algorithm (read-depth filter -c = DR+DV as in the original); evaluation genomes other than the "
     "reference may lack an amplicon (strict set also reported); --ref-longer-only and primer-length lists "
     "(-n N1,N2,...) added; run_info.log added; "
     "simulated test dataset; Ubuntu and macOS supported."),
    ("legacy", "2026-02-07", "T. NETSU",
     "Last revision of the original scripts (kept in legacy/; not maintained)."),
    ("legacy", "2025-05-10", "T. NETSU", "Revision of the original scripts."),
    ("0.2", "2022-09", "T. NETSU",
     "700-bp template; same-allele amplicon size filter (-b); reference-longer indels selected by hand. "
     "Used for screening rounds R04-R06. Code not preserved."),
    ("0.1", "2022-06", "T. NETSU",
     "First version: 600-bp template; insertions and deletions. Used for rounds R02-R03. Code not preserved."),
]


def about():
    """Multi-line program information. / 複数行のプログラム情報を返す。"""
    lines = [f"{__program__}  version {__version__} ({__date__})",
             f"Authors     : {__author__}",
             f"Affiliation : {__affiliation__}",
             f"Contact     : {__email__}",
             f"First written: {__created__}",
             f"License     : {__license__}",
             f"URL         : {__url__}"]
    if __doi__:
        lines.append(f"DOI         : {__doi__}")
    lines.append(f"Citation    : {__citation__}")
    return "\n".join(lines)
