"""Write <outdir>/<YYYYMMDD_HHMMSS>_run_info.log: a plain-text record of one LINDA run
(program information, computer, software versions, command, parameters,
input and output files, result and run time). Works on Linux and macOS.

実行1回分の記録 <outdir>/<日時>_run_info.log を書く（プログラム情報、計算機、ソフトウェアの版、
コマンド、全パラメーター、入出力ファイル、結果、実行時間）。Linux と macOS で動く。
The file is written even when the run fails (status FAILED and the error message).
実行が失敗しても書く（状態 FAILED とエラーの内容）。研究ノートに添付できる形式。
"""
import datetime, getpass, os, platform, shutil, sys
from . import __version__, __date__, about, HISTORY

# external programs and the commands that print their versions / 外部プログラムと版を表示するコマンド
TOOLS = [("minimap2", "minimap2 --version"), ("samtools", "samtools --version"),
         ("sniffles", "sniffles --version"), ("primer3_core", "primer3_core --about"),
         ("mfeprimer", "mfeprimer version")]


def _mem_gb():
    """Physical memory in GB ('?' if unknown). / 物理メモリ（GB）。"""
    try:
        return round(os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 1024 ** 3, 1)
    except (ValueError, OSError, AttributeError):
        return "?"


def _file_line(path):
    """'absolute path (size, modification time)' of a file. / ファイルの絶対パス、サイズ、更新日時。"""
    try:
        st = os.stat(path)
        mt = datetime.datetime.fromtimestamp(st.st_mtime).strftime("%Y-%m-%d %H:%M")
        return f"{os.path.abspath(path)}  ({st.st_size:,} bytes, modified {mt})"
    except OSError:
        return f"{path}  (not found)"


def write(path, a, start, end, status, versions, summary=None, error=None):
    """Write the run record. / 実行記録を書く。

    path     : output file / 出力ファイル
    a        : options / オプション
    start, end : start and end time (datetime) / 開始・終了時刻
    status   : COMPLETED or FAILED / 状態
    versions : {program: version} / 各プログラムの版
    summary  : contents of summary.json (None if the run failed early) / 結果の要約
    error    : error message, if any / エラーの内容
    """
    from .util import tool_version
    el = (end - start).total_seconds()
    L = ["=" * 78, about(), "=" * 78, ""]
    L += ["[Run]",
          f"Status       : {status}",
          f"Started      : {start:%Y-%m-%d %H:%M:%S}",
          f"Finished     : {end:%Y-%m-%d %H:%M:%S}",
          f"Elapsed      : {el:.1f} s ({el / 60:.1f} min)",
          f"Command      : {' '.join(sys.argv)}",
          f"Working dir  : {os.getcwd()}",
          f"Output dir   : {os.path.abspath(a.outdir)}", ""]
    if error:
        L += ["[Error]", str(error), ""]
    L += ["[Computer]",
          f"User@host    : {getpass.getuser()}@{platform.node()}",
          f"OS           : {platform.system()} {platform.release()} ({platform.platform()})",
          f"Machine      : {platform.machine()}, {os.cpu_count()} CPUs, {_mem_gb()} GB memory",
          f"Python       : {sys.version.split()[0]} ({sys.executable})",
          f"Conda env    : {os.environ.get('CONDA_DEFAULT_ENV', '-')}", ""]
    L += ["[Software]", f"LINDA        : {__version__} ({__date__})  {os.path.dirname(os.path.abspath(__file__))}"]
    for name, cmd in TOOLS:
        p = shutil.which(name)
        v = versions.get(name.replace("_core", ""), None) or (tool_version(cmd) if p else "not found")
        L.append(f"{name:13s}: {v}  {p or ''}")
    L += ["", "[Parameters]"]
    for k, v in vars(a).items():
        L.append(f"{k:18s}= {v}")
    L += ["", "[Input files]", f"reference    : {_file_line(a.reference)}"]
    for r in (a.reads or []):
        L.append(f"reads        : {_file_line(r)}")
    if a.bam:
        L.append(f"bam          : {_file_line(a.bam)}")
    if a.vcf:
        L.append(f"vcf          : {_file_line(a.vcf)}")
    for g in a.eval_genomes:
        L.append(f"eval genome  : {_file_line(g)}")
    if summary:
        L += ["", "[Result]",
              f"SV records in VCF        : {summary['n_sv_records']}",
              f"Indels selected          : {summary['n_indels_selected']}"]
        for k, v in sorted(summary["status_counts"].items(), key=lambda x: -x[1]):
            L.append(f"  {k:24s}: {v}")
        L.append(f"Candidate markers (PASS) : {summary['n_markers']}")
        L.append(f"  amplified in all genomes (strict): {summary.get('n_markers_amplified_in_all_genomes', '-')}")
    L += ["", "[Output files]"]
    if os.path.isdir(a.outdir):
        for fn in sorted(os.listdir(a.outdir)):
            fp = os.path.join(a.outdir, fn)
            if os.path.isfile(fp) and fn != os.path.basename(path):
                L.append(f"{fn:40s} {os.path.getsize(fp):>15,} bytes")
    L += ["", "[Version history]"]
    for v, d, who, txt in HISTORY:
        L.append(f"{v:7s} {d:10s} {who}: {txt}")
    L.append("")
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(L))
