"""Command-line interface of LINDA: reads the options and runs Steps 1-5 in order.

LINDA のコマンドライン：オプションを読み、段階1〜5を順に実行する。

  Step 1  mapping.py  : map long reads (minimap2) and keep unique alignments (SAMtools)
                        ロングリードのマッピングと、1か所にだけ貼り付いたアラインメントの選抜
  Step 2  svcall.py   : call SVs (Sniffles2) and select large indels
                        構造変異の検出と、大きなインデルの選抜
  Step 3  design.py   : design primer pairs (Primer3) and check the 3' G/C
                        プライマー対の設計と 3' 末端 G/C の確認
  Step 4  evaluate.py : predict amplicons, hairpins and dimers in all genomes (MFEprimer)
                        全ゲノムでの増幅産物・ヘアピン・ダイマーの予測
  Step 5  report.py   : apply the criteria and write the result tables
                        判定と結果表の出力
Run records: <name>.log, <name>.summary.json and <YYYYMMDD_HHMMSS>_run_info.log (runinfo.py).
実行の記録：<name>.log、<name>.summary.json、<日時>_run_info.log。

Option variables (attributes of `a`, argparse.Namespace) / オプションの変数（a の属性）:
  reference (-g)      reference genome FASTA; also the first evaluation genome / リファレンス（評価ゲノムの1番目にもなる）
  reads (-r)          long-read files / ロングリード
  bam, vcf            existing BAM or Sniffles VCF to start from / 途中から始めるための既存の BAM・VCF
  eval_genomes (-e)   additional evaluation genomes / 追加の評価ゲノム
  outdir (-o), name (-k), threads (-t)   output directory, file prefix, threads / 出力先、ファイル名の頭、スレッド数
  preset (-x), min_mapq (-q)             minimap2 preset, minimum MAPQ / minimap2 の設定、最小マッピング品質
  min_len (-s), max_len (-l)             indel length range (bp) / インデル長の範囲
  min_depth (-c)      minimum read depth DR+DV / リードの深さの下限
  min_support         minimum supporting reads / 支持リード数の下限
  ref_longer_only     deletions in the reads only / リファレンス側が長いインデルだけ
  include_nonpass     also use FILTER != PASS / FILTER が PASS 以外も使う
  template_len (-a), margin              segment length and primer-indel distance / 切り出し長、インデルとの距離
  primer_len (-n), primer_rank (-d), gc_clamp   primer length, Primer3 rank, 3' G/C check / プライマー長、順位、3' G/C
  max_size_diff (-b)  same-allele size tolerance (bp) / 同じアレル間の増幅長の許容差
  mfe_kvalue, mfe_mismatch, mfe_tm, mfe_max_size, mfe_batch   MFEprimer settings / MFEprimer の設定
  force, verbose      redo existing steps; show commands / 既存の段階もやり直す、コマンドを表示
"""
import argparse, datetime, json, os, sys, time
from . import __version__, __date__, about
from . import runinfo
from .util import log, setup_logging, need, tool_version
from .mapping import map_reads
from .svcall import call_svs, select_indels
from .design import design_primers
from .evaluate import evaluate
from .report import report


class _About(argparse.Action):
    """-V/--version: print program information and version history without re-wrapping."""
    def __call__(self, parser, namespace, values, option_string=None):
        from . import HISTORY
        print(about())
        print("\nVersion history:")
        for v, d, who, txt in HISTORY:
            print(f"  {v:7s} {d:10s} {who}: {txt}")
        parser.exit()


def build_parser():
    """Define all command-line options (see the module docstring for the variables).

    コマンドラインのオプションを定義する（変数の説明は冒頭を参照）。
    """
    p = argparse.ArgumentParser(
        prog="linda",
        description="LINDA (Large INDel Analyzer) v%s (%s): design PCR primer pairs for large "
                    "insertion/deletion markers from high-fidelity long reads. "
                    "Tatsumi NETSU and Hiroshi FUJII, Shizuoka University." % (__version__, __date__),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    g = p.add_argument_group("input/output")
    g.add_argument("-g", "--reference", required=True, help="reference genome (FASTA) for mapping")
    g.add_argument("-r", "--reads", nargs="+", help="long reads (FASTQ/FASTA, gz allowed); not needed with --bam or --vcf")
    g.add_argument("--bam", help="use an existing sorted, indexed BAM instead of mapping")
    g.add_argument("--vcf", help="use an existing Sniffles2 VCF instead of mapping and calling")
    g.add_argument("-e", "--eval-genomes", nargs="*", default=[],
                   help="additional genomes (FASTA) for primer evaluation; the reference is always used first")
    g.add_argument("-o", "--outdir", required=True, help="output directory")
    g.add_argument("-k", "--name", default="linda", help="prefix of output files")
    g.add_argument("-t", "--threads", type=int, default=4)
    m = p.add_argument_group("mapping")
    m.add_argument("-x", "--preset", default="map-hifi", help="minimap2 preset (map-hifi, map-pb, map-ont)")
    m.add_argument("-q", "--min-mapq", type=int, default=60, help="minimum mapping quality")
    s = p.add_argument_group("indel selection")
    s.add_argument("-s", "--min-len", type=int, default=150, help="minimum indel length (bp)")
    s.add_argument("-l", "--max-len", type=int, default=350, help="maximum indel length (bp)")
    s.add_argument("-c", "--min-depth", type=int, default=5,
                   help="minimum read depth at the indel (reference- plus variant-supporting reads, Sniffles DR+DV)")
    s.add_argument("--min-support", type=int, default=0,
                   help="minimum number of reads supporting the indel (Sniffles SUPPORT), in addition to Sniffles' own threshold")
    s.add_argument("--ref-longer-only", action="store_true",
                   help="use only indels at which the reference carries the longer allele (deletions in the reads)")
    s.add_argument("--include-nonpass", action="store_true", help="also use Sniffles2 calls whose FILTER is not PASS")
    d = p.add_argument_group("primer design")
    d.add_argument("-a", "--template-len", type=int, default=700,
                   help="length of the reference segment, centred on the indel, given to Primer3 (bp)")
    d.add_argument("--margin", type=int, default=10, help="minimum distance between a primer and the indel (bp)")
    d.add_argument("-n", "--primer-len", default="20-30",
                   help="primer length (nt): N, MIN-MAX, or a list N1,N2,... (one Primer3 run per length; "
                        "forward and reverse primers of equal length; the first length giving a pair is adopted)")
    d.add_argument("-d", "--primer-rank", type=int, default=1, choices=range(1, 6), help="rank of the Primer3 pair to adopt")
    d.add_argument("--no-gc-clamp", dest="gc_clamp", action="store_false",
                   help="do not require a G or C within the five 3'-terminal nucleotides of each primer")
    v = p.add_argument_group("primer evaluation (MFEprimer)")
    v.add_argument("-b", "--max-size-diff", type=int, default=3,
                   help="maximum difference in predicted amplicon size among genomes assigned to the same allele (bp)")
    v.add_argument("--mfe-kvalue", type=int, default=9, help="MFEprimer -k")
    v.add_argument("--mfe-mismatch", type=int, default=0, help="MFEprimer --misMatch")
    v.add_argument("--mfe-tm", type=float, default=30, help="MFEprimer -t (Tm cut-off for amplicons)")
    v.add_argument("--mfe-max-size", type=int, default=5000, help="MFEprimer -S (maximum amplicon size considered)")
    v.add_argument("--mfe-batch", type=int, default=50, help="primer pairs per MFEprimer run")
    p.add_argument("--force", action="store_true", help="redo steps whose output files already exist")
    p.add_argument("--verbose", action="store_true")
    p.add_argument("-V", "--version", action=_About, nargs=0, help="show program information and version history, then exit")
    return p


def main(argv=None):
    """Check the options, set up logging, run all steps, and always write run_info.log.

    オプションを確認し、ログを準備して全段階を実行する。成功しても失敗しても run_info.log を書く。
    """
    a = build_parser().parse_args(argv)
    if not (a.reads or a.bam or a.vcf):
        sys.exit("ERROR: give --reads, --bam or --vcf")
    if a.min_len > a.max_len:
        sys.exit("ERROR: --min-len is larger than --max-len")
    try:
        from .design import length_settings
        length_settings(a.primer_len)
    except ValueError:
        sys.exit(f"ERROR: invalid --primer-len '{a.primer_len}' (use N, MIN-MAX or N1,N2,...)")
    os.makedirs(a.outdir, exist_ok=True)
    # log file <outdir>/<name>.log (appended across runs) / ログファイル（実行のたびに追記）
    setup_logging(os.path.join(a.outdir, f"{a.name}.log"), a.verbose)
    start = datetime.datetime.now()
    state = {"versions": {}, "summary": None}
    status, err = "FAILED", None
    try:
        _run(a, state)
        status = "COMPLETED"
    except SystemExit as e:
        err = e.code if e.code not in (None, 0) else None
        status = "COMPLETED" if err is None else "FAILED"
        raise
    except BaseException as e:
        err = f"{type(e).__name__}: {e}"
        raise
    finally:
        info = os.path.join(a.outdir, f"{start:%Y%m%d_%H%M%S}_run_info.log")
        try:
            runinfo.write(info, a, start, datetime.datetime.now(), status, state["versions"], state["summary"], err)
            log.info("run information: %s", info)
        except Exception as e:  # never hide the real error because of the log
            log.warning("could not write %s: %s", info, e)


def _run(a, state):
    """Run Steps 1-5 and write <name>.summary.json.

    段階1〜5を実行し、<name>.summary.json を書く。
    state : dict filled for run_info.log ({'versions': ..., 'summary': ...}) / run_info.log 用の情報
    """
    t0 = time.time()
    for line in about().splitlines():
        log.info(line)
    log.info("command: %s", " ".join(sys.argv))
    missing = [f for f in [a.reference] + (a.reads or []) + [a.bam, a.vcf] + a.eval_genomes
               if f and not os.path.isfile(f)]
    if missing:
        sys.exit("ERROR: input file(s) not found: " + ", ".join(missing))
    # check that the external programs needed for the requested steps are available
    # 実行する段階に必要な外部プログラムがあるか確認する
    need("samtools", "primer3_core", "mfeprimer")
    if not a.vcf:
        need("sniffles")
        if not a.bam:
            need("minimap2")
    versions = {"LINDA": __version__,
                "minimap2": tool_version("minimap2 --version") if not (a.bam or a.vcf) else "not run",
                "samtools": tool_version("samtools --version"),
                "sniffles": tool_version("sniffles --version") if not a.vcf else "not run",
                "primer3": tool_version("primer3_core --about"),
                "mfeprimer": tool_version("mfeprimer version")}
    state["versions"] = versions      # versions of all programs, recorded in the logs / 各プログラムの版（ログに記録）
    for k, v in versions.items():
        log.info("version %s: %s", k, v)
    # genomes: reference first, then the other evaluation genomes (duplicates of the reference removed)
    # genomes：先頭がリファレンス、続いて他の評価ゲノム（リファレンスと同じファイルは除く）
    genomes = [os.path.abspath(a.reference)] + [os.path.abspath(g) for g in a.eval_genomes
                                               if os.path.abspath(g) != os.path.abspath(a.reference)]
    names = [os.path.basename(g) for g in genomes]
    if len(set(names)) != len(names):
        sys.exit("ERROR: evaluation genomes must have different file names")
    # Step 1-2: mapping and SV calling (skipped when --bam or --vcf is given)
    # 段階1〜2：マッピングと SV 検出（--bam か --vcf を指定したときは省略）
    if a.vcf:
        vcf = a.vcf
    else:
        bam = a.bam or map_reads(a, a.outdir)
        vcf = call_svs(a, a.outdir, bam)
    indels, n_sv = select_indels(a, a.outdir, vcf)              # Step 2: indel selection / インデルの選抜
    designed = design_primers(a, a.outdir, indels)              # Step 3: primer design / プライマー設計
    evals = evaluate(a, a.outdir, designed, genomes)            # Step 4: MFEprimer / 増幅の予測
    counts, n_pass, n_strict, fall, fpass = report(a, a.outdir, indels, designed, evals, genomes)  # Step 5 / 判定と出力
    el = time.time() - t0
    # summary.json: program, versions, parameters, counts and run time / プログラム、版、パラメーター、件数、時間
    summary = {"program": {"name": "LINDA", "version": __version__, "date": __date__,
                           "authors": "Tatsumi NETSU and Hiroshi FUJII", "affiliation": "Shizuoka University"},
               "version": versions, "parameters": {k: v for k, v in vars(a).items()},
               "evaluation_genomes": genomes, "n_sv_records": n_sv, "n_indels_selected": len(indels),
               "status_counts": counts, "n_markers": n_pass, "n_markers_amplified_in_all_genomes": n_strict, "elapsed_seconds": round(el, 1)}
    with open(os.path.join(a.outdir, f"{a.name}.summary.json"), "w") as f:
        json.dump(summary, f, indent=2, default=str)
    state["summary"] = summary
    log.info("result: %s", ", ".join(f"{k} {v}" for k, v in sorted(counts.items(), key=lambda x: -x[1])))
    log.info("done: %d candidate markers -> %s; %d of them amplified in all genomes -> %s; "
             "all candidates: %s; %.1f min", n_pass, fpass, n_strict,
             fpass.replace(".markers.tsv", ".markers_all_genomes.tsv"), fall, el / 60)


if __name__ == "__main__":
    main()
