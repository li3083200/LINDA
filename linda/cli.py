"""Command-line interface of LINDA."""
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
    t0 = time.time()
    for line in about().splitlines():
        log.info(line)
    log.info("command: %s", " ".join(sys.argv))
    missing = [f for f in [a.reference] + (a.reads or []) + [a.bam, a.vcf] + a.eval_genomes
               if f and not os.path.isfile(f)]
    if missing:
        sys.exit("ERROR: input file(s) not found: " + ", ".join(missing))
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
    state["versions"] = versions
    for k, v in versions.items():
        log.info("version %s: %s", k, v)
    genomes = [os.path.abspath(a.reference)] + [os.path.abspath(g) for g in a.eval_genomes
                                               if os.path.abspath(g) != os.path.abspath(a.reference)]
    names = [os.path.basename(g) for g in genomes]
    if len(set(names)) != len(names):
        sys.exit("ERROR: evaluation genomes must have different file names")
    if a.vcf:
        vcf = a.vcf
    else:
        bam = a.bam or map_reads(a, a.outdir)
        vcf = call_svs(a, a.outdir, bam)
    indels, n_sv = select_indels(a, a.outdir, vcf)
    designed = design_primers(a, a.outdir, indels)
    evals = evaluate(a, a.outdir, designed, genomes)
    counts, n_pass, n_strict, fall, fpass = report(a, a.outdir, indels, designed, evals, genomes)
    el = time.time() - t0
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
