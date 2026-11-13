"""Step 1: map long reads and keep uniquely mapped alignments."""
import os
from .util import log, run, done


def map_reads(a, out):
    bam = os.path.join(out, f"{a.name}.sorted.bam")
    if done(bam + ".bai", a.force):
        log.info("map: %s exists, skipped", bam)
        return bam
    log.info("map: minimap2 (-x %s) -> samtools (MAPQ >= %d, primary, no supplementary/SA)", a.preset, a.min_mapq)
    reads = " ".join(f"'{r}'" for r in a.reads)
    # -F 0x904: drop unmapped, secondary and supplementary alignments;
    # -e '![SA]': drop reads split across several locations (requires samtools >= 1.12)
    mlog = os.path.join(out, f"{a.name}.minimap2.log")
    run(f"minimap2 -t {a.threads} -ax {a.preset} --secondary=no '{a.reference}' {reads} 2> '{mlog}' "
        f"| samtools view -u -q {a.min_mapq} -F 0x904 -e '![SA]' - "
        f"| samtools sort -@ {max(1, a.threads - 1)} -m 1G -o '{bam}' -")
    run(f"samtools index '{bam}'")
    return bam
