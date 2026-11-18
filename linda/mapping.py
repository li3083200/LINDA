"""Step 1: map long reads and keep uniquely mapped alignments.

段階1：ロングリードをリファレンスにマッピングし、1か所にだけ確実に貼り付いたアラインメントを残す。

  minimap2 (-x map-hifi, no secondary alignments / 二次アラインメントなし)
    | samtools view : MAPQ >= -q (default 60) / マッピング品質 -q 以上（既定 60）
                      -F 0x904 : remove unmapped (0x4), secondary (0x100) and supplementary (0x800)
                                 未マップ・二次・補助アラインメントを除く
                      -e '![SA]': remove reads split across several locations (SA tag; samtools >= 1.12)
                                 複数の場所に分割して貼り付いたリード（SA タグ）を除く
    | samtools sort -> <name>.sorted.bam, then samtools index (.bai)

Purpose: primers must be designed in unique regions, so repetitive or ambiguous
alignments are excluded before variant calling.
目的：プライマーは重複のない領域に置く必要があるため、反復配列などのあいまいな
アラインメントを変異検出の前に除く。
"""
import os
from .util import log, run, done


def map_reads(a, out):
    """Map reads and return the path of the sorted, indexed BAM (skipped if it already exists).

    リードをマッピングし、並べ替えて索引を付けた BAM のパスを返す（既にあれば省略）。

    a   : parsed command-line options (argparse.Namespace); uses a.reads, a.reference,
          a.preset (-x), a.min_mapq (-q), a.threads (-t), a.name (-k), a.force
          コマンドラインのオプション
    out : output directory / 出力先
    """
    bam = os.path.join(out, f"{a.name}.sorted.bam")           # output BAM / 出力 BAM
    if done(bam + ".bai", a.force):
        log.info("map: %s exists, skipped", bam)
        return bam
    log.info("map: minimap2 (-x %s) -> samtools (MAPQ >= %d, primary, no supplementary/SA)", a.preset, a.min_mapq)
    reads = " ".join(f"'{r}'" for r in a.reads)               # read files, quoted / リードファイル（引用符付き）
    # -F 0x904: drop unmapped, secondary and supplementary alignments;
    # -e '![SA]': drop reads split across several locations (requires samtools >= 1.12)
    # -F 0x904：未マップ・二次・補助アラインメントを除く。-e '![SA]'：分割して貼り付いたリードを除く
    mlog = os.path.join(out, f"{a.name}.minimap2.log")        # minimap2 messages / minimap2 のメッセージ
    run(f"minimap2 -t {a.threads} -ax {a.preset} --secondary=no '{a.reference}' {reads} 2> '{mlog}' "
        f"| samtools view -u -q {a.min_mapq} -F 0x904 -e '![SA]' - "
        f"| samtools sort -@ {max(1, a.threads - 1)} -m 1G -o '{bam}' -")
    run(f"samtools index '{bam}'")
    return bam
