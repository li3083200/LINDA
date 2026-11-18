"""Step 2: call structural variants with Sniffles2 and select large indels.

段階2：Sniffles2 で構造変異（SV）を検出し、マーカーにする大きな挿入・欠失（インデル）を選ぶ。

Selection criteria (all must hold) / 選抜の条件（すべてを満たすもの）:
  - SVTYPE is INS or DEL (only DEL with --ref-longer-only)
    SV の型が挿入か欠失（--ref-longer-only のときは欠失だけ）
  - FILTER is PASS (unless --include-nonpass) / Sniffles の FILTER が PASS
  - -s <= |SVLEN| <= -l (bp) / 長さが -s 以上 -l 以下
  - read depth DR+DV >= -c, and SUPPORT >= --min-support
    リードの深さ（参照型リード DR ＋ 変異型リード DV）が -c 以上、変異を支持するリード数が --min-support 以上

"DEL" means the reads lack a segment present in the reference, i.e. the reference
carries the longer allele; "INS" means the reference carries the shorter allele.
「DEL」はリードにリファレンスの一部が無い（リファレンス側が長い）、「INS」はリファレンス側が短いことを表す。
"""
import csv, os
from .util import log, run, done

# Columns of <name>.indels.tsv / <name>.indels.tsv の列
#   SV_ID      : Sniffles ID / Sniffles の ID
#   CHROM, POS : position in the reference (1-based) / リファレンス上の位置（1 始まり）
#   SVTYPE     : INS or DEL / 挿入か欠失
#   SVLEN      : indel length (bp, absolute value) / インデル長（bp、絶対値）
#   FILTER     : Sniffles FILTER
#   SUPPORT    : reads supporting the variant / 変異を支持するリード数
#   DEPTH      : DR + DV (read depth at the locus) / その座位のリードの深さ
#   GT, DR, DV : genotype, reference-supporting and variant-supporting reads (Sniffles FORMAT)
#                遺伝子型、参照型リード数、変異型リード数
#   REF_ALLELE : "longer" (DEL) or "shorter" (INS): which allele the reference carries
#                リファレンスが長いアレルか短いアレルか
COLS = ["SV_ID", "CHROM", "POS", "SVTYPE", "SVLEN", "FILTER", "SUPPORT", "DEPTH", "GT", "DR", "DV", "REF_ALLELE"]


def call_svs(a, out, bam):
    """Run Sniffles2 on the BAM and return the VCF path (skipped if the VCF exists).

    BAM に Sniffles2 をかけ、VCF のパスを返す（VCF が既にあれば省略）。
    The reference is passed (--reference) so that deletion sequences are reported.
    リファレンス配列も渡す（--reference）。
    Stops with an error if Sniffles crashed (Python traceback in its log).
    Sniffles が異常終了した（ログに Traceback がある）場合はエラーで停止する。
    """
    vcf = os.path.join(out, f"{a.name}.sniffles.vcf")
    if done(vcf, a.force):
        log.info("call: %s exists, skipped", vcf)
    else:
        log.info("call: Sniffles2")
        run(f"sniffles --input '{bam}' --vcf '{vcf}' --reference '{a.reference}' "
            f"--threads {a.threads} --allow-overwrite > '{os.path.join(out, a.name + '.sniffles.log')}' 2>&1")
        slog = open(os.path.join(out, a.name + ".sniffles.log"), errors="replace").read()
        if "Traceback" in slog or "Error" in slog.split("\n")[-3:-1]:
            if os.path.exists(vcf):
                os.rename(vcf, vcf + ".failed")       # keep the broken file aside / 壊れた VCF を退避
            raise SystemExit(f"ERROR: Sniffles failed; see {a.name}.sniffles.log "
                             "(Sniffles 2.3 does not run on Python 3.12 or later; use the conda environment in environment.yml)")
    return vcf


def parse_info(s):
    """Parse the VCF INFO field ('K1=V1;K2=V2;FLAG') into a dict. / VCF の INFO 欄を辞書にする。"""
    d = {}
    for kv in s.split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1); d[k] = v
        else:
            d[kv] = True                              # flag without a value / 値のない旗
    return d


def select_indels(a, out, vcf):
    """Keep insertions/deletions within the size range and with enough support.

    長さの範囲と支持リード数の条件を満たす挿入・欠失を選び、<name>.indels.tsv に書く。

    Returns (rows, n_all) / 戻り値：
      rows  : list of dicts, one per selected indel (columns = COLS) / 選んだインデルの一覧
      n_all : number of SV records in the VCF / VCF の SV の総数
    """
    tsv = os.path.join(out, f"{a.name}.indels.tsv")
    n_all = n_keep = 0                                # all SV records / kept indels / SV 総数と採用数
    rows = []
    with open(vcf) as f:
        for line in f:
            if line.startswith("#"):                  # header / ヘッダー行
                continue
            c = line.rstrip("\n").split("\t")         # VCF columns: CHROM POS ID REF ALT QUAL FILTER INFO FORMAT SAMPLE
            n_all += 1
            info = parse_info(c[7])
            svtype = info.get("SVTYPE", "")
            if svtype not in ("INS", "DEL"):          # INV, DUP, BND etc. are not used / 逆位・重複などは使わない
                continue
            if a.ref_longer_only and svtype != "DEL":
                continue
            if not a.include_nonpass and c[6] not in ("PASS", "."):
                continue
            try:
                svlen = abs(int(info.get("SVLEN", "0")))
            except ValueError:
                continue
            if not (a.min_len <= svlen <= a.max_len):
                continue
            # FORMAT fields of the (single) sample, e.g. {'GT': '1/1', 'DR': '0', 'DV': '9'}
            # 試料の FORMAT 欄（GT：遺伝子型、DR：参照型リード数、DV：変異型リード数）
            fmt = dict(zip(c[8].split(":"), c[9].split(":"))) if len(c) > 9 else {}
            support = int(info.get("SUPPORT", fmt.get("DV", 0)) or 0)
            try:   # read depth at the locus = reference-supporting (DR) + variant-supporting (DV) reads
                   # 座位のリードの深さ ＝ 参照型（DR）＋ 変異型（DV）
                depth = int(fmt.get("DR", 0) or 0) + int(fmt.get("DV", 0) or 0)
            except ValueError:
                depth = support
            if depth < a.min_depth or support < a.min_support:
                continue
            n_keep += 1
            rows.append({"SV_ID": c[2], "CHROM": c[0], "POS": int(c[1]), "SVTYPE": svtype, "SVLEN": svlen,
                         "FILTER": c[6], "SUPPORT": support, "DEPTH": depth, "GT": fmt.get("GT", ""), "DR": fmt.get("DR", ""),
                         "DV": fmt.get("DV", ""), "REF_ALLELE": "longer" if svtype == "DEL" else "shorter"})
    if n_all == 0:
        raise SystemExit(f"ERROR: the VCF {vcf} contains no SV records. Check the Sniffles log and the BAM "
                         "(Sniffles 2.6.3 is recommended; Sniffles 2.8 returned no calls in our tests).")
    with open(tsv, "w", newline="") as f:
        w = csv.DictWriter(f, COLS, delimiter="\t"); w.writeheader(); w.writerows(rows)
    log.info("call: %d SV records; %d indels kept (%s, %d-%d bp, read depth >= %d, support >= %d%s)", n_all, n_keep,
             "DEL only" if a.ref_longer_only else "INS+DEL", a.min_len, a.max_len, a.min_depth, a.min_support,
             "" if a.include_nonpass else ", FILTER=PASS")
    return rows, n_all
