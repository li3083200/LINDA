"""Step 2: call structural variants with Sniffles2 and select large indels."""
import csv, os
from .util import log, run, done

COLS = ["SV_ID", "CHROM", "POS", "SVTYPE", "SVLEN", "FILTER", "SUPPORT", "GT", "DR", "DV", "REF_ALLELE"]


def call_svs(a, out, bam):
    vcf = os.path.join(out, f"{a.name}.sniffles.vcf")
    if done(vcf, a.force):
        log.info("call: %s exists, skipped", vcf)
    else:
        log.info("call: Sniffles2")
        run(f"sniffles --input '{bam}' --vcf '{vcf}' --reference '{a.reference}' "
            f"--threads {a.threads} --allow-overwrite > '{os.path.join(out, a.name + '.sniffles.log')}' 2>&1")
    return vcf


def parse_info(s):
    d = {}
    for kv in s.split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1); d[k] = v
        else:
            d[kv] = True
    return d


def select_indels(a, out, vcf):
    """Keep insertions/deletions within the size range and with enough support."""
    tsv = os.path.join(out, f"{a.name}.indels.tsv")
    n_all = n_keep = 0
    rows = []
    with open(vcf) as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            n_all += 1
            info = parse_info(c[7])
            svtype = info.get("SVTYPE", "")
            if svtype not in ("INS", "DEL"):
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
            fmt = dict(zip(c[8].split(":"), c[9].split(":"))) if len(c) > 9 else {}
            support = int(info.get("SUPPORT", fmt.get("DV", 0)) or 0)
            if support < a.min_support:
                continue
            n_keep += 1
            rows.append({"SV_ID": c[2], "CHROM": c[0], "POS": int(c[1]), "SVTYPE": svtype, "SVLEN": svlen,
                         "FILTER": c[6], "SUPPORT": support, "GT": fmt.get("GT", ""), "DR": fmt.get("DR", ""),
                         "DV": fmt.get("DV", ""), "REF_ALLELE": "longer" if svtype == "DEL" else "shorter"})
    with open(tsv, "w", newline="") as f:
        w = csv.DictWriter(f, COLS, delimiter="\t"); w.writeheader(); w.writerows(rows)
    log.info("call: %d SV records; %d indels kept (%s, %d-%d bp, support >= %d%s)", n_all, n_keep,
             "DEL only" if a.ref_longer_only else "INS+DEL", a.min_len, a.max_len, a.min_support,
             "" if a.include_nonpass else ", FILTER=PASS")
    return rows, n_all
