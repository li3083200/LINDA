"""Step 3: design a primer pair flanking each indel with Primer3."""
import csv, os
from .fasta import Fasta
from .util import log, run, done

COLS = ["SV_ID", "TEMPLATE_START", "TEMPLATE_END", "F_PRIMER", "R_PRIMER", "F_START", "R_END",
        "F_TM", "R_TM", "REF_AMPLICON", "PRED_A", "PRED_B", "DESIGN_STATUS"]


def parse_lengths(s):
    v = [int(x) for x in str(s).replace(",", "-").split("-") if x.strip()]
    if len(v) == 1:
        return v[0], v[0], v[0]
    lo, hi = min(v), max(v)
    return lo, (lo + hi) // 2, hi


def gc_clamp_ok(p, n=5):
    return any(b in "GC" for b in p[-n:].upper())


def design_primers(a, out, indels):
    tsv = os.path.join(out, f"{a.name}.primers.tsv")
    p3in = os.path.join(out, f"{a.name}.primer3.in")
    p3out = os.path.join(out, f"{a.name}.primer3.out")
    pmin, popt, pmax = parse_lengths(a.primer_len)
    fa = Fasta(a.reference)
    half = a.template_len // 2
    meta, rows = {}, []
    with open(p3in, "w") as f:
        for r in indels:
            s0 = r["POS"] - 1                                   # 0-based start of the indel
            e0 = s0 + (r["SVLEN"] if r["SVTYPE"] == "DEL" else 0)  # 0-based end (exclusive)
            span = e0 - s0
            if span + 2 * a.margin + 2 * pmax > a.template_len:
                rows.append({"SV_ID": r["SV_ID"], "DESIGN_STATUS": "indel_too_long_for_template"}); continue
            centre = (s0 + e0) // 2
            ts, te = centre - half, centre - half + a.template_len
            clen = fa.length(r["CHROM"])
            if ts < 0 or te > clen:
                rows.append({"SV_ID": r["SV_ID"], "DESIGN_STATUS": "too_close_to_sequence_end"}); continue
            tmpl = fa.fetch(r["CHROM"], ts, te)
            tgt_s = s0 - a.margin - ts
            tgt_l = span + 2 * a.margin if span > 0 else 2 * a.margin
            pmin_size = tgt_l + 2 * pmin
            meta[r["SV_ID"]] = (ts, te, r)
            f.write(f"SEQUENCE_ID={r['SV_ID']}\nSEQUENCE_TEMPLATE={tmpl}\nSEQUENCE_TARGET={tgt_s},{tgt_l}\n"
                    f"PRIMER_TASK=generic\nPRIMER_PICK_LEFT_PRIMER=1\nPRIMER_PICK_INTERNAL_OLIGO=0\n"
                    f"PRIMER_PICK_RIGHT_PRIMER=1\nPRIMER_MIN_SIZE={pmin}\nPRIMER_OPT_SIZE={popt}\n"
                    f"PRIMER_MAX_SIZE={pmax}\nPRIMER_PRODUCT_SIZE_RANGE={pmin_size}-{a.template_len}\n"
                    f"PRIMER_NUM_RETURN={max(5, a.primer_rank)}\nPRIMER_EXPLAIN_FLAG=1\n=\n")
    if True:  # Primer3 is fast; always rerun so that changed options take effect
        log.info("design: Primer3 on %d templates (%d bp, primers %d-%d nt)", len(meta), a.template_len, pmin, pmax)
        run(f"primer3_core --output='{p3out}' '{p3in}'")
    k = a.primer_rank - 1
    rec = {}
    with open(p3out) as f:
        for line in f:
            line = line.rstrip("\n")
            if line == "=":
                sid = rec.get("SEQUENCE_ID")
                if sid in meta:
                    rows.append(_pair(rec, k, meta[sid], a))
                rec = {}
            elif "=" in line:
                key, v = line.split("=", 1); rec[key] = v
    ok = sum(1 for r in rows if r["DESIGN_STATUS"] == "ok")
    with open(tsv, "w", newline="") as f:
        w = csv.DictWriter(f, COLS, delimiter="\t", extrasaction="ignore"); w.writeheader(); w.writerows(rows)
    log.info("design: %d of %d indels have a primer pair (rank %d) passing the 3' GC check",
             ok, len(indels), a.primer_rank)
    return rows


def _pair(rec, k, m, a):
    ts, te, r = m
    out = {"SV_ID": r["SV_ID"], "TEMPLATE_START": ts + 1, "TEMPLATE_END": te}
    if f"PRIMER_LEFT_{k}_SEQUENCE" not in rec:
        out["DESIGN_STATUS"] = "no_primer_pair" if "PRIMER_ERROR" not in rec else "primer3_error"
        return out
    fp, rp = rec[f"PRIMER_LEFT_{k}_SEQUENCE"], rec[f"PRIMER_RIGHT_{k}_SEQUENCE"]
    lpos = int(rec[f"PRIMER_LEFT_{k}"].split(",")[0])
    rpos = int(rec[f"PRIMER_RIGHT_{k}"].split(",")[0])
    size = int(rec[f"PRIMER_PAIR_{k}_PRODUCT_SIZE"])
    if r["SVTYPE"] == "DEL":
        pa, pb = size, size - r["SVLEN"]
    else:
        pa, pb = size + r["SVLEN"], size
    out.update({"F_PRIMER": fp, "R_PRIMER": rp, "F_START": ts + lpos + 1, "R_END": ts + rpos + 1,
                "F_TM": round(float(rec[f"PRIMER_LEFT_{k}_TM"]), 1),
                "R_TM": round(float(rec[f"PRIMER_RIGHT_{k}_TM"]), 1),
                "REF_AMPLICON": size, "PRED_A": pa, "PRED_B": pb})
    if a.gc_clamp and not (gc_clamp_ok(fp) and gc_clamp_ok(rp)):
        out["DESIGN_STATUS"] = "no_GC_in_3prime_5nt"
    else:
        out["DESIGN_STATUS"] = "ok"
    return out
