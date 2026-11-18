"""Step 3: design a primer pair flanking each indel with Primer3.

段階3：各インデルをはさむプライマー対を Primer3 で設計する。

For each indel / 各インデルについて:
  1. Cut out a reference segment of -a bp (default 700) centred on the indel.
     インデルを中心に、リファレンスから -a bp（既定 700）の区間を切り出す。
  2. Ask Primer3 for a forward primer upstream and a reverse primer downstream of the
     indel, at least --margin bp (default 10) away from it (SEQUENCE_TARGET).
     インデルから --margin bp（既定 10）以上離れた上流に F、下流に R を置くよう Primer3 に指定する。
  3. Adopt the pair of rank -d (default 1) and compute the predicted sizes of the
     insertion (A) and deletion (B) alleles.
     順位 -d（既定 1）の対を採用し、挿入アレル（A）と欠失アレル（B）の予測増幅長を求める。
  4. Keep the pair only if each primer has at least one G or C within its five
     3'-terminal nucleotides (unless --no-gc-clamp).
     各プライマーの 3' 末端5塩基に G か C が1つ以上あるものだけを残す。
All templates are given to Primer3 in a single run (Boulder-IO file).
全区間を1つの入力ファイル（Boulder-IO 形式）にまとめ、Primer3 を1回だけ実行する。

Primer length (-n) / プライマー長:
  "N" or "MIN-MAX" : one Primer3 run per template with that size range (default 20-30).
                     その範囲で1回設計する（既定 20-30）。
  "N1,N2,..."      : one Primer3 run per length with min = opt = max, so that F and R
                     have the same length (as in the development versions of 2022);
                     the first length in the list that gives a passing pair is adopted.
                     長さごとに設計し F と R を同じ長さにする（2022年の版の方式）。リストの順で最初に条件を満たした長さを採用する。
"""
import csv, os
from .fasta import Fasta
from .util import log, run, done

# Columns of <name>.primers.tsv / <name>.primers.tsv の列
#   SV_ID                        : indel ID / インデルの ID
#   TEMPLATE_START, TEMPLATE_END : segment given to Primer3 (1-based, inclusive) / Primer3 に渡した区間
#   F_PRIMER, R_PRIMER           : primer sequences (5'->3') / プライマー配列
#   F_START, R_END               : first base of F and last base of R in the reference (1-based)
#                                  リファレンス上の F の先頭と R の末端の位置
#   F_TM, R_TM                   : Tm by Primer3 (deg C) / Primer3 の Tm（℃）
#   REF_AMPLICON                 : amplicon size in the reference (bp) / リファレンスでの増幅長
#   PRED_A, PRED_B               : predicted sizes of the insertion (A) and deletion (B) alleles
#                                  挿入アレル（A）と欠失アレル（B）の予測増幅長
#   DESIGN_STATUS                : ok, no_primer_pair, primer3_error, no_GC_in_3prime_5nt,
#                                  indel_too_long_for_template, too_close_to_sequence_end
COLS = ["SV_ID", "TEMPLATE_START", "TEMPLATE_END", "F_PRIMER", "R_PRIMER", "F_START", "R_END",
        "F_TM", "R_TM", "REF_AMPLICON", "PRED_A", "PRED_B", "DESIGN_STATUS"]


def parse_lengths(s):
    """Return (min, opt, max) for a single length "N" or a range "MIN-MAX".

    単一の長さ "N" または範囲 "MIN-MAX" から（最小, 最適, 最大）を返す。最適は中央値。
    """
    v = [int(x) for x in str(s).split("-") if x.strip()]
    if len(v) == 1:
        return v[0], v[0], v[0]
    lo, hi = min(v), max(v)
    return lo, (lo + hi) // 2, hi


def length_settings(s):
    """Primer-length settings for option -n.

    "N" or "MIN-MAX": one Primer3 run per template with that size range.
    "N1,N2,...": a list of lengths; Primer3 is run once per length with
    min = opt = max = N, so that the forward and reverse primers of a pair have
    the same length. For each indel, the first length in the list that gives a
    pair passing the 3' GC check is adopted.

    -n の設定を [(最小, 最適, 最大), ...] の形で返す。範囲なら要素1つ、リストなら長さごとに1つ。
    """
    s = str(s).strip()
    if "," in s:
        v = [int(x) for x in s.split(",") if x.strip()]
        if not v or any(x <= 0 for x in v):
            raise ValueError(f"invalid primer length list: {s}")
        return [(x, x, x) for x in v]
    return [parse_lengths(s)]


def gc_clamp_ok(p, n=5):
    """True if primer p has a G or C within its n 3'-terminal nucleotides. / 3' 末端 n 塩基に G か C があるか。"""
    return any(b in "GC" for b in p[-n:].upper())


def design_primers(a, out, indels):
    """Design primer pairs for the selected indels and write <name>.primers.tsv.

    選んだインデルのプライマー対を設計し、<name>.primers.tsv に書く。

    a      : options; uses a.template_len (-a), a.margin, a.primer_len (-n), a.primer_rank (-d),
             a.gc_clamp, a.reference, a.name / 使うオプション
    out    : output directory / 出力先
    indels : rows from select_indels() / 段階2で選んだインデル
    Returns a list of dicts (columns = COLS), one per indel. / インデルごとの結果の一覧を返す。
    """
    tsv = os.path.join(out, f"{a.name}.primers.tsv")
    p3in = os.path.join(out, f"{a.name}.primer3.in")          # Primer3 input (Boulder-IO) / Primer3 の入力
    p3out = os.path.join(out, f"{a.name}.primer3.out")        # Primer3 output / Primer3 の出力
    settings = length_settings(a.primer_len)                  # [(min, opt, max), ...]
    pmin = min(x[0] for x in settings); pmax = max(x[2] for x in settings)
    multi = len(settings) > 1                                 # True = list mode / リスト指定か
    fa = Fasta(a.reference)
    half = a.template_len // 2
    meta, rows = {}, []        # meta: {SV_ID: (template start, template end, indel row)} / 切り出し区間の情報
    with open(p3in, "w") as f:
        for r in indels:
            s0 = r["POS"] - 1                                   # 0-based start of the indel / インデルの開始（0 始まり）
            e0 = s0 + (r["SVLEN"] if r["SVTYPE"] == "DEL" else 0)  # 0-based end (exclusive) / 終了（含まない）
            span = e0 - s0                                     # length in the reference (0 for INS) / リファレンス上の長さ
            if span + 2 * a.margin + 2 * pmax > a.template_len:
                rows.append({"SV_ID": r["SV_ID"], "DESIGN_STATUS": "indel_too_long_for_template"}); continue
            centre = (s0 + e0) // 2
            ts, te = centre - half, centre - half + a.template_len   # template [ts, te) / 切り出し区間
            clen = fa.length(r["CHROM"])
            if ts < 0 or te > clen:
                rows.append({"SV_ID": r["SV_ID"], "DESIGN_STATUS": "too_close_to_sequence_end"}); continue
            tmpl = fa.fetch(r["CHROM"], ts, te)
            tgt_s = s0 - a.margin - ts                         # target start within the template / 区間内の目標の開始
            tgt_l = span + 2 * a.margin if span > 0 else 2 * a.margin   # target length (indel + margins) / 目標の長さ
            meta[r["SV_ID"]] = (ts, te, r)
            for i, (lmin, lopt, lmax) in enumerate(settings):
                # one Boulder-IO record per template (and per length in list mode)
                # 区間ごと（リスト指定では長さごと）に1件の入力レコード
                sid = f"{r['SV_ID']}@L{i}" if multi else r["SV_ID"]
                f.write(f"SEQUENCE_ID={sid}\nSEQUENCE_TEMPLATE={tmpl}\nSEQUENCE_TARGET={tgt_s},{tgt_l}\n"
                        f"PRIMER_TASK=generic\nPRIMER_PICK_LEFT_PRIMER=1\nPRIMER_PICK_INTERNAL_OLIGO=0\n"
                        f"PRIMER_PICK_RIGHT_PRIMER=1\nPRIMER_MIN_SIZE={lmin}\nPRIMER_OPT_SIZE={lopt}\n"
                        f"PRIMER_MAX_SIZE={lmax}\nPRIMER_PRODUCT_SIZE_RANGE={tgt_l + 2 * lmin}-{a.template_len}\n"
                        f"PRIMER_NUM_RETURN={max(5, a.primer_rank)}\nPRIMER_EXPLAIN_FLAG=1\n=\n")
    if True:  # Primer3 is fast; always rerun so that changed options take effect / 高速なので常に再実行する
        if multi:
            log.info("design: Primer3 on %d templates (%d bp) for each primer length %s nt (equal-length pairs)",
                     len(meta), a.template_len, ",".join(str(x[0]) for x in settings))
        else:
            log.info("design: Primer3 on %d templates (%d bp, primers %d-%d nt)", len(meta), a.template_len, pmin, pmax)
        run(f"primer3_core --output='{p3out}' '{p3in}'")
    k = a.primer_rank - 1                                     # 0-based rank / 順位（0 始まり）
    rec, cand = {}, {}         # rec: current Primer3 record; cand: {SV_ID: [(length index, pair)]} / 読み込み中の記録と候補
    with open(p3out) as f:
        for line in f:
            line = line.rstrip("\n")
            if line == "=":                                    # end of a record / レコードの終わり
                sid = rec.get("SEQUENCE_ID", "")
                base, _, li = sid.partition("@L")
                if base in meta:
                    cand.setdefault(base, []).append((int(li) if li else 0, _pair(rec, k, meta[base], a)))
                rec = {}
            elif "=" in line:
                key, v = line.split("=", 1); rec[key] = v
    for sid in meta:  # keep the input order; with a length list, adopt the first length that passes
                      # 入力順に並べる。リスト指定では最初に条件を満たした長さを採用
        c = [p for _, p in sorted(cand.get(sid, []), key=lambda t: t[0])]
        if c:
            rows.append(next((p for p in c if p["DESIGN_STATUS"] == "ok"), c[0]))
    ok = sum(1 for r in rows if r["DESIGN_STATUS"] == "ok")
    with open(tsv, "w", newline="") as f:
        w = csv.DictWriter(f, COLS, delimiter="\t", extrasaction="ignore"); w.writeheader(); w.writerows(rows)
    log.info("design: %d of %d indels have a primer pair (rank %d) passing the 3' GC check",
             ok, len(indels), a.primer_rank)
    return rows


def _pair(rec, k, m, a):
    """Convert one Primer3 record into a result row (pair of rank k). / Primer3 の1件を結果の行に変換する。

    rec : Primer3 output record {key: value} / Primer3 の出力
    k   : 0-based rank to adopt / 採用する順位（0 始まり）
    m   : (template start, template end, indel row) / 切り出し区間とインデル
    Predicted allele sizes / 予測アレル長:
      DEL (reference longer) : A = reference amplicon, B = A - SVLEN
                               リファレンス側が長い：A＝リファレンスでの増幅長、B＝A−インデル長
      INS (reference shorter): B = reference amplicon, A = B + SVLEN
                               リファレンス側が短い：B＝リファレンスでの増幅長、A＝B＋インデル長
    """
    ts, te, r = m
    out = {"SV_ID": r["SV_ID"], "TEMPLATE_START": ts + 1, "TEMPLATE_END": te}
    if f"PRIMER_LEFT_{k}_SEQUENCE" not in rec:
        out["DESIGN_STATUS"] = "no_primer_pair" if "PRIMER_ERROR" not in rec else "primer3_error"
        return out
    fp, rp = rec[f"PRIMER_LEFT_{k}_SEQUENCE"], rec[f"PRIMER_RIGHT_{k}_SEQUENCE"]
    lpos = int(rec[f"PRIMER_LEFT_{k}"].split(",")[0])        # 0-based start of F in the template / 区間内の F の開始
    rpos = int(rec[f"PRIMER_RIGHT_{k}"].split(",")[0])       # 0-based 3' end of R in the template / 区間内の R の 3' 端
    size = int(rec[f"PRIMER_PAIR_{k}_PRODUCT_SIZE"])         # amplicon size in the reference / リファレンスでの増幅長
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
