"""Step 5: apply the evaluation criteria and write the result tables.

Criteria: no hairpin or primer dimer; exactly one amplicon in the reference;
at most one amplicon in every other evaluation genome (no amplicon = "-",
e.g. the primer sites differ or the region is missing in that assembly);
genomes assigned to the same allele differ by <= -b bp.
Markers amplified once in every genome are flagged AMPLIFIED_IN_ALL = yes and
also written to <name>.markers_all_genomes.tsv (the strict set).

段階5：判定基準を当てはめ、結果の表を書く。

判定（上から順に調べ、最初に当てはまった理由を STATUS に記録する）:
  1. hairpin_or_dimer           : ヘアピンかプライマーダイマーがある
  2. not_single_amplicon        : リファレンスで増幅が1か所でない、または他のゲノムで2か所以上
                                  （他のゲノムで増幅なしは許し、アレルを "-" とする。プライマー部位の
                                   配列の違いや、アセンブリに領域が無いことによる）
  3. reference_size_mismatch    : リファレンスでの予測増幅長が Primer3 の設計値と違う
  4. size_differs_within_allele : 同じアレルと判定したゲノムの間で増幅長の差が -b bp を超える
  5. PASS                       : 候補マーカー
Allele assignment: each genome with one amplicon is assigned to the insertion (A) or
deletion (B) allele, whichever predicted size is nearer to its amplicon size.
アレルの判定：増幅が1か所のゲノムを、予測長 A と B のうち近いほうのアレルとする。
全ゲノムで1か所ずつ増幅する候補は AMPLIFIED_IN_ALL = yes とし、<name>.markers_all_genomes.tsv にも書く。
"""
import csv, os
from .util import log


def classify(size, pa, pb):
    """Allele of an amplicon: 'A' if its size is nearer to PRED_A, otherwise 'B'.

    増幅長 size が予測長 A（pa）に近ければ 'A'、B（pb）に近ければ 'B'。
    """
    return "A" if abs(size - pa) <= abs(size - pb) else "B"


def report(a, out, indels, designed, evals, genomes):
    """Judge every candidate and write the three result tables.

    全候補を判定し、3つの結果表を書く。

    a        : options; uses a.max_size_diff (-b), a.name / 使うオプション
    indels   : rows from Step 2 / 段階2のインデル
    designed : rows from Step 3 / 段階3のプライマー
    evals    : results from Step 4 {SV_ID: (hairpins, dimers, {genome: amplicons})} / 段階4の結果
    genomes  : FASTA paths, the reference first / ゲノム（先頭がリファレンス）
    Returns (counts, n_pass, n_strict, all_candidates.tsv, markers.tsv)
      counts : {STATUS: number of candidates} / 判定ごとの件数
    Output tables / 出力表:
      <name>.all_candidates.tsv      : all candidates with STATUS / 全候補と判定
      <name>.markers.tsv             : PASS only / 候補マーカー
      <name>.markers_all_genomes.tsv : PASS and amplified in all genomes / 全ゲノムで増幅する候補マーカー
    Per-genome columns <genome>:N_AMP, :SIZE, :ALLELE = number of amplicons, size, allele (A/B, "-" = none)
    ゲノムごとの列：増幅数、増幅長、アレル（A/B、"-" は増幅なし）
    """
    gnames = [os.path.basename(g) for g in genomes]           # genome file names; [0] = reference / ゲノム名
    by_sv = {r["SV_ID"]: r for r in indels}
    rows, passed = [], []
    counts = {}
    for d in designed:
        r = dict(by_sv[d["SV_ID"]]); r.update(d)               # indel + primer columns / インデルとプライマーの列
        status = d["DESIGN_STATUS"]
        if status == "ok":
            h, dm, amps = evals[d["SV_ID"]]
            r["HAIRPINS"], r["DIMERS"] = h, dm
            sizes, alle, n_amp = {}, {}, {}    # per genome: size, allele, number of amplicons / ゲノムごとの増幅長・アレル・増幅数
            for g in gnames:
                lst = amps.get(g, [])
                n_amp[g] = len(lst)
                if len(lst) == 1:
                    sizes[g] = lst[0][1]; alle[g] = classify(lst[0][1], d["PRED_A"], d["PRED_B"])
            for g in gnames:
                r[f"{g}:N_AMP"] = n_amp[g]
                r[f"{g}:SIZE"] = sizes.get(g, "")
                r[f"{g}:ALLELE"] = alle.get(g, "-" if n_amp[g] == 0 else "")
            if h > 0 or dm > 0:
                status = "hairpin_or_dimer"
            elif n_amp[gnames[0]] != 1 or any(n > 1 for n in n_amp.values()):
                status = "not_single_amplicon"
            elif sizes[gnames[0]] != d["REF_AMPLICON"]:
                status = "reference_size_mismatch"
            else:
                bad = False
                for al in ("A", "B"):
                    s = [sizes[g] for g in sizes if alle[g] == al]   # sizes of genomes with this allele / 同じアレルの増幅長
                    if s and max(s) - min(s) > a.max_size_diff:
                        bad = True
                status = "size_differs_within_allele" if bad else "PASS"
            if status == "PASS":
                r["N_GENOMES_A"] = sum(1 for g in alle if alle[g] == "A")      # genomes with allele A / A のゲノム数
                r["N_GENOMES_B"] = sum(1 for g in alle if alle[g] == "B")      # genomes with allele B / B のゲノム数
                r["N_GENOMES_ABSENT"] = sum(1 for g in gnames if n_amp[g] == 0)  # genomes without amplicon / 増幅なし
                r["AMPLIFIED_IN_ALL"] = "yes" if r["N_GENOMES_ABSENT"] == 0 else "no"
        r["STATUS"] = status
        counts[status] = counts.get(status, 0) + 1
        rows.append(r)
        if status == "PASS":
            passed.append(r)
    base = ["SV_ID", "CHROM", "POS", "SVTYPE", "SVLEN", "FILTER", "SUPPORT", "DEPTH", "GT", "DR", "DV", "REF_ALLELE",
            "F_PRIMER", "R_PRIMER", "F_START", "R_END", "F_TM", "R_TM", "REF_AMPLICON", "PRED_A", "PRED_B"]
    gcols = [f"{g}:{x}" for g in gnames for x in ("N_AMP", "SIZE", "ALLELE")]
    allcols = base + ["HAIRPINS", "DIMERS"] + gcols + ["STATUS"]
    passcols = base + [f"{g}:{x}" for g in gnames for x in ("SIZE", "ALLELE")] + \
        ["N_GENOMES_A", "N_GENOMES_B", "N_GENOMES_ABSENT", "AMPLIFIED_IN_ALL"]
    strict = [r for r in passed if r["AMPLIFIED_IN_ALL"] == "yes"]
    fa = os.path.join(out, f"{a.name}.all_candidates.tsv")
    fp = os.path.join(out, f"{a.name}.markers.tsv")
    fs = os.path.join(out, f"{a.name}.markers_all_genomes.tsv")
    for path, cols, data in ((fa, allcols, rows), (fp, passcols, passed), (fs, passcols, strict)):
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, cols, delimiter="\t", extrasaction="ignore"); w.writeheader(); w.writerows(data)
    return counts, len(passed), len(strict), fa, fp
