#!/usr/bin/env python3
"""Evaluate given primer pairs with LINDA v1.0.0's Step 4-5 (MFEprimer + criteria).

既存のプライマー対（論文のマーカーなど）を、LINDA v1.0.0 の段階4〜5（MFEprimer による評価と判定）にかける。
LINDA 本体は変更せず、そのモジュールをそのまま呼び出す。

Input (TSV, header): marker  forward  reverse  expected_A_bp  expected_B_bp  [ref_allele]
  expected_A_bp / expected_B_bp : sizes of the longer (A) and shorter (B) alleles
  ref_allele (optional)         : "longer" (default; reference amplicon = A, deletion in the reads)
                                  or "shorter" (reference amplicon = B, insertion in the reads)
  入力：ref_allele 列は省略可。省略時は "longer"（リファレンス側が長い）。"shorter" ならリファレンスでの増幅長は B。
  Other columns are ignored. / その他の列は無視する。
Usage:
  python3 eval_primers.py --linda ~/tools/LINDA --pairs markers_LID_S1.tsv \
     -g ref/Wanbaiyou_9chr.fa -e eval/Tosa_p_ctg.fa ... -o out_eval_LID -k LID -t 12
Output: <out>/<k>.all_candidates.tsv with STATUS (PASS etc.) and per-genome amplicons, as in LINDA.
"""
import argparse, csv, os, sys
ap = argparse.ArgumentParser()
ap.add_argument("--linda", required=True); ap.add_argument("--pairs", required=True)
ap.add_argument("-g", "--reference", required=True); ap.add_argument("-e", "--eval-genomes", nargs="+", default=[])
ap.add_argument("-o", "--outdir", required=True); ap.add_argument("-k", "--name", default="pairs")
ap.add_argument("-t", "--threads", type=int, default=4); ap.add_argument("-b", "--max-size-diff", type=int, default=3)
ap.add_argument("--mismatch", type=int, default=0,
                help="MFEprimer --misMatch (default 0 = as in LINDA v1.0.0). Use 1-2 only for genotype prediction in "
                     "divergent genomes, not for judging markers / 既定0（LINDA と同じ）。遠縁ゲノムでの遺伝子型予測にだけ1〜2を使う")
x = ap.parse_args()
sys.path.insert(0, os.path.expanduser(x.linda))
from linda.evaluate import evaluate
from linda.report import report
from linda.util import setup_logging
os.makedirs(x.outdir, exist_ok=True)
setup_logging(os.path.join(x.outdir, x.name + ".log"))
a = argparse.Namespace(name=x.name, threads=x.threads, force=False, max_size_diff=x.max_size_diff,
                       mfe_kvalue=9, mfe_mismatch=x.mismatch, mfe_tm=30, mfe_max_size=5000, mfe_batch=50)
genomes = [os.path.abspath(x.reference)] + [os.path.abspath(g) for g in x.eval_genomes if os.path.abspath(g) != os.path.abspath(x.reference)]
indels, designed = [], []
for r in csv.DictReader(open(x.pairs), delimiter="\t"):
    A, B = int(r["expected_A_bp"]), int(r["expected_B_bp"])
    ra = (r.get("ref_allele") or "longer").strip()             # which allele the reference carries / リファレンスのアレル
    if ra not in ("longer", "shorter"):
        sys.exit(f"ref_allele must be longer or shorter: {r['marker']}")
    indels.append({"SV_ID": r["marker"], "CHROM": r.get("chrom", ""), "POS": r.get("pos", ""),
                   "SVTYPE": "DEL" if ra == "longer" else "INS", "SVLEN": A - B, "FILTER": "",
                   "SUPPORT": "", "DEPTH": "", "GT": "", "DR": "", "DV": "", "REF_ALLELE": ra})
    designed.append({"SV_ID": r["marker"], "F_PRIMER": r["forward"].upper(), "R_PRIMER": r["reverse"].upper(),
                     "REF_AMPLICON": A if ra == "longer" else B, "PRED_A": A, "PRED_B": B, "DESIGN_STATUS": "ok"})
ev = evaluate(a, x.outdir, designed, genomes)
counts, n_pass, n_strict, fa, fp = report(a, x.outdir, indels, designed, ev, genomes)
print("counts:", counts, "PASS:", n_pass, "amplified in all genomes:", n_strict)
