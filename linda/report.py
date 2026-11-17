"""Step 5: apply the evaluation criteria and write the result tables."""
import csv, os
from .util import log


def classify(size, pa, pb):
    return "A" if abs(size - pa) <= abs(size - pb) else "B"


def report(a, out, indels, designed, evals, genomes):
    gnames = [os.path.basename(g) for g in genomes]
    by_sv = {r["SV_ID"]: r for r in indels}
    rows, passed = [], []
    counts = {}
    for d in designed:
        r = dict(by_sv[d["SV_ID"]]); r.update(d)
        status = d["DESIGN_STATUS"]
        if status == "ok":
            h, dm, amps = evals[d["SV_ID"]]
            r["HAIRPINS"], r["DIMERS"] = h, dm
            sizes, alle, n_amp = {}, {}, {}
            for g in gnames:
                lst = amps.get(g, [])
                n_amp[g] = len(lst)
                if len(lst) == 1:
                    sizes[g] = lst[0][1]; alle[g] = classify(lst[0][1], d["PRED_A"], d["PRED_B"])
            for g in gnames:
                r[f"{g}:N_AMP"] = n_amp[g]
                r[f"{g}:SIZE"] = sizes.get(g, "")
                r[f"{g}:ALLELE"] = alle.get(g, "")
            if h > 0 or dm > 0:
                status = "hairpin_or_dimer"
            elif any(n != 1 for n in n_amp.values()):
                status = "not_single_amplicon"
            elif sizes[gnames[0]] != d["REF_AMPLICON"]:
                status = "reference_size_mismatch"
            else:
                bad = False
                for al in ("A", "B"):
                    s = [sizes[g] for g in gnames if alle[g] == al]
                    if s and max(s) - min(s) > a.max_size_diff:
                        bad = True
                status = "size_differs_within_allele" if bad else "PASS"
            if status == "PASS":
                r["N_GENOMES_A"] = sum(1 for g in gnames if alle[g] == "A")
                r["N_GENOMES_B"] = sum(1 for g in gnames if alle[g] == "B")
        r["STATUS"] = status
        counts[status] = counts.get(status, 0) + 1
        rows.append(r)
        if status == "PASS":
            passed.append(r)
    base = ["SV_ID", "CHROM", "POS", "SVTYPE", "SVLEN", "FILTER", "SUPPORT", "DEPTH", "GT", "DR", "DV", "REF_ALLELE",
            "F_PRIMER", "R_PRIMER", "F_START", "R_END", "F_TM", "R_TM", "REF_AMPLICON", "PRED_A", "PRED_B"]
    gcols = [f"{g}:{x}" for g in gnames for x in ("N_AMP", "SIZE", "ALLELE")]
    allcols = base + ["HAIRPINS", "DIMERS"] + gcols + ["STATUS"]
    passcols = base + [f"{g}:{x}" for g in gnames for x in ("SIZE", "ALLELE")] + ["N_GENOMES_A", "N_GENOMES_B"]
    fa = os.path.join(out, f"{a.name}.all_candidates.tsv")
    fp = os.path.join(out, f"{a.name}.markers.tsv")
    for path, cols, data in ((fa, allcols, rows), (fp, passcols, passed)):
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, cols, delimiter="\t", extrasaction="ignore"); w.writeheader(); w.writerows(data)
    return counts, len(passed), fa, fp
