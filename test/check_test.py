#!/usr/bin/env python3
"""Check LINDA markers against the simulated truth (used by run_test.sh)."""
import csv, sys
truth = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
markers = list(csv.DictReader(open(sys.argv[2]), delimiter="\t"))
bad = 0
for m in markers:
    t = [x for x in truth if x["chrom"] == m["CHROM"] and abs(int(x["pos0"]) - int(m["POS"])) < 50]
    if not t:
        print("no simulated indel near", m["SV_ID"]); bad += 1; continue
    t = t[0]
    exp = "B" if t["type_in_sample"] == "DEL" else "A"
    if m["sample.hap1.fa:ALLELE"] == "-":
        continue  # no amplicon predicted in this genome
    if (m["SVTYPE"] != t["type_in_sample"] or abs(int(m["SVLEN"]) - int(t["length"])) > 2
            or m["sample.hap1.fa:ALLELE"] != exp or int(m["sample.hap1.fa:SIZE"]) != int(m["PRED_" + exp])):
        print("mismatch", m["SV_ID"], t); bad += 1
print(f"{len(markers)} markers, {len(markers) - bad} consistent with the simulated indels")
if not markers or bad:
    sys.exit("TEST FAILED")
print("TEST PASSED")
