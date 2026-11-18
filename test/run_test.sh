#!/usr/bin/env bash
# End-to-end test on the bundled simulated dataset (about 30 s with 4 threads).
# Use "bash test/run_test.sh --new" to simulate a new, larger dataset instead.
set -euo pipefail
cd "$(dirname "$0")"
if [[ "${1:-}" == "--new" ]]; then
  python3 make_test_data.py -o test_data
  d=test_data
else
  d=data
fi
python3 ../linda.py -g $d/ref.fa -r $d/reads.fq.gz -e $d/sample.hap1.fa $d/cultivar2.fa \
  -o test_out -k example -t 4 --force
python3 check_test.py $d/truth.tsv test_out/example.markers.tsv
# primer lengths given as a list: forward and reverse primers must have the same length
python3 ../linda.py -g $d/ref.fa -r $d/reads.fq.gz -e $d/sample.hap1.fa $d/cultivar2.fa \
  -o test_out_list -k example -t 4 --force -n 22,25,28 > /dev/null 2>&1
python3 check_test.py $d/truth.tsv test_out_list/example.markers.tsv
python3 - test_out_list/example.markers.tsv <<'PY'
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
bad = [r["SV_ID"] for r in rows if len(r["F_PRIMER"]) != len(r["R_PRIMER"]) or len(r["F_PRIMER"]) not in (22, 25, 28)]
sys.exit("TEST FAILED (-n list): " + ",".join(bad)) if bad or not rows else print("TEST PASSED (-n list: equal-length primers)")
PY
