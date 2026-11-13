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
