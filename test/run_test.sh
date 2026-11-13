#!/usr/bin/env bash
# End-to-end test on a small simulated dataset (about 1 min with 4 threads).
set -euo pipefail
cd "$(dirname "$0")"
python3 make_test_data.py -o test_data
python3 ../linda.py -g test_data/ref.fa -r test_data/reads.fq.gz \
  -e test_data/sample.hap1.fa test_data/cultivar2.fa -o test_out -k test -t 4 --force
python3 check_test.py test_data/truth.tsv test_out/test.markers.tsv
