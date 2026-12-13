#!/bin/sh
# Runs every check in sequence (Python 3, numpy, scipy). Each script prints its results as JSON
# and ends with "<name>: PASS" only if all of its assertions hold.
set -e
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
python3 check_lemmas.py
python3 check_real_network.py
python3 check_edge_cases.py
echo "ALL CHECKS PASS"
