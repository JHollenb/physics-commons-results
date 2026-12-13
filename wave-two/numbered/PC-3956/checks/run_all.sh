#!/bin/sh
# Run every check sequentially (one at a time) and record PASS/FAIL and wall time in out/summary.txt.
cd "$(dirname "$0")"
: > out/summary.txt
for f in check_rnc_coefficients check_weyl_algebra check_boundary check_jacobian_wang77 check_parity_cubic \
         check_volume_generic check_planewave_rnc check_planewave_exact check_schwarzschild check_wang_general_d \
         check_general_d5 check_ricci_order; do
  start=$(date +%s)
  python3 "$f.py" > "out/$f.txt" 2>&1
  status=$(grep -E '^(.*: )?(PASS|FAIL)' "out/$f.txt" | grep -oE 'PASS|FAIL' | head -n 1)
  end=$(date +%s)
  echo "$f ${status:-ERROR} $((end - start))s" | tee -a out/summary.txt
done
