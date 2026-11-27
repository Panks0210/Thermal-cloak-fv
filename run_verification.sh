#!/usr/bin/env bash
# Grid-convergence verification against the exact layered solution (Dirichlet BCs from it).
set -e
B=./build/tcloak; O=results/verify; mkdir -p $O
for n in 100 200 400 800; do
  $B --model shell --m 5   --bc exact --n $n --scheme sym   --out $O/shell_m5_sym_$n
  $B --model shell --m 5   --bc exact --n $n --scheme asym9 --out $O/shell_m5_asym_$n
  $B --model shell --m 25  --bc exact --n $n --scheme sym   --out $O/shell_m25_sym_$n
  $B --model shell --m 25  --bc exact --n $n --scheme asym9 --maxit 8000 --out $O/shell_m25_asym_$n || true
  $B --model bare          --bc exact --n $n                --out $O/bare_$n
done
for n in 200 400 800 1200; do
  $B --model laminate --contrast 100 --N 5 --bc exact --n $n --out $O/lam_c100_N5_$n
done
