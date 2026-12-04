#!/bin/sh
# Realization of the minimal generators for the rows with status "computer" of Table table_N_sets.
# Each line of the logs is an explicit multiset of (h-1)-spaces whose hyperplane weights are computed (n, weights, divisibility, type check).
# Usage: sh run_table_N_sets.sh [time limit per integer program in seconds, default 120]
TL=${1:-120}
mkdir -p logs
for p in "2 3 5" "2 3 6" "2 4 6" "2 5 7" "3 2 5" "3 3 5" "3 4 6" "4 3 5"; do
  set -- $p
  python3 nsets.py $1 $2 $3 $TL > logs/nsets_$1_$2_$3.log 2>&1
done
