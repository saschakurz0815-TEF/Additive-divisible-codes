#!/bin/sh
# Explicit constructions of Proposition prop_qh2_f2 (types b[2h+2]+aq[2h+1]+(q-b)q^h[h+2]+(q-1-a)q^{h+1}[h+1]+2q^3[2h-1], h in {3,4}),
# Proposition prop_qh2_packing (q=2, h=5) and Corollary cor_qh3 (a), (c): the multiset of (h-1)-spaces is built, its point
# multiset is compared with the type, all hyperplane weights are computed and tested for divisibility by q^{h+2} (resp. q^{h+3}).
mkdir -p logs
for p in "2 3" "3 3" "2 4" "3 4"; do set -- $p; python3 run_f2.py $1 $2 > logs/f2_$1_$2.log 2>&1; done
python3 run_f2_gfq.py 4 > logs/f2_4_3.log 2>&1
python3 run_pack.py 2 5 1 > logs/pack_2_5_1.log 2>&1
for p in "2 3" "3 3" "2 4"; do set -- $p; python3 run_qh.py qh2 $1 $2 > logs/qh_qh2_$1_$2.log 2>&1; done
for p in "2 3" "3 3" "2 4"; do set -- $p; python3 run_qh.py qh3 $1 $2 > logs/qh_qh3_$1_$2.log 2>&1; done
