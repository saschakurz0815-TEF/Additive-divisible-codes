#!/bin/sh
# Runs all scripts of the archive and writes the outputs to logs/ (compare with the files in expected_logs/).
# Python 3 with numpy and scipy (>= 1.9, for scipy.optimize.milp) is required.  Total time: about 20 minutes on one core.
set -e
cd "$(dirname "$0")"
mkdir -p logs work
[ -d work/lincode_raw ] || tar xJf raw/lincode_raw.tar.xz -C work
[ -d work/lincode_raw_ternary ] || { mkdir -p work/lincode_raw_ternary; tar xJf raw/lincode_raw_ternary.tar.xz -C work/lincode_raw_ternary; }
run() { name=$1; shift; echo "== $name"; "$@" > logs/$name.log 2>&1; }

# Section 5, Appendix D: types of 8-divisible sets
for n in 46 47 48 49 50; do
  case $n in 46) K="6 7 8 9 10 11 12 13";; 47) K="6 7 8 9 10 11 12 13 14";; 48) K="6 7 8 9 10 11 12 13 14 15";;
             49) K="8 9 10 11 12 13";; 50) K="8";; esac
  python3 filter_projective.py work/lincode_raw work/proj $n $K > /dev/null
done
python3 filter_projective.py work/lincode_raw work/proj 45 8 9 10 11 12 > /dev/null
run check_types_small python3 check_types_small.py
run check_remark_hyperplane python3 check_remark_hyperplane.py
run lincode_counts_21 python3 lincode_counts.py work/lincode_raw 21 4 6 7 8 9
run lincode_counts_14 python3 lincode_counts.py work/lincode_raw 14 4 4 5 6
run lincode_counts_45 python3 lincode_counts.py work/lincode_raw 45 8 8 9 10 11 12
run partition_ilp_45 python3 partition_ilp.py work/proj 45 8 9 10 11 12
run partition_ilp_46 python3 partition_ilp.py work/proj 46 8 9 10 11 12 13 2,9,5
run partition_ilp_48 python3 partition_ilp.py work/proj 48 6 7 8 9 10 11 12 13 14 15
run partition_ilp_49 python3 partition_ilp.py work/proj 49 8 9 10 11 12 13
run partition_ilp_50 python3 partition_ilp.py work/proj 50 8
run n64_weight8 python3 n64_weight8.py
run n64_p5_density python3 n64_p5_density.py work/lincode_raw
(cd types_60_70 && python3 verify_hits.py > ../logs/types_60_70_verify_hits.log 2>&1 && python3 verify_data.py > ../logs/types_60_70_verify_data.log 2>&1 && python3 status_table.py > ../logs/types_60_70_status_table.log 2>&1)
(cd examples && python3 verify_examples.py > ../logs/verify_examples.log 2>&1)

# Section 3, Appendix app_sec3: ternary LinCode enumerations (Tables table_3_divisible, table_9_divisible)
(cd ternary && python3 check_lincode3.py ../work/lincode_raw_ternary > ../logs/ternary_check_lincode3.log 2>&1 && python3 check_app_sec3.py ../work/lincode_raw_ternary > ../logs/ternary_check_app_sec3.log 2>&1 && python3 canonical_codes.py ../work/lincode_raw_ternary 20000 1 9 12 13 18 21 22 24 25 26 27 30 31 33 34 35 36 37 38 39 40 42 43 44 > ../logs/ternary_canonical_codes.log 2>&1 && python3 exact_canonical.py ../work/lincode_raw_ternary 9 12 13 18 21 22 24 25 26 27 30 31 33 34 35 36 37 38 39 40 42 43 44 > ../logs/ternary_exact_canonical.log 2>&1)

# Section 3, Appendix A: p = 3 digits
(cd p3 && python3 check_digit_inequalities.py > ../logs/p3_check_digit_inequalities.log 2>&1 && python3 check_p3_C1_C2.py > ../logs/p3_check_C1_C2.log 2>&1 && python3 lemma_p3_172.py > ../logs/p3_lemma_172.log 2>&1)

# Section 4: semigroups, constructions
(cd semigroups && python3 check_table_N_sets.py > ../logs/semigroups_table_N_sets.log 2>&1 && python3 check_apery_generators.py > ../logs/semigroups_apery_generators.log 2>&1 && python3 check_misc.py > ../logs/semigroups_misc.log 2>&1 && python3 check_N_explicit.py > ../logs/semigroups_N_explicit.log 2>&1)
(cd cone && python3 cone_bookkeeping.py > ../logs/cone_bookkeeping.log 2>&1 && python3 cor_qh3_c.py > ../logs/cor_qh3_c.log 2>&1)
(cd coprime && python3 verify_anc.py > ../logs/coprime_verify_anc.log 2>&1 && python3 verify_25_38.py > ../logs/coprime_verify_25_38.log 2>&1 && python3 verify_line_cone.py > ../logs/coprime_verify_line_cone.log 2>&1)
(cd spreads && python3 line_spreads_PG52.py normal > ../logs/line_spreads_PG52.log 2>&1)
(cd qh2 && sh run_all.sh && cat logs/*.log > ../logs/qh2_all.log)
(cd families && python3 check_table_few_weight.py > ../logs/families_check_table_few_weight.log 2>&1 && python3 check_cor_qh3a.py > ../logs/families_check_cor_qh3a.log 2>&1 && python3 check_n4_32.py > ../logs/families_check_n4_32.log 2>&1 && python3 check_dG.py > ../logs/families_check_dG.log 2>&1 && sh run_table_N_sets.sh 120 && python3 nsets.py 2 6 8 120 > logs/nsets_2_6_8.log 2>&1 && cat logs/*.log > ../logs/families_all.log)
echo finished
