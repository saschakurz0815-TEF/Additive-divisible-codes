# Ancillary files for "Divisible additive codes"

This repository accompanies the paper "Divisible additive codes" by Sascha Kurz (University of Bayreuth), submitted to the Journal of Combinatorial Mathematics and Combinatorial Computing.
It contains the scripts, data, and logs for the computer results of the paper: lengths of divisible additive codes, classification data for 9-divisible ternary codes, partitions of 8-divisible binary point sets into points, lines, and planes, and the explicit constructions behind the tables.
Labels such as `lemma_n64` or `table_N_sets` are the LaTeX labels of the paper.

## Requirements and quick start
- Python 3 (tested with 3.13) with `numpy` (tested 2.5) and `scipy` (tested 1.18; `scipy.optimize.milp` is needed, i.e., scipy >= 1.9).
  No other packages, no internet access, and no LinCode installation are needed.
- `sh run_all.sh` runs all scripts and writes the outputs to `logs/`. Compare them with `expected_logs/` (`diff -r expected_logs logs`).
  The total time is about 30 minutes on one core, the memory use is below 2 GB. Only timings (e.g., in the lines `NOT FOUND [..s]` and in the solver messages) can differ.
- The scripts use exact integer or rational arithmetic for all claimed numbers. Integer linear programs (`scipy.optimize.milp`, solver HiGHS) are used to find objects, which are then verified by exact computation.
  Exceptions are the non-existence statements that are infeasibility statuses of the solver and no exact certificates: `partition_ilp.py` (types of Lemmas lemma_n45 to lemma_n50), and the searches in `cor_qh3_c.py` and `families/nsets.py` that find no example.
- The scripts were developed with AI assistance (Claude, Anthropic) and verified by the author.
- License: the code is released under the MIT license (`LICENSE`), the data (`data/`, `raw/`, `expected_logs/` and the text, tsv and json files) under CC BY 4.0 (`LICENSE-DATA`). `CITATION.cff` gives the citation information.
- `SHA256SUMS` contains the checksums of all files of the archive (`sha256sum -c SHA256SUMS`).
- Run every command from this directory unless a subdirectory is named.

## Contents
| Folder or file | Contents |
|---|---|
| `README.md`, `run_all.sh`, `SHA256SUMS`, `LICENSE`, `LICENSE-DATA`, `CITATION.cff` | Description, script that runs all computations, checksums, licenses, citation information. |
| top-level `*.py` | `partition_ilp.py`, `lincode_counts.py`, `filter_projective.py`, `check_types_small.py`, `check_remark_hyperplane.py`, `hyperplane_system_extended.py`, `n64_p5_density.py`, `n64_weight8.py`. |
| `raw/` | LinCode output files for binary and ternary codes (`lincode_raw.tar.xz`, `lincode_raw_ternary.tar.xz`) with manifests and checksums. |
| `data/` | Projective 8-divisible [n,k]_2 codes for n=46 to 50 in LinCode format. |
| `expected_logs/` | Reference outputs of all scripts, to compare with `diff -r expected_logs logs`. |
| `types_60_70/` | Data and scripts for the types of 8-divisible sets of lengths 60 to 70. |
| `families/` | Explicit constructions and checks for the tables (Theorems thm_C, thm_plus_q2, Corollary cor_qh3). |
| `qh2/` | Constructions and verification for the propositions with Delta=q^(h+2). |
| `coprime/` | Sets N_q^{Delta,h} for Delta not a power of p. |
| `ternary/` | Scripts for the 9-divisible ternary codes. |
| `semigroups/` | Apery sets and generators of the length semigroups. |
| `p3/` | Checks of the digit inequalities and of Lemma lemma_p3. |
| `spreads/` | Line spreads of PG(5,2). |
| `cone/` | Bookkeeping for the cone lemma. |
| `examples/` | Explicit example sets from the appendix. |
| `lib/` | Shared code: LinCode reader, exact hyperplane system with Farkas certificates. |

## Overview: statements of the paper, scripts, and logs
| Statement in the paper | Script (directory) | Input | Expected log |
|---|---|---|---|
| Theorem thm_types_8div_small, Table table_types_small (types for n in {15,16,30,31,32,45..51}) | `check_types_small.py` | none | `expected_logs/check_types_small.log` |
| Remark rem_hyperplane_system: each excluded type of Table table_types_small is not admissible or has no solution of the hyperplane system (exceptions as listed in the Remark), and the 4-divisible types 2^1 1^5, 2^3 1^5, 2^4 1^5 | `check_remark_hyperplane.py`, `lib/hyperplane_system_exact.py` | none | `expected_logs/check_remark_hyperplane.log` |
| Table table_enumeration_8_div (n = 45..50), proofs of Lemmas lemma_n45 to lemma_n50 | `lincode_counts.py`, `filter_projective.py`, `partition_ilp.py` | `raw/` (LinCode output, packed) and `data/` | `partition_ilp_*.log`, `lincode_counts_45.log` |
| Lemma lemma_n64 (n=64, type 3^6 2^5 1^7) | `n64_weight8.py`, `n64_p5_density.py`, `lincode_counts.py` | `raw/` (`14_k_4.2`, `21_k_4.2`) | `n64_*.log`, `lincode_counts_14.log`, `lincode_counts_21.log` |
| Tables table_3_divisible and table_9_divisible (number of 3-divisible [n,k]_3 codes, n <= 13, and of 9-divisible ones, n <= 44), the numbers 127 (n=39) and 130 (n=42), the 46 canonical codes of length 39 | `ternary/check_lincode3.py`, `ternary/canonical_codes.py`, `ternary/exact_canonical.py` | `raw/lincode_raw_ternary.tar.xz` | `ternary_check_lincode3.log`, `ternary_canonical_codes.log`, `ternary_exact_canonical.log` |
| Appendix app_sec3: the generator matrices for n=9, 10 and the projective two-weight codes [10,4,{6,9}]_3 and [11,5,{6,9}]_3 | `ternary/check_app_sec3.py` | `raw/lincode_raw_ternary.tar.xz` | `ternary_check_app_sec3.log` |
| Table table_types_60_70 (statuses of the types for 60 <= n <= 70), the 8-divisible sets found by random search | `types_60_70/` | in the directory | `types_60_70_*.log` |
| Tables table_examples_small, table_examples_8div (explicit sets and partitions) | `examples/verify_examples.py` | `examples/*.tsv` (rows of the tables) | `verify_examples.log` |
| Appendix app_p3, app_p2: digit-good patterns, 17 patterns and 266/23 < 15, inequalities (eq_p3_dagger), (eq_p3_C1), (eq_p3_C2), Lemma lemma_p3_172 | `p3/` | none | `p3_*.log` |
| Table table_few_weight: weight enumerators of the rows from Theorems thm_C, thm_plus_q2 and Proposition prop_ring_family | `families/check_table_few_weight.py` | none | `families_check_table_few_weight.log` |
| Table table_few_weight: rows of Corollary cor_qh3(a) with j=2 | `families/check_cor_qh3a.py` | none | `families_check_cor_qh3a.log` |
| Table table_few_weight: rows with Delta=32 over F_4 (n=161, 169, construction in Subsection sub_qh23) | `families/check_n4_32.py` | none | `families_check_n4_32.log` |
| Table table_few_weight: row n=107 | `families/nsets.py 2 3 5` (run by `run_table_N_sets.sh`) | none | `families/logs/nsets_2_3_5.log` |
| Table table_few_weight: last column d_G(n) (Griesmer type bound) | `families/check_dG.py` | none | `families_check_dG.log` |
| Table table_N_sets, Remark rem_N_qh2_small: minimal generators of the semigroup of necessary conditions | `semigroups/check_table_N_sets.py` | none | `semigroups_table_N_sets.log` |
| Theorem thm_apery_qhj, Corollary cor_gens_qhj, Remarks rem_apery_nonminimal (337, 65854, 16 residues) and rem_N_qh3 (19 generators) | `semigroups/check_apery_generators.py` | none | `semigroups_apery_generators.log` |
| Theorem thm_N_explicit for 1 <= l <= 12 (explicit sets and counts) | `semigroups/check_N_explicit.py` | none | `semigroups_N_explicit.log` |
| Equation (eq_N_243), Frobenius number 23 of <6,7,15> versus F_{2,2,1}=29, formula (eq_apery_qhj) for (q,h,j)=(5,5,3) | `semigroups/check_misc.py` | none | `semigroups_misc.log` |
| "computer" rows of Table table_N_sets: all minimal generators except the exceptions are realized (explicit multisets of (h-1)-spaces, all hyperplane weights computed) | `families/` | none | `families/logs/nsets_*.log`, `families_all.log` |
| Propositions prop_qh2_f2 (h=3,4) and prop_qh2_packing (q=2, h=5), Corollary cor_qh3 (a) for j=2 and (c): explicit instances for prime q, and for q=4 (h=3) | `qh2/` | none | `qh2/logs/*.log`, `qh2_all.log` |
| Lemma lemma_cone_family (bookkeeping of the units), Corollary cor_qh3(c): parameters for g=1 and the search for g=2 | `cone/` | none | `cone_*.log`, `cor_qh3_c.log` |
| Proposition prop_25_38 (25 solids in PG(5,2), 38 solids in PG(6,2)) | `coprime/verify_25_38.py` | `coprime/anc_solids_n38_PG6_2.txt` | `coprime_verify_25_38.log` |
| Appendix app_N_sets: sets N_q^{Delta,h} for Delta not a power of p (Proposition prop_N_coprime), lengths 73, 142 etc. | `coprime/verify_anc.py` | `coprime/anc_coprime_examples.txt` | `coprime_verify_anc.log` |
| Proposition prop_line_cone and the example n=97 (q=3, h=4, weights 72^1 96^363) | `coprime/verify_line_cone.py` | none | `coprime_verify_line_cone.log` |
| Proposition prop_line_spreads_PG52: exactly 64 line spreads with property (ii) contain two fixed skew lines | `spreads/line_spreads_PG52.py` | none | `line_spreads_PG52.log` |

### What the logs show
- `ternary_check_lincode3.log`: for every cell (n,k) of the two tables the number of codes in the LinCode file (with the reconstructed codes of `ternary/k5_reconstructed.txt` for k=5, n=39, 42), the column sums, and `ALL OK`.
- `ternary_canonical_codes.log`: for each n the numbers of classes of canonical codes per dimension, how many occur in the LinCode file, and the table entry (46 classes for n=39 in total).
- `families_check_table_few_weight.log`: for each row of Table table_few_weight length, minimum distance and weight enumerator of the constructed code (`ok` if they agree with the table).
- `ternary_exact_canonical.log`: for each n and k the number of codes in the files that are canonical, decided by an exhaustive decomposition (46 of 127 for n=39).
- `ternary_check_app_sec3.log`: the matrices of Appendix app_sec3 occur in the LinCode files, and the two projective two-weight codes occur once each.
- `check_types_small.log`: for each n in {15,16,30,31,32,45,...,51} the list of open types, which is empty for every n, i.e., every type is derived from a realizable type or derives to an excluded type of Table table_types_small.
- `partition_ilp_*.log`: for every projective 8-divisible code of length 45, 46, 48, 49, 50 the result of the partition integer linear program for the types of Lemmas lemma_n45, lemma_n46, lemma_n48, lemma_n49, lemma_n50 (`False` means that no partition of this type exists). The controls (types that do exist) show `True`.
- `n64_weight8.log`: infeasibility of the hyperplane system for the type 3^6 2^5 1^7 for 28 values of v.
- `n64_p5_density.log`: 17920 cases, the minimal density is 77/128 > 9/16.
- `types_60_70_status_table.log`: the table of statuses, the line `rows differing from the paper: 0`, the six excluded types for n=68, and the three open types for n=64.
- `semigroups_table_N_sets.log`: the line `parameter triples: 44  mismatches: 0`.
- `semigroups_apery_generators.log`: formula mismatches 0 for all parameters with 1 <= j <= q, h >= j+2 (and j=1); minimal generators equal to the set G_q^{h,j} except for the elements 337 and 65854 of Remark rem_apery_nonminimal; 16 residues violate the formula for (q,j)=(2,3) and 5 <= h <= 15; 19 generators for q=2, j=3, h=6,7,8.
- `families/logs/nsets_q_h_l.log`: for Delta = q^l the necessary minimal generators and, for every generator, an explicit multiset of (h-1)-spaces, given by moves on a chamber (names as in `families/tcalc.py`), with its length n, the dimension of the span, the divisibility by Delta of all hyperplane weights, the weight distribution, and `type-ok` (the point multiset equals the claimed type). The last line of each log lists the generators that are not found by this method. These are exactly the exceptions of the table in Section 4: 339 for (2,4,64), 657 and 659 for (2,5,128), 1297 and 1299 for (2,6,256), 5158..5165 for (3,4,729), 9359 for (4,3,1024), and 820 for (3,2,243) (the field reduction of the points of PG(3,9)).
  The generators 339, 657, 659, and 5158..5165 (q prime) are realized by `qh2/` (Propositions prop_qh2_f2 and prop_qh2_packing). `qh2/run_f2.py` uses arithmetic modulo q (prime q), `qh2/run_f2_gfq.py` the same construction for h=3 over GF(q) with table arithmetic, which covers q=4 and hence 9359 (a=3, b=3). The generator 820 (q=9) rests on the field reduction of the points of PG(3,9).
- `cor_qh3_c.log`: no failure for g=1 (235460 tuples (q,h,c,d,e), q <= 31); for g=2 integer parameters (mu_0,mu_1,mu_2,sigma,tau,nu) for all 1483 stated tuples (q,c,d,e), and none for the excluded tuples.
- `line_spreads_PG52.log`: 64 normal spreads, and the number of Desarguesian spreads through two skew lines computed from the group orders is 64.

## lib/
- `lincode.py`: reading of LinCode output, columns, rank, projectivity, weight enumerator.
- `hyperplane_system_exact.py`: the linear system of Remark rem_hyperplane_system with exact Farkas certificates.
  `python3 -m lib.hyperplane_system_exact n [vmax]` tests all admissible types with cardinality n.

## Section 5 and Appendix D: types of 8-divisible sets
| file | statement |
|---|---|
| `hyperplane_system_extended.py a b c vmin vmax [integer]` | hyperplane system for type 3^a 2^b 1^c extended by the counts of triples and 4-subsets of points, over the rationals or, with the option `integer`, over the integers (exact branch and bound; one value of v can take several minutes). Remark rem_hyperplane_system: for 3^1 2^11 1^5 and 3^2 2^9 1^5 there is no integer solution for 13 <= v <= 3a+2b+c, and an integer solution for v=12 |
| `check_types_small.py` | Theorem thm_types_8div_small: every type with 7m3+3m2+m1=n, n in {15,16,30,31,32,45..51}, is derived from a realizable type of Table table_types_small or becomes an excluded type of this table |
| `filter_projective.py RAW_DIR OUT_DIR n k...` | writes the projective codes of the LinCode files `n_k_8.2` in RAW_DIR to OUT_DIR, after checking that all weights are divisible by 8 |
| `lincode_counts.py DATA_DIR n d k...` | numbers of projective d-divisible `[n,k]_2` codes in the LinCode files |
| `partition_ilp.py DATA_DIR n k... [a,b,c ...]` | partition integer linear program of Appendix app_sec5_ilp for all projective 8-divisible `[n,k]_2` codes, default types of Lemmas lemma_n45 to lemma_n50. Input files: projective codes only (see `filter_projective.py`) |

## Lemma lemma_n64 (n=64, type 3^6 2^5 1^7)
| file | statement |
|---|---|
| `n64_weight8.py` | the hyperplane system is infeasible for v=7, and for 8<=v<=35 without the columns of hyperplanes with S(H)=56 |
| `lincode_counts.py DATA_DIR 21 4 6 7 8 9` | 2, 7, 9, 6 projective 4-divisible `[21,k]_2` codes for k=6..9 (files `21_k_4.2`) |
| `lincode_counts.py DATA_DIR 14 4 4 5 6` | no projective 4-divisible `[14,4]_2` and `[14,5]_2` code, one `[14,6]_2` code (files `14_k_4.2`) |
| `n64_p5_density.py DATA_DIR` | case p=5: rho >= 77/128 > 9/16 for all 24 sets R and all planes pi containing a line of R |

The raw files for the dimensions that carry no code are not part of the archive: for `[21,10]_2` and for `[14,7]_2` the statements of the paper (no projective 4-divisible code) rest on LinCode runs whose output files are not included.

## raw/ and data/
- `raw/lincode_raw.tar.xz` (3 MB, 80 MB unpacked, `tar xJf`) contains the LinCode output files `n_k_d.2` that the scripts read: `14_k_4.2` (k=4,5,6), `21_k_4.2` (k=5,...,9), and `n_k_8.2` for n = 45,...,50 (all k for which codes exist). The name `n_k_d.2` stands for the enumeration of the `[n,k]_2` codes (up to equivalence) whose weights are all divisible by d.
  `raw/MANIFEST_raw.txt` lists for each file the number of codes, the number of projective codes, the size, and the SHA-256 checksum.
  If several LinCode runs with different settings existed for the same file name, the file with the largest number of codes was kept.
  For n=49 the runs use the maximal weight 32, which is no restriction for projective codes since the weights 40 and 48 would give projective 4-divisible residuals of cardinality 9 and 1, which do not exist. The same holds for n=50.
- `raw/lincode_raw_ternary.tar.xz` (the ternary files `n_k_3.3` and `n_k_9.3`) is described in the section `ternary/`.
- `data/` contains the projective 8-divisible `[n,k]_2` codes for n=46 to 50 in the LinCode format, one file `n_k_8.2` per dimension (`filter_projective.py` applied to `raw/`).
  The numbers of codes are 51, 856, 2973, 120, and 1 for n=46 to 50, in agreement with Table table_enumeration_8_div. The rows n <= 44 and n=51 of this table are taken from the literature (reference `projective_divisible_binary_codes` of the paper), and the rows 45 to 50 are reproduced here.
  `python3 lincode_counts.py data 46 8 8 9 10 11 12 13` and `python3 partition_ilp.py data 46 8 9 10 11 12 13 2,9,5` use these files; the latter finds no partition of type 3^2 2^9 1^5 for all 51 codes of length 46.
  For n=48, `python3 partition_ilp.py data 48 6 7 8 9 10 11 12 13 14 15` finds no partition of type 3^1 2^12 1^5 for any of the 2973 codes (Lemma lemma_n48). As a control, types 3^1 2^11 1^8 and 3^0 2^16 are found for 1 and 18 of these codes, respectively.
  For n=49, `python3 partition_ilp.py data 49 8 9 10 11 12 13` finds no partition of type 2^15 1^4 for any of the 120 codes (Lemma lemma_n49), and type 2^14 1^7 is found for the controls listed by the same call with the argument `0,14,7`.
  For n=50 the single code (weights 16^5 24^210 32^40, in agreement with the unique projective 8-divisible [50,8] code in the literature) has no partition of type 2^11 1^17 (Lemma lemma_n50), and type 2^10 1^20 is found with the argument `0,10,20`.

## types_60_70/
- `types60.py`: admissible types, building blocks (disjoint unions, field reductions, the cone construction C' = X u (P+X)), and the closure under derived types.
- `hits/`, `constructions_64_69.txt`: 8-divisible point sets in PG(v-1,2), v=7,8, found by the random symmetric-difference search of Appendix app_types_60_70, with their packings (a point set is an integer list, bit i is coordinate i).
  `verify_hits.py` and `verify_data.py` check that every set is 8-divisible (for all hyperplanes of the ambient space), that the parts are planes and lines, pairwise disjoint and contained in the set, and write the realized types to `verified_hits.json` and `data_types.json`.
- `status_table.py`: recomputes Table table_types_60_70 (realized types by the blocks, the sets above, and plane gluing; excluded types by the exact hyperplane system, Lemma lemma_n64, and derived types) and compares each row with the paper.

## examples/
`examples_small.tsv` and `examples_8div.tsv` contain the rows of Table table_examples_small and Table table_examples_8div. `verify_examples.py` checks for each row that the parts are pairwise disjoint, the type and the cardinality are as stated, the points span the stated dimension, and the set is 4-divisible resp. 8-divisible (all hyperplanes).

## p3/
- `check_digit_inequalities.py`: identities for digit-good patterns, the bound for (eq_p3_dagger) for p in {2,3} and small r (17 digit-good patterns with c_0>=1 for p=3, r=3, maximum 266/23 < 15), and further inequalities of the unified appendix.
- `check_p3_C1_C2.py`: inequalities (eq_p3_C1) and (eq_p3_C2) for r in {3,4}; the only failure is (eq_p3_C2) for r=4 and the pattern (2,0,2,0,2).
- `lemma_p3_172.py`: exact rational check of the table in the proof of Lemma lemma_p3_172 (the values alpha and beta, the maximum nu, the polynomials psi).

## semigroups/
- `necessary_conditions.py`: Apery set and minimal generators of the semigroup of the necessary conditions (Lemmas lemma_exclusion, lemma_counting, lemma_moment, Theorem thm_digit_sum) for arbitrary (q,h,Delta) with Delta = p^a m'.
- `apery_formula_lib.py`: Apery set of A_q^h(h+j), the formula (eq_apery_qhj), and the set G_q^{h,j}.
- The three `check_*.py` scripts compare these computations with the statements of the paper, see the overview.

## ternary/ and raw files for q=3
- `raw/lincode_raw_ternary.tar.xz` (27 KB, `tar xJf`) contains the 121 non-empty LinCode output files `n_k_3.3` (3-divisible, n <= 13) and `n_k_9.3` (9-divisible, n <= 44); `raw/MANIFEST_raw_ternary.txt` lists number of codes, size and SHA-256 of each file. The file `n_k_d.3` contains the `[n,k]_3` codes (up to equivalence) whose weights are all divisible by d. Cells of the tables with no code correspond to empty files and are not included.
- `ternary/lincode3.py`: reading of the files, weights, rank and an isomorphism invariant (weight spectrum and, for each column, the weights of the codewords vanishing on it).
- `ternary/check_lincode3.py DATA_DIR`: checks all 31 + 90 cells of the two tables (length, dimension, rank, no zero column, divisibility, distinct codes by invariant and |AUT|) and the column sums. The files for k=5 miss one class for n=39 and one for n=42, in agreement with the table entries 41 and 44 and the column sums 127 and 130: the missing classes are the 5-dimensional subcodes of the 6-dimensional codes of the same length without zero column that are not in the file `n_5_9.3`. They are recomputed by the script and stored in `ternary/k5_reconstructed.txt` (generator matrices in the LinCode format).
- `ternary/exact_canonical.py DATA_DIR n...`: decides for every code of the files n_k_9.3 (and for the two reconstructed 5-dimensional codes) whether its multiset of points is a sum of planes, 3-fold lines and 9-fold points, by an exhaustive search (the smallest remaining point is covered by a 9-fold point, a 3-fold line or a plane contained in the remaining support). Runtime about 2 minutes. The numbers are exact: 46 of the 127 codes of length 39 are canonical, and all codes of lengths 9, 12, 13, 18, 21, 22, 24, 25, 26, 31, 34, 35 and 44 are canonical; they agree with the sampled numbers of `canonical_codes.py`.
- `ternary/canonical_codes.py DATA_DIR SAMPLES SEED n...`: sums of planes (13 points), 3-fold lines (4 points with multiplicity 3) and 9-fold points in random relative positions, sorted into classes by the invariant, and comparison with the files. The numbers found are lower bounds because only finitely many positions are sampled. With 20000 samples per (a,b,c) and seed 1 (about 5 minutes) the log shows 46 classes for n=39 (k=2,...,9: 3, 10, 8, 8, 9, 5, 2, 1), all of them occur in the files; for n = 9, 12, 13, 18, 21, 22, 24, 25, 26, 31, 34, 35, 44 the canonical classes are as many as the table entry for every k, i.e., every 9-divisible code of these lengths is canonical. Fewer samples can miss classes (5000 samples find 61 of the 62 classes for n=44).
- `ternary/check_app_sec3.py DATA_DIR`: the three matrices of Appendix app_sec3 (n=9 with k=3, n=10 with k=3 and k=4) and the projective two-weight codes for (n,k)=(10,4), (11,5).

## families/
`nsets.py q h l [time limit]` computes the necessary minimal generators for Delta = q^l, searches an integer combination of the moves of `tcalc.py` (the types of Lemma lemma_moves and Lemma lemma_moves_general) for each of them, builds the corresponding multiset of (h-1)-spaces with `realize.py` (arithmetic of `lib8.py` for all prime powers q), and computes all hyperplane weights.
`run_table_N_sets.sh` runs the rows with status "computer" of Table table_N_sets. `compare.py` computes the necessary lengths per residue class, `fam.py` contains the explicit families (Theorems thm_C, thm_plus_q2, Proposition prop_ring_family), and `check_table_few_weight.py` builds the families of Table table_few_weight and compares length, minimum distance and weight enumerator with the table rows.

The sub-runs of `qh2/` and `families/` write to `qh2/logs/` and `families/logs/`, which contain the reference copies; the combined logs are `expected_logs/qh2_all.log` and `expected_logs/families_all.log`.

## qh2/
`run_f2.py q h` builds the multisets of Proposition prop_qh2_f2 for all (a,b) and q prime, `run_f2_gfq.py q` does this for h=3 and arbitrary prime power q by GF(q) table arithmetic (q=4: several minutes), `run_pack.py q h b` those of Proposition prop_qh2_packing (the configuration of subspaces is found by an integer linear program and verified), `run_qh.py qh2|qh3 q h` the multisets of Corollary cor_qh3 for j=2 resp. j=3.
Every line of the logs shows the length n, whether n equals the predicted length, whether the point multiset equals the type, whether all hyperplane weights are divisible by q^{h+2} (resp. q^{h+3}), and the weight distribution as pairs (weight / q^{h+2}, number of hyperplanes).

## cone/
`cone_bookkeeping.py` checks Lemma lemma_cone_family: the units (1) to (6) add up to the multiset of points of type T_j for random admissible parameters (j <= 5, q <= 7). `cor_qh3_c.py` checks y_B, y_AB >= 0 for the explicit parameters of Corollary cor_qh3(c) with g=1 and searches the parameters for g=2.

## coprime/ (Appendix D.3: sets N_q^{Delta,h} for Delta not a power of p)
- `anc_coprime_N_sets.txt`: for each parameter (q,h,Delta) the minimal generators of the semigroup of necessary conditions and the status.
- `anc_coprime_examples.txt`: multisets of subspaces (multiplicity and reduced echelon basis) that realize the lengths found by integer linear programming.
- `verify_anc.py` (with `gf.py`): rebuilds the subspaces from the bases and verifies the cardinality and the congruence of the point coverage modulo Delta, `python3 verify_anc.py` in the directory.
- `anc_solids_n38_PG6_2.txt`, `verify_25_38.py`: the 38 solids of Proposition prop_25_38 and the construction of the 25 solids, with all hyperplane weights.

## spreads/
`line_spreads_PG52.py normal` is the exhaustive search of the normal line spreads of PG(5,2) through two fixed skew lines. A line spread satisfies (ii) of Proposition prop_line_spreads_PG52 if and only if it is normal. The script also counts the Desarguesian spreads through two skew lines from the group orders.

## Computations that are not part of the archive
- The enumerations behind Tables table_3_divisible and table_9_divisible are LinCode runs (reference `bouyukliev2021computer` of the paper); their output files are in `raw/lincode_raw_ternary.tar.xz` and are checked by `ternary/`. The classification itself (that the files contain all codes) is the result of LinCode and not recomputed. The canonical codes explain only a part of the tables, the remaining codes are known from LinCode alone.
- The enumerations of the projective 8-divisible codes of lengths n <= 44 and n=51 (Table table_enumeration_8_div) are taken from the reference `projective_divisible_binary_codes` of the paper. The rows for n=45 to 50 are reproduced from `raw/`.
- Table table_few_weight lists the weight enumerators given by Remark rem_type_weights for the families of Section 4. Explicit instances of these families are verified by `families/`, `qh2/`, and `coprime/`.
- The hand proofs of Appendix app_sec5_8div compute with the equations stated there and are not reproduced by a script. The existence and non-existence statements for the types with n <= 51 that they support are covered by `check_types_small.py`, `partition_ilp.py`, and the hyperplane systems.
