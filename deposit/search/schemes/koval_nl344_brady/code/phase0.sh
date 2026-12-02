#!/bin/sh
# NL344-1 phase 0: controls. Signed convention: NL_g(n) = LS_{-g}(-n) (nl_selftest.py). One process at a time.
S=/scratch/nl344_2026_11_25; PY="/opt/ortools-venv/bin/python3 -I"; G="sh $S/code/guard.sh 5"
D=$S/data; L=$S/logs; C=$S/code
step() { echo "$(date -u +%H:%M:%S) step $1" >> $L/phase0.progress; }
# n = 4 Clebsch (1,1,1)
step n4_cand; $G $L/c_n4.log $PY $C/cand_run.py $D/small.npz GF16_C0 -4 -1 -1 all 600 $D/cand_n4.npz
step n4_dfs2; $G $L/d_n4.log $PY $C/cand_dfs2_run.py $D/small.npz GF16_C0 -4 -1 -1 all $C/cand_dfs2 $D/cand_n4.npz $D/dfs2_n4.npz
step n4_mac;  $G $L/m_n4.log $PY $C/csp_mac.py $D/cand_n4.npz -4 -1 -1 1000000 3600 $D/m_n4 $D/small.npz GF16_C0
step n4_sat;  $G $L/s_n4.log $PY $C/csp_cpsat.py $D/cand_n4.npz -4 -1 -1 600 1 $D/s_n4 $D/small.npz GF16_C0
step n4_full; $G $L/f_n4.log $PY $C/full_model.py $D/small.npz GF16_C0 5 0 2 5 0 2 3600 $D/f_n4_sols.npz
step n4_cmp;  $G $L/x_n4.log $PY $C/compare_sols.py $D/m_n4_sols.npz $D/f_n4_sols.npz $D/aut_small.npz GF16_C0
# n = 9: hosts C0 (2,2,4), C0 (2,4,2), C0+C1 (4,2,2), C0+C2 = Paley (4,2,2)
for T in "GF81_C0 -2 -2 224" "GF81_C0 -2 -4 242" "GF81_C01 -4 -2 C01_422" "GF81_C02 -4 -2 C02_422"; do
set -- $T; K=$1; MB=$2; MU=$3; TAG=$4
step n9_${TAG}_cand; $G $L/c_n9_${TAG}.log $PY $C/cand_run.py $D/small.npz $K -9 $MB $MU all 600 $D/cand_n9_${TAG}.npz
step n9_${TAG}_dfs2; $G $L/d_n9_${TAG}.log $PY $C/cand_dfs2_run.py $D/small.npz $K -9 $MB $MU 0,1,40 $C/cand_dfs2 $D/cand_n9_${TAG}.npz $D/dfs2_n9_${TAG}.npz
step n9_${TAG}_mac;  $G $L/m_n9_${TAG}.log $PY $C/csp_mac.py $D/cand_n9_${TAG}.npz -9 $MB $MU 1000000 7200 $D/m_n9_${TAG} $D/small.npz $K
step n9_${TAG}_sat;  $G $L/s_n9_${TAG}.log $PY $C/csp_cpsat.py $D/cand_n9_${TAG}.npz -9 $MB $MU 1800 1 $D/s_n9_${TAG} $D/small.npz $K
step n9_${TAG}_orb;  $G $L/x_n9_${TAG}.log $PY $C/compare_sols.py $D/m_n9_${TAG}_sols.npz - $D/aut_small.npz $K
done
# planted infeasible (SPLIT445 cases, LS weights, through this copy of the code): no orthogonal mate of order 6
for K in LS6_rnd LS6_cyc LS6_cov; do
step ${K}_cand; $G $L/c_${K}.log $PY $C/cand_run.py $D/split445_small2.npz $K 6 3 1 all 600 $D/cand_${K}.npz
step ${K}_dfs2; $G $L/d_${K}.log $PY $C/cand_dfs2_run.py $D/split445_small2.npz $K 6 3 1 all $C/cand_dfs2 $D/cand_${K}.npz $D/dfs2_${K}.npz
step ${K}_mac;  $G $L/m_${K}.log $PY $C/csp_mac.py $D/cand_${K}.npz 6 3 1 1000 3600 $D/m_${K} $D/split445_small2.npz $K
step ${K}_sat;  $G $L/s_${K}.log $PY $C/csp_cpsat.py $D/cand_${K}.npz 6 3 1 3600 1 $D/s_${K} $D/split445_small2.npz $K
done
step done
