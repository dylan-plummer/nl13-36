#!/bin/sh
# NL344-1 n = 9 NL positive controls for the column route: hosts of NL_4(9) type, U = NL_2(9) (type (4,2,2)).
S=/scratch/nl344_2026_11_25; PY="/opt/ortools-venv/bin/python3 -I"; G="sh $S/code/guard.sh 5"; D=$S/data; L=$S/logs; C=$S/code
run() { K=$1; MB=$2; MU=$3; TAG=$4; KN=$5
$G $L/c_n9_${TAG}.log $PY $C/cand_run.py $D/small.npz $K -9 $MB $MU 0 1800 $D/cand_n9_${TAG}_rep.npz
$G $L/e_n9_${TAG}.log $PY $C/expand_cand.py $D/small.npz $K -9 $MB $MU $D/aut_small.npz $K $D/cand_n9_${TAG}_rep.npz $D/cand_n9_${TAG}.npz
$G $L/c_n9_${TAG}_spot.log $PY $C/cand_run.py $D/small.npz $K -9 $MB $MU 1,40 1800 $D/cand_n9_${TAG}_spot.npz
$G $L/x_n9_${TAG}_spot.log $PY $C/cmp_cols.py $D/cand_n9_${TAG}.npz $D/cand_n9_${TAG}_spot.npz 1,40
$G $L/d_n9_${TAG}.log timeout 1800 $PY $C/cand_dfs2_run.py $D/small.npz $K -9 $MB $MU 0 $C/cand_dfs2 $D/cand_n9_${TAG}.npz $D/dfs2_n9_${TAG}.npz
$G $L/m_n9_${TAG}.log $PY $C/csp_mac.py $D/cand_n9_${TAG}.npz -9 $MB $MU 1000000 3600 $D/m_n9_${TAG} $D/small.npz $K
$G $L/s_n9_${TAG}.log $PY $C/csp_cpsat.py $D/cand_n9_${TAG}.npz -9 $MB $MU 1800 1 $D/s_n9_${TAG} $D/small.npz $K
$G $L/x_n9_${TAG}.log $PY $C/compare_sols.py $D/m_n9_${TAG}_sols.npz - $D/aut_small.npz $K
$G $L/k_n9_${TAG}.log $PY $C/known_in.py $D/m_n9_${TAG}_sols.npz $D/small.npz $KN
}
run GF81_C01 -4 -2 C01_422 GF81_C2,GF81_C3
run GF81_C02 -4 -2 C02_422 GF81_C1,GF81_C3
echo done > $L/n9col.done
