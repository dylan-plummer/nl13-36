#!/bin/sh
# NL344-1 phase 0b: n = 9 controls at the orbit representative (all hosts vertex-transitive), transport, spot checks,
# second engine, MAC + CP-SAT CSP, Aut-orbit check, known splits; then the planted-infeasible n = 6 cases.
S=/scratch/nl344_2026_11_25; PY="/opt/ortools-venv/bin/python3 -I"; G="sh $S/code/guard.sh 5"
D=$S/data; L=$S/logs; C=$S/code
step() { echo "$(date -u +%H:%M:%S) step $1" >> $L/phase0b.progress; }
for T in ${N9CASES:-"GF81_C0 -2 -2 224 GF81_C1+GF81_C2" "GF81_C0 -2 -4 242 GF81_C1+GF81_C3" "GF81_C01 -4 -2 C01_422 GF81_C2" "GF81_C02 -4 -2 C02_422 GF81_C1"}; do
set -- $T; K=$1; MB=$2; MU=$3; TAG=$4; KN=$5
step n9_${TAG}_cand; $G $L/c_n9_${TAG}.log $PY $C/cand_run.py $D/small.npz $K -9 $MB $MU 0 3600 $D/cand_n9_${TAG}_rep.npz
step n9_${TAG}_exp;  $G $L/e_n9_${TAG}.log $PY $C/expand_cand.py $D/small.npz $K -9 $MB $MU $D/aut_small.npz $K $D/cand_n9_${TAG}_rep.npz $D/cand_n9_${TAG}.npz
step n9_${TAG}_spot; $G $L/c_n9_${TAG}_spot.log $PY $C/cand_run.py $D/small.npz $K -9 $MB $MU 1,40 3600 $D/cand_n9_${TAG}_spot.npz
step n9_${TAG}_dfs2; $G $L/d_n9_${TAG}.log timeout 3600 $PY $C/cand_dfs2_run.py $D/small.npz $K -9 $MB $MU 0,1,40 $C/cand_dfs2 $D/cand_n9_${TAG}.npz $D/dfs2_n9_${TAG}.npz
step n9_${TAG}_mac;  $G $L/m_n9_${TAG}.log $PY $C/csp_mac.py $D/cand_n9_${TAG}.npz -9 $MB $MU 1000000 7200 $D/m_n9_${TAG} $D/small.npz $K
step n9_${TAG}_sat;  $G $L/s_n9_${TAG}.log $PY $C/csp_cpsat.py $D/cand_n9_${TAG}.npz -9 $MB $MU 1800 1 $D/s_n9_${TAG} $D/small.npz $K
step n9_${TAG}_orb;  $G $L/x_n9_${TAG}.log $PY $C/compare_sols.py $D/m_n9_${TAG}_sols.npz - $D/aut_small.npz $K
step n9_${TAG}_known; $G $L/k_n9_${TAG}.log $PY $C/known_in.py $D/m_n9_${TAG}_sols.npz $D/small.npz $KN
done
for K in ${LS6:-LS6_rnd LS6_cyc LS6_cov}; do
step ${K}_cand; $G $L/c_${K}.log $PY $C/cand_run.py $D/split445_small2.npz $K 6 3 1 all 600 $D/cand_${K}.npz
step ${K}_dfs2; $G $L/d_${K}.log $PY $C/cand_dfs2_run.py $D/split445_small2.npz $K 6 3 1 all $C/cand_dfs2 $D/cand_${K}.npz $D/dfs2_${K}.npz
step ${K}_mac;  $G $L/m_${K}.log $PY $C/csp_mac.py $D/cand_${K}.npz 6 3 1 1000 3600 $D/m_${K} $D/split445_small2.npz $K
step ${K}_sat;  $G $L/s_${K}.log $PY $C/csp_cpsat.py $D/cand_${K}.npz 6 3 1 3600 1 $D/s_${K} $D/split445_small2.npz $K
done
step done
