#!/bin/sh
# SPLIT445-1 phase 0c: deeper planted INFEASIBLE (order-6 square with every cell on a transversal).
S=/scratch/split445_2026_11_24; PY="/opt/ortools-venv/bin/python3 -I"; G="sh $S/code/guard.sh 5"
D=$S/data; L=$S/logs; C=$S/code
step() { echo "$(date -u +%H:%M:%S) step $1" >> $L/phase0.progress; }
step ls6cov_build; $G $L/ls6_covered.log $PY $C/ls6_covered.py $D/small.npz $D/small2.npz
K=LS6_cov
step ${K}_cand; $G $L/c_${K}_313.log $PY $C/cand_run.py $D/small2.npz $K 6 3 1 all 600 $D/cand_${K}_313.npz
step ${K}_dfs2; $G $L/d_${K}_313.log $PY $C/cand_dfs2_run.py $D/small2.npz $K 6 3 1 all $C/cand_dfs2 $D/cand_${K}_313.npz $D/dfs2_${K}_313.npz
step ${K}_mac;  $G $L/m_${K}_313.log $PY $C/csp_mac.py $D/cand_${K}_313.npz 6 3 1 1000 3600 $D/m_${K}_313 $D/small2.npz $K
step ${K}_sat;  $G $L/s_${K}_313.log $PY $C/csp_cpsat.py $D/cand_${K}_313.npz 6 3 1 3600 1 $D/s_${K}_313 $D/small2.npz $K
step done0c
