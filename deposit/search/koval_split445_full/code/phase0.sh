#!/bin/sh
# SPLIT445-1 phase 0: controls, one process at a time, each step behind the load guard (max load 5).
S=/scratch/split445_2026_11_24; PY="/opt/ortools-venv/bin/python3 -I"; G="sh $S/code/guard.sh 5"
D=$S/data; L=$S/logs; C=$S/code
step() { echo "$(date -u +%H:%M:%S) step $1" >> $L/phase0.progress; }
# automorphism groups of the hosts
step aut;  $G $L/aut_hosts.log $PY $C/aut_hosts.py $D/hosts.npz X,Y,Z2,Z3,Z4 $D/aut.npz
# n = 8, type (4,2,3)
B8=AG8_0+AG8_1+AG8_2+AG8_3
step ag8_423_cand; $G $L/c_ag8_423.log $PY $C/cand_run.py $D/small.npz $B8 8 4 2 all 600 $D/cand_ag8_423.npz
step ag8_423_dfs2; $G $L/d_ag8_423.log $PY $C/cand_dfs2_run.py $D/small.npz $B8 8 4 2 all $C/cand_dfs2 $D/cand_ag8_423.npz $D/dfs2_ag8_423.npz
step ag8_423_mac;  $G $L/m_ag8_423.log $PY $C/csp_mac.py $D/cand_ag8_423.npz 8 4 2 100000 3600 $D/m_ag8_423 $D/small.npz $B8
step ag8_423_sat;  $G $L/s_ag8_423.log $PY $C/csp_cpsat.py $D/cand_ag8_423.npz 8 4 2 3600 1 $D/s_ag8_423 $D/small.npz $B8
# n = 8, type (3,3,3)
B8b=AG8_0+AG8_1+AG8_2
step ag8_333_cand; $G $L/c_ag8_333.log $PY $C/cand_run.py $D/small.npz $B8b 8 3 3 all 600 $D/cand_ag8_333.npz
step ag8_333_mac;  $G $L/m_ag8_333.log $PY $C/csp_mac.py $D/cand_ag8_333.npz 8 3 3 100000 3600 $D/m_ag8_333 $D/small.npz $B8b
step ag8_333_sat;  $G $L/s_ag8_333.log $PY $C/csp_cpsat.py $D/cand_ag8_333.npz 8 3 3 3600 1 $D/s_ag8_333 $D/small.npz $B8b
# n = 6 planted INFEASIBLE: Latin-square graph LS3(6) + LS1(6) = orthogonal mate (none, Tarry); and cyclic square
for K in LS6_rnd LS6_cyc; do
step ${K}_cand; $G $L/c_${K}_313.log $PY $C/cand_run.py $D/small.npz $K 6 3 1 all 600 $D/cand_${K}_313.npz
step ${K}_dfs2; $G $L/d_${K}_313.log $PY $C/cand_dfs2_run.py $D/small.npz $K 6 3 1 all $C/cand_dfs2 $D/cand_${K}_313.npz $D/dfs2_${K}_313.npz
step ${K}_mac;  $G $L/m_${K}_313.log $PY $C/csp_mac.py $D/cand_${K}_313.npz 6 3 1 1000 3600 $D/m_${K}_313 $D/small.npz $K
step ${K}_sat;  $G $L/s_${K}_313.log $PY $C/csp_cpsat.py $D/cand_${K}_313.npz 6 3 1 3600 1 $D/s_${K}_313 $D/small.npz $K
done
# n = 6 small positive: rook graph LS2(6) + LS1(6) = a Latin square
step rook6_cand; $G $L/c_rook6_214.log $PY $C/cand_run.py $D/small.npz ROOK6 6 2 1 all 600 $D/cand_rook6_214.npz
step rook6_mac;  $G $L/m_rook6_214.log $PY $C/csp_mac.py $D/cand_rook6_214.npz 6 2 1 5 3600 $D/m_rook6_214 $D/small.npz ROOK6
step rook6_sat;  $G $L/s_rook6_214.log $PY $C/csp_cpsat.py $D/cand_rook6_214.npz 6 2 1 3600 1 $D/s_rook6_214 $D/small.npz ROOK6
# n = 12 main control on B = X: (5,3,5) must re-find F = R+C+T, (5,5,3) must re-find Y
for T in "3 535" "5 553"; do
set -- $T; MU=$1; TAG=$2
step X${TAG}_cand; $G $L/c_X${TAG}_rep.log $PY $C/cand_run.py $D/hosts.npz X 12 5 $MU 0 3600 $D/cand_X${TAG}_rep.npz
step X${TAG}_expand; $G $L/e_X${TAG}.log $PY $C/expand_cand.py $D/hosts.npz X 12 5 $MU $D/aut.npz X $D/cand_X${TAG}_rep.npz $D/cand_X${TAG}.npz
step X${TAG}_cpsat_spot; $G $L/c_X${TAG}_spot.log $PY $C/cand_run.py $D/hosts.npz X 12 5 $MU 77,143 3600 $D/cand_X${TAG}_spot.npz
step X${TAG}_mac; $G $L/m_X${TAG}.log $PY $C/csp_mac.py $D/cand_X${TAG}.npz 12 5 $MU 100000 7200 $D/m_X${TAG} $D/hosts.npz X
step X${TAG}_sat; $G $L/s_X${TAG}.log $PY $C/csp_cpsat.py $D/cand_X${TAG}.npz 12 5 $MU 3600 1 $D/s_X${TAG} $D/hosts.npz X
done
for T in "3 535" "5 553"; do
set -- $T; MU=$1; TAG=$2
step X${TAG}_dfs2; $G $L/d_X${TAG}.log timeout 3600 $PY $C/cand_dfs2_run.py $D/hosts.npz X 12 5 $MU 0,77,143 $C/cand_dfs2 $D/cand_X${TAG}.npz $D/dfs2_X${TAG}.npz
done
step done
