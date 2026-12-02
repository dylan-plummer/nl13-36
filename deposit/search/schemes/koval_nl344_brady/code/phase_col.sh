#!/bin/sh
# NL344-1 full layer by columns (no symmetry assumed). Hosts are vertex-transitive, so one column decides emptiness.
# BR68_1 (NL_4 host): U = NL_3 (mB=-4, mU=-3) and U = NL_4 (mB=-4, mU=-4); columns 0, 1, 77. Three engines:
# CP-SAT enumeration, C DFS with exact RREF rows, SCIP. Then L33_3 column-count probe (U = NL_4) with a cap.
S=/scratch/nl344_2026_11_25; PY="/opt/ortools-venv/bin/python3 -I"; G="sh $S/code/guard.sh 5"; D=$S/data; L=$S/logs; C=$S/code
for T in "-3 434" "-4 443"; do set -- $T; MU=$1; TAG=$2
$G $L/col_BR68_${TAG}_cpsat.log $PY $C/cand_run.py $D/hosts.npz BR68_1 -12 -4 $MU 0,1,77 1800 $D/col_BR68_${TAG}.npz
$G $L/col_BR68_${TAG}_dfs2.log timeout 3600 $PY $C/cand_dfs2_run.py $D/hosts.npz BR68_1 -12 -4 $MU 0,1,77 $C/cand_dfs2 $D/col_BR68_${TAG}.npz $D/col_BR68_${TAG}_dfs2.npz
$G $L/col_BR68_${TAG}_scip.log $PY $C/mip_col.py $D/hosts.npz BR68_1 -12 -4 $MU 0,1,77 1800
done
$G $L/col_BR126_434_cpsat.log $PY $C/cand_run.py $D/hosts.npz BR126_1 -12 -4 -3 0 1800 $D/col_BR126_434.npz
$G $L/col_L33_probe.log $PY $C/probe_col.py $D/hosts.npz L33_3 -12 -3 -4 0 1000000 1800
echo done > $L/col.done
