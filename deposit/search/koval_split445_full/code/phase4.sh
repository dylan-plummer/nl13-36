#!/bin/sh
# SPLIT445-1 phase 4: DFS2 + pairwise-difference rows ("v4") as second engine; control first; then Y checks.
S=/scratch/split445_2026_11_24; PY="/opt/ortools-venv/bin/python3 -I"; G="sh $S/code/guard.sh 5"
D=$S/data; L=$S/logs; C=$S/code
step() { echo "$(date -u +%H:%M:%S) step $1" >> $L/phase4.progress; }
step d4_ctl_X535; $G $L/d4_ctl_X535.log timeout 900 $PY $C/cand_dfs4_run.py $D/hosts.npz X 12 5 3 0 $C/cand_dfs2 $D/cand_X535.npz $D/dfs4_X535.npz
step d4_Z4_0; $G $L/d4_Z4544.log timeout 900 $PY $C/cand_dfs4_run.py $D/hosts.npz Z4 12 5 4 0 $C/cand_dfs2 $D/cand_Z4544_rep.npz $D/dfs4_Z4544.npz
step y_desc; $G $L/y_desc.log $PY $C/y_desc.py $D/hosts.npz $D/aut.npz $D/cand_Y544_rep.npz
step ysub_ctl; $G $L/ysub_ctl_X535.log $PY $C/y_sub.py $D/cand_X535.npz 12 5 3 40 1 none 600
for SEED in 1 2; do
step ysub_$SEED; $G $L/ysub_Y_$SEED.log $PY $C/y_sub.py $D/cand_Y544.npz 12 5 4 40 $SEED none 600
done
step done4
