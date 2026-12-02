#!/bin/sh
# SPLIT445-1 phase 3: DFS3 as second engine for the zero-candidate columns; controls first. Then Y checks.
S=/scratch/split445_2026_11_24; PY="/opt/ortools-venv/bin/python3 -I"; G="sh $S/code/guard.sh 5"
D=$S/data; L=$S/logs; C=$S/code
step() { echo "$(date -u +%H:%M:%S) step $1" >> $L/phase3.progress; }
step gcc3; $G $L/gcc3.log gcc -O2 -o $C/cand_dfs3 $C/cand_dfs3.c
step d3_ctl_X535; $G $L/d3_ctl_X535.log timeout 1200 $PY $C/cand_dfs3_run.py $D/hosts.npz X 12 5 3 0 $C/cand_dfs3 $D/cand_X535.npz $D/dfs3_X535.npz
step d3_ctl_Y544; $G $L/d3_ctl_Y544.log timeout 1200 $PY $C/cand_dfs3_run.py $D/hosts.npz Y 12 5 4 0 $C/cand_dfs3 $D/cand_Y544_rep.npz $D/dfs3_Y544.npz
step d3_Z4; $G $L/d3_Z4544.log timeout 1200 $PY $C/cand_dfs3_run.py $D/hosts.npz Z4 12 5 4 0 $C/cand_dfs3 $D/cand_Z4544_rep.npz $D/dfs3_Z4544.npz
for H in Z2 Z3; do
for Y0 in $(/opt/ortools-venv/bin/python3 -I -c "import numpy as np; print(' '.join(str(int(r)) for r in np.load('$D/aut.npz')['${H}_reps']))"); do
step d3_${H}_$Y0; $G $L/d3_${H}544_$Y0.log timeout 1800 $PY $C/cand_dfs3_run.py $D/hosts.npz $H 12 5 4 $Y0 $C/cand_dfs3 $D/cand_${H}544_rep.npz $D/dfs3_${H}544_$Y0.npz
done
done
step y_desc; $G $L/y_desc.log $PY $C/y_desc.py $D/hosts.npz $D/aut.npz $D/cand_Y544_rep.npz
step ysub_ctl; $G $L/ysub_ctl_X535.log $PY $C/y_sub.py $D/cand_X535.npz 12 5 3 40 1 none 600
for SEED in 1 2; do
step ysub_$SEED; $G $L/ysub_Y_$SEED.log $PY $C/y_sub.py $D/cand_Y544.npz 12 5 4 40 $SEED none 600
done
step done3
