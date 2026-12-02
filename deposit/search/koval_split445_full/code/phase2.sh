#!/bin/sh
# SPLIT445-1 phase 2 (coordinator's cheap second confirmations, 25 Nov). Starts after phase1b wrote "done1b".
# One process at a time, load < 5, nice 19.
S=/scratch/split445_2026_11_24; PY="/opt/ortools-venv/bin/python3 -I"; G="sh $S/code/guard.sh 5"
D=$S/data; L=$S/logs; C=$S/code; W=$S/work
CAD=/scratch/cadical3/build/cadical; DT=$C/drat-trim
step() { echo "$(date -u +%H:%M:%S) step $1" >> $L/phase2.progress; }
while ! grep -q done1b $L/phase1.progress; do sleep 120; done
step start
$G $L/gcc_dt.log gcc -O2 -o $DT /scratch/cadical3/test/cnf/drat-trim.c
# (a1) modular certificates for the zero-candidate columns (and Z4 reps)
for H in X Z2 Z3 Z4; do
step modp_$H; $G $L/p_${H}544.log $PY $C/modp_cert.py $D/hosts.npz $H 12 5 4 reps:$D/aut.npz:$H 2,3,5,7,11,13 $L/p_${H}544_cert.txt
done
# (a2) SAT with sequential counters + DRAT checked by drat-trim; controls first (same code path)
step cnf_ctl; $G $L/n_ctl_X535.log $PY $C/cnf_col.py $D/hosts.npz X 12 5 3 0 $CAD $DT $W 300
step cnf_ctl8; $G $L/n_ctl_ag8.log $PY $C/cnf_col.py $D/small.npz AG8_0+AG8_1+AG8_2+AG8_3 8 4 2 0 $CAD $DT $W 300
step cnf_ctl6; $G $L/n_ctl_ls6.log $PY $C/cnf_col.py $D/small.npz LS6_rnd 6 3 1 3,0 $CAD $DT $W 300
for H in X Z2 Z3 Z4; do
step cnf_$H; $G $L/n_${H}544.log $PY $C/cnf_col.py $D/hosts.npz $H 12 5 4 reps:$D/aut.npz:$H $CAD $DT $W 300
done
# (b) Y: description of the 220 candidates; sub-model decisions (control on X (5,3,5) first)
step y_desc; $G $L/y_desc.log $PY $C/y_desc.py $D/hosts.npz $D/aut.npz $D/cand_Y544_rep.npz
step ysub_ctl; $G $L/ysub_ctl_X535.log $PY $C/y_sub.py $D/cand_X535.npz 12 5 3 40 1 none 600
for SEED in 1 2; do
step ysub_$SEED; $G $L/ysub_Y_$SEED.log $PY $C/y_sub.py $D/cand_Y544.npz 12 5 4 40 $SEED none 600
done
step done2
