#!/bin/sh
# SPLIT445-1 phase 1b: TARGETS (5,4,4), trivial group, B in X, Y, Z2, Z3, Z4. Gate relaxed by the coordinator
# (25 Nov): every step waits only for 1-min load < 5 (guard.sh, poll 60 s). One process at a time, nice 19.
S=/scratch/split445_2026_11_24; PY="/opt/ortools-venv/bin/python3 -I"; G="sh $S/code/guard.sh 5"
D=$S/data; L=$S/logs; C=$S/code
step() { echo "$(date -u +%H:%M:%S) step $1" >> $L/phase1.progress; }
for H in ${HOSTS:-X Y Z2 Z3 Z4}; do
step ${H}_cand; $G $L/c_${H}544_rep.log $PY $C/cand_run.py $D/hosts.npz $H 12 5 4 reps:$D/aut.npz:$H 7200 $D/cand_${H}544_rep.npz
step ${H}_dfs2; $G $L/d_${H}544.log timeout 7200 $PY $C/cand_dfs2_run.py $D/hosts.npz $H 12 5 4 reps:$D/aut.npz:$H $C/cand_dfs2 $D/cand_${H}544_rep.npz $D/dfs2_${H}544_rep.npz
step ${H}_expand; $G $L/e_${H}544.log $PY $C/expand_cand.py $D/hosts.npz $H 12 5 4 $D/aut.npz $H $D/cand_${H}544_rep.npz $D/cand_${H}544.npz
step ${H}_mac; $G $L/m_${H}544.log $PY $C/csp_mac.py $D/cand_${H}544.npz 12 5 4 1000 7200 $D/m_${H}544 $D/hosts.npz $H
step ${H}_sat; $G $L/s_${H}544.log $PY $C/csp_cpsat.py $D/cand_${H}544.npz 12 5 4 3600 1 $D/s_${H}544 $D/hosts.npz $H
done
step done1b
