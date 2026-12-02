#!/bin/sh
# SPLIT445-1 phase 5: Y stabiliser orbits; SCIP MIP as independent second engine for the zero-candidate columns
# (controls first: counts by no-good cuts must reproduce 12 / 10 / 2 / 20 and the planted empty column).
S=/scratch/split445_2026_11_24; PY="/opt/ortools-venv/bin/python3 -I"; G="sh $S/code/guard.sh 5"
D=$S/data; L=$S/logs; C=$S/code
step() { echo "$(date -u +%H:%M:%S) step $1" >> $L/phase5.progress; }
while ! grep -q done4 $L/phase4.progress; do sleep 60; done
step y_stab; $G $L/y_stab.log $PY $C/y_stab.py $D/aut.npz $D/cand_Y544_rep.npz
step mip_ctl; $G $L/mip_ctl_X535.log $PY $C/mip_col.py $D/hosts.npz X 12 5 3 0 600 count
step mip_ctl8; $G $L/mip_ctl_ag8.log $PY $C/mip_col.py $D/small.npz AG8_0+AG8_1+AG8_2+AG8_3 8 4 2 0 600 count
step mip_ctl6; $G $L/mip_ctl_ls6.log $PY $C/mip_col.py $D/small.npz LS6_rnd 6 3 1 3,0 600 count
step mip_ctlZ4; $G $L/mip_ctl_Z4_7.log $PY $C/mip_col.py $D/hosts.npz Z4 12 5 4 7 600 count
for H in X Z2 Z3 Z4; do
step mip_$H; $G $L/mip_${H}544.log $PY $C/mip_col.py $D/hosts.npz $H 12 5 4 reps:$D/aut.npz:$H 900
done
step done5
