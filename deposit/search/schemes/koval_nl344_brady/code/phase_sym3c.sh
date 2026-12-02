#!/bin/sh
# NL344-1: engine 3 (CP-SAT, 60 s/class) on every subgroup class of Aut(BR68_1), then the LS6/full controls.
S=/scratch/nl344_2026_11_25; PY="/opt/ortools-venv/bin/python3 -I"; G="sh $S/code/guard.sh 5"; D=$S/data; L=$S/logs; C=$S/code
export MAXV=1500
$G $L/s3T_cpsat_BR68.log $PY $C/sym_layer3.py $D/hosts.npz BR68_1 -12 -4 -3 $D/subs_BR68_1.txt cpsat 1000 60
echo done > $L/sym3c.done
sh $C/phase_ls6.sh
