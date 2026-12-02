#!/bin/sh
# NL344-1 phase A (engine 3, srg built in): every subgroup class of Aut(host), both target hosts. CP-SAT first.
S=/scratch/nl344_2026_11_25; PY="/opt/ortools-venv/bin/python3 -I"; G="sh $S/code/guard.sh 5"; D=$S/data; L=$S/logs; C=$S/code
export MAXV=${MAXV:-1500}
$G $L/s3T_cpsat_L33.log $PY $C/sym_layer3.py $D/hosts.npz L33_3 -12 -3 -4 $D/subs_L33_3.txt cpsat 1000 ${TL:-180}
$G $L/s3T_cpsat_BR68.log $PY $C/sym_layer3.py $D/hosts.npz BR68_1 -12 -4 -3 $D/subs_BR68_1.txt cpsat 1000 ${TL:-180}
echo done > $L/sym3.done
