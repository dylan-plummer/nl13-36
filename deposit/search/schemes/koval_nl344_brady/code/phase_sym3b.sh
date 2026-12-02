#!/bin/sh
# NL344-1 phase A continued (engine 3 CP-SAT, 60 s per class): L33 classes 13..78, then all BR68 classes.
S=/scratch/nl344_2026_11_25; PY="/opt/ortools-venv/bin/python3 -I"; G="sh $S/code/guard.sh 5"; D=$S/data; L=$S/logs; C=$S/code
export MAXV=1500
$G $L/s3T_cpsat_L33_b.log $PY $C/sym_layer3.py $D/hosts.npz L33_3 -12 -3 -4 $D/subs_L33_3.txt cpsat 1000 60 13 78
$G $L/s3T_cpsat_BR68.log $PY $C/sym_layer3.py $D/hosts.npz BR68_1 -12 -4 -3 $D/subs_BR68_1.txt cpsat 1000 60
echo done > $L/sym3b.done
