#!/bin/sh
# NL344-1: SCIP (engine 3) on the classes CP-SAT left UNKNOWN or did not run, then the LS6 planted controls (ls6b).
S=/scratch/nl344_2026_11_25; PY="/opt/ortools-venv/bin/python3 -I"; G="sh $S/code/guard.sh 5"; D=$S/data; L=$S/logs; C=$S/code
export MAXV=1500
$G $L/e1_BR68.log $PY $C/sym_layer.py $D/hosts.npz BR68_1 -12 -4 -3 $D/subs_BR68_1.txt 100000 120 1 48
$G $L/e1_L33_b.log $PY $C/sym_layer.py $D/hosts.npz L33_3 -12 -3 -4 $D/subs_L33_3.txt 100000 120 14 23
echo done > $L/scip2.done
for K in 3 6 12; do $G $L/nearmiss_L33_$K.log $PY $C/nearmiss.py $D/hosts.npz L33_3 -12 -3 -4 $D/subs_L33_3.txt $K; done
sh $C/phase_ls6b.sh
