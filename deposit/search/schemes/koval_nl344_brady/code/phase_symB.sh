#!/bin/sh
# NL344-1 phase A (rerun with both engines, var threshold): symmetric layer on targets over subgroup classes of Aut.
S=/scratch/nl344_2026_11_25; PY="/opt/ortools-venv/bin/python3 -I"; G="sh $S/code/guard.sh 5"; D=$S/data; L=$S/logs; C=$S/code
export MAXV=350
$G $L/symB_L33_cpsat.log $PY $C/sym_layer.py $D/hosts.npz L33_3 -12 -3 -4 $D/subs_L33_3.txt 100000 120
$G $L/symB_BR68_cpsat.log $PY $C/sym_layer.py $D/hosts.npz BR68_1 -12 -4 -3 $D/subs_BR68_1.txt 100000 120
$G $L/symB_L33_dfs2.log $PY $C/sym_layer2.py $D/hosts.npz L33_3 -12 -3 -4 $D/subs_L33_3.txt 0 120
$G $L/symB_BR68_dfs2.log $PY $C/sym_layer2.py $D/hosts.npz BR68_1 -12 -4 -3 $D/subs_BR68_1.txt 0 120
echo done > $L/symB.done
