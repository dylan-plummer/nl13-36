#!/bin/sh
# NL344-1 phase A: symmetric layer on the targets.
S=/scratch/nl344_2026_11_25; PY="/opt/ortools-venv/bin/python3 -I"; G="sh $S/code/guard.sh 5"; D=$S/data; L=$S/logs; C=$S/code
$G $L/reg.log $PY $C/reg_groups.py $D/regular_groups.npz $D
for K in BR182_1 BR182_2 BR182_3; do
$G $L/symA_cay_$K.log $PY $C/sym_layer.py $D/hosts.npz $K -12 -3 -4 $D/reg_$K.txt 1000000 1800
done
for K in BR68_1 BR126_1; do
$G $L/symA_cay_$K.log $PY $C/sym_layer.py $D/hosts.npz $K -12 -4 -3 $D/reg_$K.txt 1000000 1800
done
$G $L/symA_L33.log $PY $C/sym_layer.py $D/hosts.npz L33_3 -12 -3 -4 $D/subs_L33_3.txt 100000 300
$G $L/symA_BR68.log $PY $C/sym_layer.py $D/hosts.npz BR68_1 -12 -4 -3 $D/subs_BR68_1.txt 100000 300
echo done > $L/symA.done
