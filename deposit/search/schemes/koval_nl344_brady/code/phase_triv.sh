#!/bin/sh
# NL344-1: engine 1 (linear identity + symmetric U, all solutions, then exact srg test) with the TRIVIAL group:
# control n = 4 (must give 72 splits = MAC = full edge model), then BR68_1 (both orientations) and L33_3.
S=/scratch/nl344_2026_11_25; PY="/opt/ortools-venv/bin/python3 -I"; G="sh $S/code/guard.sh 5"; D=$S/data; L=$S/logs; C=$S/code
$G $L/triv16.log $PY $C/trivial_group.py 16 $D/triv16.txt
$G $L/triv144.log $PY $C/trivial_group.py 144 $D/triv144.txt
$G $L/e1triv_n4.log $PY $C/sym_layer.py $D/small.npz GF16_C0 -4 -1 -1 $D/triv16.txt 1000000 1800
$G $L/e1triv_BR68_434.log $PY $C/sym_layer.py $D/hosts.npz BR68_1 -12 -4 -3 $D/triv144.txt 1000 1800
$G $L/e1triv_L33.log $PY $C/sym_layer.py $D/hosts.npz L33_3 -12 -3 -4 $D/triv144.txt 1000 1200
echo done > $L/triv.done
