#!/bin/sh
# NL344-1 symmetric-layer controls.
S=/scratch/nl344_2026_11_25; PY="/opt/ortools-venv/bin/python3 -I"; G="sh $S/code/guard.sh 5"
D=$S/data; L=$S/logs; C=$S/code
$G $L/grp16.log $PY $C/small_groups.py 2 1,1,0,0 3 $D/grp16.txt
$G $L/grp81.log $PY $C/small_groups.py 3 1,2,0,0 4 $D/grp81.txt
$G $L/sym_n4.log $PY $C/sym_layer.py $D/small.npz GF16_C0 -4 -1 -1 $D/grp16.txt 100000 600
$G $L/sym_n9_224.log $PY $C/sym_layer.py $D/small.npz GF81_C0 -9 -2 -2 $D/grp81.txt 100000 600
$G $L/sym_n9_242.log $PY $C/sym_layer.py $D/small.npz GF81_C0 -9 -2 -4 $D/grp81.txt 100000 600
$G $L/sym_n9_C01_422.log $PY $C/sym_layer.py $D/small.npz GF81_C01 -9 -4 -2 $D/grp81.txt 100000 600
$G $L/sym_n9_C02_422.log $PY $C/sym_layer.py $D/small.npz GF81_C02 -9 -4 -2 $D/grp81.txt 100000 600
$G $L/sym_cnt_n4.log $PY $C/inv_count.py $D/m_n4_sols.npz $D/grp16.txt 2
echo done >> $L/sym0.done
