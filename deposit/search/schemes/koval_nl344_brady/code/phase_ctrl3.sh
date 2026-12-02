#!/bin/sh
S=/scratch/nl344_2026_11_25; PY="/opt/ortools-venv/bin/python3 -I"; G="sh $S/code/guard.sh 5"; D=$S/data; L=$S/logs; C=$S/code
for E in cpsat scip; do
$G $L/s3_${E}_n4.log $PY $C/sym_layer3.py $D/small.npz GF16_C0 -4 -1 -1 $D/grp16.txt $E 100000 600
$G $L/s3_${E}_n9_224.log $PY $C/sym_layer3.py $D/small.npz GF81_C0 -9 -2 -2 $D/grp81.txt $E 100000 900
$G $L/s3_${E}_n9_C01.log $PY $C/sym_layer3.py $D/small.npz GF81_C01 -9 -4 -2 $D/grp81.txt $E 100000 600
$G $L/s3_${E}_n9_C02.log $PY $C/sym_layer3.py $D/small.npz GF81_C02 -9 -4 -2 $D/grp81.txt $E 100000 600
done
echo done > $L/ctrl3.done
