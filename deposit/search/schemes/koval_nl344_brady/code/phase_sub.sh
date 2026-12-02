#!/bin/sh
S=/scratch/nl344_2026_11_25; PY="/opt/ortools-venv/bin/python3 -I"; G="sh $S/code/guard.sh 5"; D=$S/data; L=$S/logs; C=$S/code
for K in L33_3 BR68_1; do
$G $L/dump_$K.log $PY $C/dump_gens.py $D/aut.npz $K $D/autgens_$K.txt
printf 'INF := "%s";; OUTF := "%s";;\nRead("%s");\n' $D/autgens_$K.txt $D/subs_$K.txt $C/aut_subgroups.g > $D/run_sub_$K.g
$G $L/subs_$K.log gap -q -o 6g $D/run_sub_$K.g
done
echo done > $L/sub.done
