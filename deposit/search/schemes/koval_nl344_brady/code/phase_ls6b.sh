#!/bin/sh
# NL344-1 planted infeasible with pairwise work: LS6_cov (every cell on a transversal, 32 transversals) and LS6_rnd.
# Tarry: no Latin square of order 6 has an orthogonal mate => no LS1(6) inside J-I-B. Engines 1 and 3 over all
# subgroup classes of Aut(B), including the trivial group (= the full no-symmetry problem at n = 6).
S=/scratch/nl344_2026_11_25; PY="/opt/ortools-venv/bin/python3 -I"; G="sh $S/code/guard.sh 5"; D=$S/data; L=$S/logs; C=$S/code
for K in LS6_cov LS6_rnd; do
$G $L/aut_$K.log $PY $C/aut_hosts.py $D/split445_small2.npz $K $D/aut_$K.npz
$G $L/dump_$K.log $PY $C/dump_gens.py $D/aut_$K.npz $K $D/autgens_$K.txt
printf 'NPTS := 36;; INF := "%s";; OUTF := "%s";;\nRead("%s");\n' $D/autgens_$K.txt $D/subs_$K.txt $C/aut_subgroups_n.g > $D/run_sub_$K.g
$G $L/subs_$K.log gap -q -o 4g $D/run_sub_$K.g
$G $L/symI_${K}_e1.log $PY $C/sym_layer.py $D/split445_small2.npz $K 6 3 1 $D/subs_$K.txt 1000000 600
$G $L/symI_${K}_cpsat.log $PY $C/sym_layer3.py $D/split445_small2.npz $K 6 3 1 $D/subs_$K.txt cpsat 1000 600
$G $L/symI_${K}_scip.log $PY $C/sym_layer3.py $D/split445_small2.npz $K 6 3 1 $D/subs_$K.txt scip 1000 600
done
echo done > $L/ls6b.done
