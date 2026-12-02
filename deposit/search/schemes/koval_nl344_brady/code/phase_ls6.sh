#!/bin/sh
# NL344-1 planted infeasible control for the sym engines: cyclic Latin square of order 6 (no transversal, hence no
# orthogonal mate): B = LS3(6) graph, U = LS1(6) (n = 6, mB = 3, mU = 1, LS weights). Every subgroup class of Aut(B)
# must be INFEASIBLE. Then the whole-matrix engine on the n = 4 / n = 9 positive controls.
S=/scratch/nl344_2026_11_25; PY="/opt/ortools-venv/bin/python3 -I"; G="sh $S/code/guard.sh 5"; D=$S/data; L=$S/logs; C=$S/code
$G $L/aut_ls6.log $PY $C/aut_hosts.py $D/split445_small2.npz LS6_cyc $D/aut_ls6.npz
$G $L/dump_ls6.log $PY $C/dump_gens.py $D/aut_ls6.npz LS6_cyc $D/autgens_LS6_cyc.txt
printf 'NPTS := 36;; INF := "%s";; OUTF := "%s";;\nRead("%s");\n' $D/autgens_LS6_cyc.txt $D/subs_LS6_cyc.txt $C/aut_subgroups_n.g > $D/run_sub_LS6.g
$G $L/subs_LS6.log gap -q -o 4g $D/run_sub_LS6.g
$G $L/symI_LS6_e1.log $PY $C/sym_layer.py $D/split445_small2.npz LS6_cyc 6 3 1 $D/subs_LS6_cyc.txt 100000 60
$G $L/symI_LS6_cpsat.log $PY $C/sym_layer3.py $D/split445_small2.npz LS6_cyc 6 3 1 $D/subs_LS6_cyc.txt cpsat 1000 60
$G $L/symI_LS6_scip.log $PY $C/sym_layer3.py $D/split445_small2.npz LS6_cyc 6 3 1 $D/subs_LS6_cyc.txt scip 1000 60
$G $L/full_n4.log $PY $C/full_target.py $D/small.npz GF16_C0 -4 -1 -1 600 1 $D/full_n4 srg
$G $L/full_n9_224.log $PY $C/full_target.py $D/small.npz GF81_C0 -9 -2 -2 1800 1 $D/full_n9_224 srg
echo done > $L/ls6.done
