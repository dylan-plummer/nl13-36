#!/bin/sh
# NL344-1 controls 2: second sym engine on the small controls; planted infeasible (cyclic Latin square of order 6, no
# transversal => no orthogonal mate => no LS1 split) through BOTH sym engines over all subgroup classes of its Aut;
# whole-matrix engine (full_target.py) on n = 4 and n = 9 (must FIND unseeded).
S=/scratch/nl344_2026_11_25; PY="/opt/ortools-venv/bin/python3 -I"; G="sh $S/code/guard.sh 5"; D=$S/data; L=$S/logs; C=$S/code
$G $L/sym2_n4.log $PY $C/sym_layer2.py $D/small.npz GF16_C0 -4 -1 -1 $D/grp16.txt 0 600
$G $L/sym2_n9_224.log $PY $C/sym_layer2.py $D/small.npz GF81_C0 -9 -2 -2 $D/grp81.txt 0 600
$G $L/sym2_n9_242.log $PY $C/sym_layer2.py $D/small.npz GF81_C0 -9 -2 -4 $D/grp81.txt 0 600
$G $L/sym2_n9_C01_422.log $PY $C/sym_layer2.py $D/small.npz GF81_C01 -9 -4 -2 $D/grp81.txt 0 600
$G $L/sym2_n9_C02_422.log $PY $C/sym_layer2.py $D/small.npz GF81_C02 -9 -4 -2 $D/grp81.txt 0 600
$G $L/aut_ls6.log $PY $C/aut_hosts.py $D/split445_small2.npz LS6_cyc $D/aut_ls6.npz
$G $L/dump_ls6.log $PY $C/dump_gens.py $D/aut_ls6.npz LS6_cyc $D/autgens_LS6_cyc.txt
printf 'NPTS := 36;; INF := "%s";; OUTF := "%s";;\nRead("%s");\n' $D/autgens_LS6_cyc.txt $D/subs_LS6_cyc.txt $C/aut_subgroups_n.g > $D/run_sub_LS6.g
$G $L/subs_LS6.log gap -q -o 4g $D/run_sub_LS6.g
$G $L/symI_LS6_cpsat.log $PY $C/sym_layer.py $D/split445_small2.npz LS6_cyc 6 3 1 $D/subs_LS6_cyc.txt 100000 120
$G $L/symI_LS6_dfs2.log $PY $C/sym_layer2.py $D/split445_small2.npz LS6_cyc 6 3 1 $D/subs_LS6_cyc.txt 0 120
$G $L/full_n4.log $PY $C/full_target.py $D/small.npz GF16_C0 -4 -1 -1 600 1 $D/full_n4 srg
$G $L/full_n9_224.log $PY $C/full_target.py $D/small.npz GF81_C0 -9 -2 -2 1800 1 $D/full_n9_224 srg
$G $L/full_n9_C02.log $PY $C/full_target.py $D/small.npz GF81_C02 -9 -4 -2 1800 1 $D/full_n9_C02 srg
echo done > $L/ctrl2.done
