#!/bin/sh
# NL344-1 post phase: planted-infeasible + whole-matrix controls (phase_ls6.sh), SCIP second engine on the classes
# CP-SAT decided, then the whole-matrix engine on both targets (no symmetry assumed).
S=/scratch/nl344_2026_11_25; PY="/opt/ortools-venv/bin/python3 -I"; G="sh $S/code/guard.sh 5"; D=$S/data; L=$S/logs; C=$S/code
sh $C/phase_ls6.sh
export MAXV=1500
$G $L/s3T_scip_BR68_a.log $PY $C/sym_layer3.py $D/hosts.npz BR68_1 -12 -4 -3 $D/subs_BR68_1.txt scip 1 120 1 34
for R in "1 11" "16 16" "18 18" "23 23"; do set -- $R
$G $L/s3T_scip_L33_$1.log $PY $C/sym_layer3.py $D/hosts.npz L33_3 -12 -3 -4 $D/subs_L33_3.txt scip 1 120 $1 $2
done
$G $L/full_BR68.log $PY $C/full_target.py $D/hosts.npz BR68_1 -12 -4 -3 1800 1 $D/full_BR68 srg
$G $L/full_L33.log $PY $C/full_target.py $D/hosts.npz L33_3 -12 -3 -4 1800 1 $D/full_L33 srg
echo done > $L/post.done
