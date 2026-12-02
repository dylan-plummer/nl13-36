#!/bin/sh
# NL344-1 full layer on BR68_1 (no symmetry): transport the column-0 candidates along verified Aut(B) generators,
# compare with the directly enumerated columns 1, 77, then MAC (csp_mac.py) and CP-SAT support encoding (csp_cpsat.py).
S=/scratch/nl344_2026_11_25; PY="/opt/ortools-venv/bin/python3 -I"; G="sh $S/code/guard.sh 5"; D=$S/data; L=$S/logs; C=$S/code
for T in "-3 434" "-4 443"; do set -- $T; MU=$1; TAG=$2
$G $L/exp_BR68_${TAG}.log $PY $C/extract_rep.py $D/col_BR68_${TAG}.npz 0 $D/col_BR68_${TAG}_rep.npz
$G $L/exp2_BR68_${TAG}.log $PY $C/expand_cand.py $D/hosts.npz BR68_1 -12 -4 $MU $D/aut.npz BR68_1 $D/col_BR68_${TAG}_rep.npz $D/cand_BR68_${TAG}.npz
$G $L/cmp_BR68_${TAG}.log $PY $C/cmp_cols.py $D/cand_BR68_${TAG}.npz $D/col_BR68_${TAG}.npz 1,77
$G $L/mac_BR68_${TAG}.log $PY $C/csp_mac.py $D/cand_BR68_${TAG}.npz -12 -4 $MU 1000000 3600 $D/mac_BR68_${TAG} $D/hosts.npz BR68_1
$G $L/sat_BR68_${TAG}.log $PY $C/csp_cpsat.py $D/cand_BR68_${TAG}.npz -12 -4 $MU 1800 1 $D/sat_BR68_${TAG} $D/hosts.npz BR68_1
done
echo done > $L/csp.done
