#!/bin/sh
# NL344-1: same-model NL positive controls for the column route (n = 9 hosts of NL_4 type, U = NL_2), then the
# remaining full-layer items.
S=/scratch/nl344_2026_11_25; PY="/opt/ortools-venv/bin/python3 -I"; G="sh $S/code/guard.sh 5"; D=$S/data; L=$S/logs; C=$S/code
step() { echo "$(date -u +%H:%M:%S) $1" >> $L/rest.progress; }
step diag; $G $L/diag_BR68_434.log $PY $C/diag_br68.py $D/cand_BR68_434.npz -12 -4 -3
$G $L/diag_BR68_443.log $PY $C/diag_br68.py $D/cand_BR68_443.npz -12 -4 -4
step n9col; sh $C/phase_n9col.sh
step br126; $G $L/col_BR126_434_cpsat.log $PY $C/cand_run.py $D/hosts.npz BR126_1 -12 -4 -3 0 1800 $D/col_BR126_434.npz
step L33probe; $G $L/col_L33_probe.log $PY $C/probe_col.py $D/hosts.npz L33_3 -12 -3 -4 0 1000000 1800
step triv; sh $C/phase_triv.sh
step done; echo done > $L/rest.done
