#!/bin/sh
# NL344-1 full layer, priority order (replaces phase_col.sh / chain_*.sh). BR68_1 vertex-transitive => column 0 rep.
S=/scratch/nl344_2026_11_25; PY="/opt/ortools-venv/bin/python3 -I"; G="sh $S/code/guard.sh 5"; D=$S/data; L=$S/logs; C=$S/code
step() { echo "$(date -u +%H:%M:%S) $1" >> $L/col2.progress; }
for T in "-3 434" "-4 443"; do set -- $T; MU=$1; TAG=$2
if [ ! -f $D/col_BR68_${TAG}.npz ]; then step cand_$TAG; $G $L/col_BR68_${TAG}_cpsat.log $PY $C/cand_run.py $D/hosts.npz BR68_1 -12 -4 $MU 0 1800 $D/col_BR68_${TAG}.npz; fi
step scipcount_$TAG; $G $L/col_BR68_${TAG}_scipcount.log $PY $C/mip_col.py $D/hosts.npz BR68_1 -12 -4 $MU 0 1800 count
step extract_$TAG; $G $L/exp_BR68_${TAG}.log $PY $C/extract_rep.py $D/col_BR68_${TAG}.npz 0 $D/col_BR68_${TAG}_rep.npz
step expand_$TAG; $G $L/exp2_BR68_${TAG}.log $PY $C/expand_cand.py $D/hosts.npz BR68_1 -12 -4 $MU $D/aut.npz BR68_1 $D/col_BR68_${TAG}_rep.npz $D/cand_BR68_${TAG}.npz
[ "$TAG" = "434" ] && { step cmp_$TAG; $G $L/cmp_BR68_${TAG}.log $PY $C/cmp_cols.py $D/cand_BR68_${TAG}.npz $D/col_BR68_${TAG}.npz 1,77; }
step mac_$TAG; $G $L/mac_BR68_${TAG}.log $PY $C/csp_mac.py $D/cand_BR68_${TAG}.npz -12 -4 $MU 1000000 3600 $D/mac_BR68_${TAG} $D/hosts.npz BR68_1
step sat_$TAG; $G $L/sat_BR68_${TAG}.log $PY $C/csp_cpsat.py $D/cand_BR68_${TAG}.npz -12 -4 $MU 1800 1 $D/sat_BR68_${TAG} $D/hosts.npz BR68_1
done
step br126; $G $L/col_BR126_434_cpsat.log $PY $C/cand_run.py $D/hosts.npz BR126_1 -12 -4 -3 0 1800 $D/col_BR126_434.npz
step triv; sh $C/phase_triv.sh
step dfs2; $G $L/col_BR68_434_dfs2.log timeout 3600 $PY $C/cand_dfs2_run.py $D/hosts.npz BR68_1 -12 -4 -3 0 $C/cand_dfs2 $D/col_BR68_434.npz $D/col_BR68_434_dfs2.npz
step L33probe; $G $L/col_L33_probe.log $PY $C/probe_col.py $D/hosts.npz L33_3 -12 -3 -4 0 1000000 1800
step done; echo done > $L/col2.done
