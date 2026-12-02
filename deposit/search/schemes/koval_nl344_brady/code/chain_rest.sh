#!/bin/sh
S=/scratch/nl344_2026_11_25
while ! grep -q VERDICT $S/logs/sat_BR68_443.log 2>/dev/null; do sleep 60; done
P=$(pgrep -f "sh $S/code/phase_col2.sh"); [ -n "$P" ] && kill $P
sleep 5
Q=$(pgrep -f "$S/code/cand_run.py $S/data/hosts.npz BR126_1"); [ -n "$Q" ] && kill $Q
sh $S/code/phase_rest.sh
