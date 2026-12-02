#!/bin/sh
# NL344-1: when phase_post.sh reaches the whole-matrix target runs (engine failed its n = 9 control), stop them
# (own PIDs only, by PID) and start phase_scip2.sh instead. Runs inside srg-queue.
S=/scratch/nl344_2026_11_25
while [ ! -f $S/logs/full_BR68.log ]; do sleep 10; done
sleep 3
P=$(pgrep -f "sh $S/code/phase_post.sh")
F=$(pgrep -f "full_target.py $S/data/hosts.npz")
echo "killing post=$P full=$F" > $S/logs/switch.log
[ -n "$P" ] && kill $P
[ -n "$F" ] && kill $F
sleep 2
sh $S/code/phase_scip2.sh
