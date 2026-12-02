#!/bin/sh
S=/scratch/nl344_2026_11_25
while [ ! -f $S/logs/csp.done ]; do sleep 60; done
sh $S/code/phase_triv.sh
