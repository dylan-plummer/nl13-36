#!/bin/sh
# usage: run_gap.sh <script.g> <log>
S=/scratch/nl344_2026_11_25
exec sh $S/code/guard.sh 5 $2 gap -q -o 4g $1
