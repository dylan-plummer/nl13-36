#!/bin/sh
# Reproduce the two scheme searches (Python 3 with NumPy and OR-Tools; GAP for the exports).
# 1. Group data:   gap -q run_export.g      (writes groups/g144_*.txt; mkdir groups first)
#                  gap -q orbital_groups.g  (writes hgroups/, already included)
#                  gap -q l33_subs.g        (writes hgroups_l33/, already included)
# 2. Cayley schemes over all 197 groups of order 144 (cyclic A <= Aut(G) of order 2..36, cells with > 90 classes skipped):
#      LS type (4,4,5):  python3 amorphic_cayley.py groups/g144_I.txt 12 4,4,5 120 2 90
#      NL type (3,4,4):  AMORPHIC_KIND=NL python3 amorphic_cayley.py groups/g144_I.txt 12 3,4,4 120 2 90
# 3. Orbital colorings of prescribed groups H on 144 points:
#      LS (4,4,5): python3 amorphic_orbital.py FILE 12 4,4,5 300 2   for FILE in orbital445_list.txt
#      NL (3,4,4): AMORPHIC_KIND=NL python3 amorphic_orbital.py FILE 12 3,4,4 300 2   for FILE in hgroups_l33/*.json hgroups/*.json
set -e
cd "$(dirname "$0")"
mkdir -p out
ls groups/g144_*.txt | while read f; do python3 amorphic_cayley.py "$f" 12 4,4,5 120 2 90; done > out/cayley445.log
ls groups/g144_*.txt | while read f; do AMORPHIC_KIND=NL python3 amorphic_cayley.py "$f" 12 3,4,4 120 2 90; done > out/cayleyNL344.log
while read f; do python3 amorphic_orbital.py "$f" 12 4,4,5 300 2; done < orbital445_list.txt > out/orbital445.log
ls hgroups_l33/*.json hgroups/*.json | while read f; do AMORPHIC_KIND=NL python3 amorphic_orbital.py "$f" 12 3,4,4 300 2; done > out/orbitalNL344.log
