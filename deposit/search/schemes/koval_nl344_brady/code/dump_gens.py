# NL344-1: write Aut generators (from aut.npz) as text lines for GAP.
import sys, numpy as np
a = np.load(sys.argv[1])
with open(sys.argv[3], "w") as f:
    for g in a[sys.argv[2] + "_gens"]: f.write(" ".join(map(str, g.tolist())) + "\n")
