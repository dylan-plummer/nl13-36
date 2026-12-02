# NL344-1: is a known U (key in npz) among the solutions? usage: known_in.py <sols.npz> <npz> <key>[,key]
import sys
import numpy as np
z = np.load(sys.argv[1]); S = {z[k].astype(np.int8).tobytes() for k in z.files}
d = np.load(sys.argv[2])
for k in sys.argv[3].split(","):
    U = sum(d[t].astype(np.int64) for t in k.split("+")).astype(np.int8)
    print(k, "in solution set:", U.tobytes() in S)
