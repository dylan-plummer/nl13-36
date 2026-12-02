# NL344-1: pairwise isomorphism of hosts by pynauty certificates (system python3 -I).
import sys
import numpy as np, pynauty
d = np.load(sys.argv[1]); keys = sys.argv[2].split(",")
cert = {}
for k in keys:
    A = d[k]; m = A.shape[0]
    g = pynauty.Graph(m, adjacency_dict={i: [int(j) for j in np.nonzero(A[i])[0]] for i in range(m)})
    cert[k] = pynauty.certificate(g)
    print(k, "autgroup order", pynauty.autgrp(g)[1], flush=True)
cls = {}
for k in keys: cls.setdefault(cert[k], []).append(k)
print("isomorphism classes:", list(cls.values()))
