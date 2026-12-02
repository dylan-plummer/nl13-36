# SPLIT445-1: enumerate candidate columns (CP-SAT, complete enumeration) for every vertex y.
# usage: python3 -I cand_run.py <npz> <B = key[+key...]> <n> <mB> <mU> <ys: all | i,j,..> <tlimit/col> <out_npz>
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from splitcore import cand_cpsat, params, is_srg

npz, bexpr, n, mB, mU, ys, tl, outp = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6], float(sys.argv[7]), sys.argv[8]
data = np.load(npz)
B = sum(data[k].astype(np.int64) for k in bexpr.split("+"))
N = n * n
assert B.shape == (N, N)
print("B =", bexpr, is_srg(B), "type", (mB, mU, params(n, mB, mU)['mV']), params(n, mB, mU), flush=True)
assert is_srg(B) == (N, mB * (n - 1), n - 2 + (mB - 1) * (mB - 2), mB * (mB - 1))
if ys == "all": ylist = list(range(N))
elif ys.startswith("reps:"):
    _, af, ak = ys.split(":"); ylist = [int(r) for r in np.load(af)[ak + "_reps"]]
else: ylist = [int(t) for t in ys.split(",")]
res = {}
allc = True
t0 = time.time()
for y in ylist:
    c, st, comp, wt = cand_cpsat(B, y, n, mB, mU, tlimit=tl)
    allc &= comp
    res["y%d" % y] = c
    print("y=%d candidates=%d status=%s complete=%s wall=%.2fs" % (y, len(c), st, comp, wt), flush=True)
np.savez_compressed(outp, **res)
print("ALL COMPLETE" if allc else "SOME INCOMPLETE", "total %.1fs" % (time.time() - t0), flush=True)
