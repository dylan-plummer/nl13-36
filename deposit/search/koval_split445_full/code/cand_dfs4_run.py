# SPLIT445-1: candidate enumerator v4 = cand_dfs2 binary fed base rows + all pairwise row differences + exact RREF rows.
# Builds the column system itself from the definition (does NOT use splitcore.column_system), adds its exact rational
# reduced row echelon form (rows scaled to integers) as signed derived equations, runs the C DFS, compares with the
# CP-SAT candidate file.
# usage: python3 -I cand_dfs2_run.py <npz> <B expr> <n> <mB> <mU> <ys: all|i,j> <dfs2_binary> <cpsat_cand_npz or -> <out_npz>
import sys, os, subprocess, time
from fractions import Fraction
from math import gcd
import numpy as np

npz, bexpr, n, mB, mU, ys, binp, cmpf, outp = sys.argv[1:10]
n, mB, mU = int(n), int(mB), int(mU)
data = np.load(npz)
B = sum(data[k].astype(np.int64) for k in bexpr.split("+"))
N = n * n
kU = mU * (n - 1)
if ys == "all": ylist = list(range(N))
elif ys.startswith("reps:"):
    _, af, ak = ys.split(":"); ylist = [int(r) for r in np.load(af)[ak + "_reps"]]
else: ylist = [int(t) for t in ys.split(",")]
ref = np.load(cmpf) if cmpf != "-" else None
res = {}; agree = True
t0 = time.time()
for y in ylist:
    # variables: vertices x != y with B[y,x] = 0; full identity (B + mB I)(u + mU e_y) = mB mU 1 written row by row
    var = [x for x in range(N) if x != y and B[y, x] == 0]
    pos = {x: i for i, x in enumerate(var)}
    nv = len(var)
    rows = [([1] * nv, kU)]
    for x in range(N):
        coef = [0] * nv
        for z in range(N):
            a = B[x, z] + (mB if x == z else 0)
            if a and z in pos: coef[pos[z]] += int(a)
        rhs = mB * mU - mU * (int(B[x, y]) + (mB if x == y else 0))
        rows.append((coef, rhs))
    lines = []
    for coef, rhs in rows:
        tt = [(j, c) for j, c in enumerate(coef) if c]
        lines.append("%d %d" % (rhs, len(tt)) + "".join(" %d %d" % q for q in tt))
    # v4: all pairwise differences of the base rows (signed, exact consequences) for stronger interval propagation
    Rn = [(np.array(c, dtype=np.int64), r) for c, r in rows if any(c)]
    for i in range(len(Rn)):
        for j in range(i + 1, len(Rn)):
            dc = Rn[i][0] - Rn[j][0]
            nz = np.nonzero(dc)[0]
            if len(nz) == 0: continue
            lines.append("%d %d" % (Rn[i][1] - Rn[j][1], len(nz)) + "".join(" %d %d" % (int(k), int(dc[k])) for k in nz))
    M = [[Fraction(c) for c in coef] + [Fraction(rhs)] for coef, rhs in rows]
    piv = 0
    for col in range(nv):
        pr = next((i for i in range(piv, len(M)) if M[i][col] != 0), None)
        if pr is None: continue
        M[piv], M[pr] = M[pr], M[piv]
        inv = 1 / M[piv][col]
        M[piv] = [v * inv for v in M[piv]]
        for i in range(len(M)):
            if i != piv and M[i][col] != 0:
                fct = M[i][col]
                M[i] = [a - fct * b for a, b in zip(M[i], M[piv])]
        piv += 1
    for i in range(len(M)):
        if all(v == 0 for v in M[i][:-1]):
            if M[i][-1] != 0: lines.append("1 0")
            continue
        den = 1
        for v in M[i]: den = den * v.denominator // gcd(den, v.denominator)
        iv = [int(v * den) for v in M[i]]
        tt = [(j, iv[j]) for j in range(nv) if iv[j] != 0]
        lines.append("%d %d" % (iv[-1], len(tt)) + "".join(" %d %d" % q for q in tt))
    inp = "%d %d\n" % (nv, len(lines)) + "\n".join(lines) + "\n"
    r = subprocess.run([binp], input=inp, capture_output=True, text=True)
    out = r.stdout.strip().splitlines()
    assert out and out[-1].startswith("COUNT") and r.returncode == 0, (r.stdout[-300:], r.stderr[-300:])
    cnt = int(out[-1].split()[1]); nodes = int(out[-1].split()[3])
    S = np.zeros((cnt, N), dtype=np.uint8)
    for rI, l in enumerate(out[:-1]):
        for t in l.split(): S[rI, var[int(t)]] = 1
    if len(S): S = S[np.lexsort(S.T[::-1])]
    res["y%d" % y] = S
    msg = ""
    if ref is not None and ("y%d" % y) in ref.files:
        same = ref["y%d" % y].shape == S.shape and (ref["y%d" % y] == S).all()
        agree &= same; msg = " agree_with_cpsat=%s" % same
    print("y=%d rank=%d candidates=%d nodes=%d%s %.1fs" % (y, piv, cnt, nodes, msg, time.time() - t0), flush=True)
np.savez_compressed(outp, **res)
print("DONE total %.1fs" % (time.time() - t0), ("ALL AGREE" if agree else "DISAGREEMENT") if ref is not None else "", flush=True)
