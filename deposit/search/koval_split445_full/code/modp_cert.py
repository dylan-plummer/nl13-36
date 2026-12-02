# SPLIT445-1: look for a modular certificate that a column system has NO integer (hence no 0/1) solution.
# System (built here from the definition): |s| = kU and, for every x != y, row x of (B + mB I)(s + mU e_y) = mB mU,
# variables = B-non-neighbours of y. If [A | b] is inconsistent over GF(p), there is c with c A = 0, c b != 0 (mod p);
# c is printed and re-verified with exact integers. (The all-1/2 vector always satisfies the real relaxation, so an LP
# certificate cannot exist; a modular one can.)
# usage: python3 -I modp_cert.py <hosts_npz> <B> <n> <mB> <mU> <ys: i,j,..|reps:aut:key> <primes e.g. 2,3,5,7> <out_txt>
import sys
import numpy as np
hz, bexpr, n, mB, mU, ys, primes, outp = sys.argv[1:9]
n, mB, mU = int(n), int(mB), int(mU)
d = np.load(hz); B = sum(d[k].astype(np.int64) for k in bexpr.split("+"))
N = n * n; kU = mU * (n - 1)
if ys.startswith("reps:"):
    _, af, ak = ys.split(":"); ylist = [int(r) for r in np.load(af)[ak + "_reps"]]
else: ylist = [int(t) for t in ys.split(",")]
out = open(outp, "w")
for y in ylist:
    var = [x for x in range(N) if x != y and B[y, x] == 0]
    rows = [[1] * len(var)]; rhs = [kU]
    for x in range(N):
        rows.append([int(B[x, z] + (mB if x == z else 0)) for z in var])
        rhs.append(mB * mU - mU * (int(B[x, y]) + (mB if x == y else 0)))
    A = np.array(rows, dtype=np.int64); b = np.array(rhs, dtype=np.int64)
    found = None
    for p in [int(t) for t in primes.split(",")]:
        m = len(rows)
        M = np.concatenate([A % p, (b % p)[:, None], np.eye(m, dtype=np.int64)], axis=1)   # track combinations
        nv = len(var); r = 0
        for col in range(nv):
            pr = next((i for i in range(r, m) if M[i, col] % p), None)
            if pr is None: continue
            M[[r, pr]] = M[[pr, r]]
            inv = pow(int(M[r, col]), p - 2, p)
            M[r] = (M[r] * inv) % p
            for i in range(m):
                if i != r and M[i, col] % p:
                    M[i] = (M[i] - M[i, col] * M[r]) % p
            r += 1
        bad = [i for i in range(r, m) if M[i, nv] % p]
        if bad:
            c = M[bad[0], nv + 1:]
            cA = (c @ A) % p; cb = int(c @ b) % p
            assert not cA.any() and cb != 0
            found = (p, c)
            break
    if found:
        p, c = found
        print("y=%d: NO integer solution; certificate mod %d (c.A = 0, c.b = %d mod %d), support %d rows" % (y, p, int(c @ b) % p, p, int((c != 0).sum())), flush=True)
        out.write("y=%d p=%d c=%s\n" % (y, p, " ".join(map(str, c.tolist()))))
    else:
        print("y=%d: consistent mod %s (no modular certificate)" % (y, primes), flush=True)
out.close()
