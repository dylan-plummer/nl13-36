# SPLIT445-1: third, independent decision of a column system by SAT with a checked proof.
# CNF built here from the definition (own code): variables s_z for the B-non-neighbours z of y; every linear row is
# encoded with an EXACT sequential-counter (Sinz registers with both implication directions), i.e. a different
# cardinality encoding from CP-SAT's native linear constraints and from the DFS propagator:
#   |s| = kU;  for x ~_B y: |s & N_B(x)| = mU(mB-1);  for x !~_B y, x != y: s_x -> |s & N_B(x)| = mB(mU-1),
#   not s_x -> |s & N_B(x)| = mB mU.
# Solve with CaDiCaL (DRAT proof), check the proof with drat-trim (compiled from CaDiCaL's test source). SAT answers
# are decoded and re-checked against the column identity.
# usage: python3 -I cnf_col.py <hosts_npz> <B> <n> <mB> <mU> <ys: i,j|reps:aut:key> <cadical> <drat-trim> <workdir> <tlimit>
import sys, os, subprocess, time
import numpy as np
hz, bexpr, n, mB, mU, ys, cad, dt, wd, tl = sys.argv[1:11]
n, mB, mU, tl = int(n), int(mB), int(mU), int(tl)
d = np.load(hz); B = sum(d[k].astype(np.int64) for k in bexpr.split("+"))
N = n * n; kU = mU * (n - 1)
if ys.startswith("reps:"):
    _, af, ak = ys.split(":"); ylist = [int(r) for r in np.load(af)[ak + "_reps"]]
else: ylist = [int(t) for t in ys.split(",")]
os.makedirs(wd, exist_ok=True)
for y in ylist:
    var = [z for z in range(N) if z != y and B[y, z] == 0]
    lit = {z: i + 1 for i, z in enumerate(var)}
    nv = [len(var)]; cls = []
    def new():
        nv[0] += 1; return nv[0]
    def counter(xs):
        """exact registers: R[j] true <=> at least j of xs are true, j = 0..len(xs)+1 (R[0] = TRUE literal)."""
        T = new(); cls.append([T])
        prev = [T] + [None] * (len(xs) + 1)          # None = FALSE
        for i, xv in enumerate(xs):
            cur = [T] + [None] * (len(xs) + 1)
            for j in range(1, i + 2):
                a, b2 = prev[j], prev[j - 1]          # cur_j <-> a or (xv and b2)
                c = new(); cur[j] = c
                if a is not None: cls.append([-a, c])
                if b2 is not None: cls.append([-xv, -b2, c])
                cls.append([-c] + ([a] if a is not None else []) + [xv])
                cls.append([-c] + ([a] if a is not None else []) + ([b2] if b2 is not None else []))
            prev = cur
        return prev
    def exactly(R, k, cond=None):
        """sum == k (optionally only when literal cond holds)."""
        pre = [-cond] if cond is not None else []
        if k > len(R) - 2 or k < 0: cls.append(pre[:] if pre else []); return
        if k >= 1: cls.append(pre + [R[k]])
        if R[k + 1] is not None: cls.append(pre + [-R[k + 1]])
    R = counter([lit[z] for z in var]); exactly(R, kU)
    for x in range(N):
        if x == y: continue
        xs = [lit[z] for z in np.nonzero(B[x])[0] if z in lit]
        Rx = counter(xs)
        if B[x, y]: exactly(Rx, mU * (mB - 1))
        else:
            exactly(Rx, mB * (mU - 1), cond=lit[x])
            exactly(Rx, mB * mU, cond=-lit[x])
    base = os.path.join(wd, "col_%s_%d" % (bexpr, y))
    with open(base + ".cnf", "w") as fh:
        fh.write("p cnf %d %d\n" % (nv[0], len(cls)))
        for c in cls: fh.write(" ".join(map(str, c)) + " 0\n")
    t0 = time.time()
    r = subprocess.run(["timeout", str(tl), cad, "-q", "--binary=false", base + ".cnf", base + ".drat"], capture_output=True, text=True)
    st = "SAT" if r.returncode == 10 else "UNSAT" if r.returncode == 20 else "UNKNOWN(rc=%d)" % r.returncode
    msg = "y=%d vars=%d clauses=%d cadical=%s %.1fs" % (y, nv[0], len(cls), st, time.time() - t0)
    if st == "UNSAT":
        t1 = time.time()
        c = subprocess.run(["timeout", str(tl), dt, base + ".cnf", base + ".drat"], capture_output=True, text=True)
        ok = "s VERIFIED" in c.stdout
        msg += " drat-trim=%s %.1fs" % ("VERIFIED" if ok else "FAILED/UNKNOWN", time.time() - t1)
        if ok: os.remove(base + ".drat")
    elif st == "SAT":
        vals = set(int(t) for l in r.stdout.splitlines() if l.startswith("v") for t in l.split()[1:])
        s = np.zeros(N, dtype=np.int64)
        for z in var:
            if lit[z] in vals: s[z] = 1
        u = s.copy(); u[y] += mU
        okc = ((B + mB * np.eye(N, dtype=np.int64)) @ u == mB * mU).all() and s.sum() == kU
        msg += " solution re-check=%s" % okc
    print(msg, flush=True)
