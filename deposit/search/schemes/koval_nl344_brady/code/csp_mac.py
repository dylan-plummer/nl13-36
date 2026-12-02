# SPLIT445-1 CSP solver 1 (own code): maintain-arc-consistency backtracking over columns.
# Variables: vertices y; domain of y: candidate columns s (0/1 rows of length N) from the candidate file.
# Constraint (x, y), x != y:  s_x[y] == s_y[x]  and  |s_x & s_y| == (lamU if s_x[y] else muU).
# This is exactly "U symmetric, U srg LS_mU(n)" given the column identities, so a complete run is a complete decision.
# usage: python3 -I csp_mac.py <cand_npz> <n> <mB> <mU> <max_solutions> <time_limit_s> <out_prefix> [hosts_npz Bexpr]
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from splitcore import params, check_split

cf, n, mB, mU, maxsol, tlim, outp = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6]), sys.argv[7]
p = params(n, mB, mU)
N = n * n
cz = np.load(cf)
C = [cz["y%d" % y].astype(np.int32) for y in range(N)]
sizes = [len(c) for c in C]
print("domain sizes: min %d max %d total %d" % (min(sizes), max(sizes), sum(sizes)), flush=True)
t0 = time.time()
if min(sizes) == 0:
    print("root AC: False (a column has no candidate)", flush=True)
    print("VERDICT COMPLETE INFEASIBLE nodes 0 time 0.0s", flush=True); sys.exit(0)
mem = sum(sizes[x] * sizes[y] for x in range(N) for y in range(x + 1, N))
if mem > 3 * 10**9:
    print("VERDICT UNKNOWN (compatibility tables too large: %d bytes; needs lazy engine)" % mem, flush=True); sys.exit(0)
# compatibility matrices
comp = {}
for x in range(N):
    for y in range(x + 1, N):
        a = C[x][:, y].astype(bool); b = C[y][:, x].astype(bool)
        inter = C[x] @ C[y].T
        tgt = np.where(a[:, None], p['lamU'], p['muU'])
        M = (a[:, None] == b[None, :]) & (inter == tgt)
        comp[(x, y)] = M
        comp[(y, x)] = M.T
print("compat built %.1fs" % (time.time() - t0), flush=True)

def ac(alive, queue):
    """AC-3. alive: list of bool arrays. Returns False on wipe-out."""
    inq = set(queue)
    while queue:
        y = queue.pop(); inq.discard(y)
        ay = alive[y]
        for x in range(N):
            if x == y: continue
            ax = alive[x]
            sup = comp[(x, y)][:, ay].any(1)
            new = ax & sup
            if new.sum() != ax.sum():
                if not new.any(): return False
                alive[x] = new
                if x not in inq: queue.append(x); inq.add(x)
    return True

sols = []; nodes = [0]; timed_out = [False]
def search(alive):
    if timed_out[0] or len(sols) >= maxsol: return
    if time.time() - t0 > tlim: timed_out[0] = True; return
    nodes[0] += 1
    cnt = [int(a.sum()) for a in alive]
    free = [y for y in range(N) if cnt[y] > 1]
    if not free:
        U = np.zeros((N, N), dtype=np.int64)
        for y in range(N): U[:, y] = C[y][np.nonzero(alive[y])[0][0]]
        sols.append(U); return
    y = min(free, key=lambda v: cnt[v])
    for i in np.nonzero(alive[y])[0]:
        al = [a.copy() for a in alive]
        al[y] = np.zeros_like(al[y]); al[y][i] = True
        if ac(al, [y]): search(al)
        if timed_out[0] or len(sols) >= maxsol: return

alive = [np.ones(s, dtype=bool) for s in sizes]
if min(sizes) == 0:
    ok = False
else:
    ok = ac(alive, list(range(N)))
print("root AC: %s; alive after root AC: total %d" % (ok, sum(int(a.sum()) for a in alive) if ok else 0), flush=True)
if ok: search(alive)
el = time.time() - t0
if timed_out[0]: verdict = "UNKNOWN (time limit %.0fs, nodes %d, solutions so far %d)" % (tlim, nodes[0], len(sols))
elif len(sols) >= maxsol: verdict = "FOUND >= %d (stopped at max)" % len(sols)
elif sols: verdict = "COMPLETE: exactly %d solutions" % len(sols)
else: verdict = "COMPLETE INFEASIBLE"
print("VERDICT", verdict, "nodes", nodes[0], "time %.1fs" % el, flush=True)
if sols:
    np.savez_compressed(outp + "_sols.npz", *[s.astype(np.int8) for s in sols])
    if len(sys.argv) > 9:
        hz = np.load(sys.argv[8]); B = sum(hz[k].astype(np.int64) for k in sys.argv[9].split("+"))
        for k, s in enumerate(sols[:20]):
            print("solution %d exact check failures:" % k, check_split(B, s, n, mB, mU), flush=True)
