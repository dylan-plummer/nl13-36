# SPLIT445-1: second decision for Y without the full support encoding. Lean CP-SAT on a column SUBSET S
# (one support direction per unordered pair inside S, ExactlyOne per column). Any INFEASIBLE sub-model proves the
# whole problem infeasible. Mode "each": additionally fix column y0 to each of its candidates in turn (all of them,
# no reliance on a stabiliser) and decide each fixed sub-model.
# usage: python3 -I y_sub.py <cand_npz> <n> <mB> <mU> <K> <seed> <none|each> <tlimit per model> [y0]
import sys, os, time, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from ortools.sat.python import cp_model
from splitcore import params
cf, n, mB, mU, K, seed, mode, tl = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7], float(sys.argv[8])
y0 = int(sys.argv[9]) if len(sys.argv) > 9 else 0
p = params(n, mB, mU); N = n * n
cz = np.load(cf); C = [cz["y%d" % y].astype(np.int32) for y in range(N)]
rng = random.Random(seed)
S = [y0] + sorted(rng.sample([y for y in range(N) if y != y0], K - 1))
comp = {}
for i, x in enumerate(S):
    for y in S[i + 1:]:
        G = C[x] @ C[y].T; ux = C[y][:, x]; uy = C[x][:, y]
        comp[(x, y)] = (uy[:, None] == ux[None, :]) & (G == np.where(uy[:, None] == 1, p['lamU'], p['muU']))
def solve(fix=None):
    m = cp_model.CpModel()
    z = {y: [m.NewBoolVar("") for _ in range(len(C[y]))] for y in S}
    for y in S: m.AddExactlyOne(z[y])
    if fix is not None: m.Add(z[y0][fix] == 1)
    for (x, y), M in comp.items():
        for a in range(M.shape[0]):
            m.AddBoolOr([z[x][a].Not()] + [z[y][b] for b in np.nonzero(M[a])[0]])
    sv = cp_model.CpSolver(); sv.parameters.max_time_in_seconds = tl; sv.parameters.num_workers = 1
    return sv.StatusName(sv.Solve(m))
t0 = time.time()
print("subset K=%d seed=%d S=%s" % (K, seed, S), flush=True)
st = solve()
print("unfixed sub-model:", st, "%.1fs" % (time.time() - t0), flush=True)
if mode == "each":
    res = {}
    for a in range(len(C[y0])):
        res[a] = solve(a)
    from collections import Counter
    print("fixed y0 to each of %d candidates:" % len(C[y0]), Counter(res.values()), "%.1fs" % (time.time() - t0), flush=True)
    bad = [a for a, v in res.items() if v != "INFEASIBLE"]
    print("not infeasible:", bad[:50], flush=True)
print("VERDICT", "COMPLETE INFEASIBLE (sub-model)" if st == "INFEASIBLE" else "UNDECIDED on this subset (%s)" % st, flush=True)
