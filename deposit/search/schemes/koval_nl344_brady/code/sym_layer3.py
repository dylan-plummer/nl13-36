# NL344-1 symmetric layer, ENGINE 3 (own code): H-invariant splits decided as ONE model with the srg condition built
# in (no enumeration of linear solutions). Variables u_i = symmetric H-orbital class i (off-diagonal, outside B) in U.
#  - row sums kU (every row; H need not be transitive);
#  - linear identity (B + a I)(U + b I) = ab J on one representative pair per H-orbital (signed convention);
#  - U srg: for every H-orbital representative (x, y), x != y:
#        sum_z U_xz U_zy = mu + (lam - mu) U_xy,   with U_xz U_zy = u_i u_j  (product literal for i != j, u_i if i = j).
#  Both sides are H-invariant, so representatives suffice. V is then automatic (projection argument).
# Solvers: "cpsat" (CP-SAT, enumerates ALL solutions up to cap) or "scip" (SCIP MIP via OR-tools, linearised products
# p <= u_i, p <= u_j, p >= u_i + u_j - 1; feasibility, then no-good cuts to count up to cap).
# Every solution is exact-checked with splitcore.check_split.
# usage: python3 -I sym_layer3.py <hosts_npz> <B> <n> <mB> <mU> <subgroups_file> <engine> <cap> <tlimit> [first last]
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from splitcore import params, check_split
hz, bexpr, n, a, b, subf, engine, cap, tl = sys.argv[1:10]
n, a, b, cap, tl = int(n), int(a), int(b), int(cap), float(tl)
d = np.load(hz); B = sum(d[k].astype(np.int64) for k in bexpr.split("+")); N = B.shape[0]
p = params(n, a, b)
subs = []
for line in open(subf):
    if line.startswith("SUB"): subs.append([line.strip(), []])
    elif line.strip(): subs[-1][1].append(np.array([int(t) for t in line.split()]))
lo, hi = (int(sys.argv[10]), int(sys.argv[11])) if len(sys.argv) > 11 else (1, len(subs))
MAXV = int(os.environ.get("MAXV", "100000"))
def orbitals(gens):
    lab = np.arange(N * N)
    def fd(x):
        r = x
        while lab[r] != r: r = lab[r]
        while lab[x] != r: lab[x], x = r, lab[x]
        return r
    X, Y = np.meshgrid(np.arange(N), np.arange(N), indexing="ij")
    for g in gens:
        for s_, t_ in zip((X * N + Y).ravel().tolist(), (g[X] * N + g[Y]).ravel().tolist()):
            r1, r2 = fd(s_), fd(t_)
            if r1 != r2: lab[r1] = r2
    return np.array([fd(x) for x in range(N * N)]).reshape(N, N)
for si in range(lo - 1, hi):
    head, gens = subs[si]; t0 = time.time()
    for g in gens: assert (B[np.ix_(g, g)] == B).all(), "generator is not an automorphism of B"
    lab = orbitals(gens)
    keys = sorted({min(lab[x, y], lab[y, x]) for x in range(N) for y in range(N) if x != y and not B[x, y]})
    vid = {r: i for i, r in enumerate(keys)}; nv = len(keys)
    if nv > MAXV:
        print("%s | vars %d | SKIPPED (more than MAXV) = UNKNOWN" % (head, nv), flush=True); continue
    sym = np.full((N, N), -1, dtype=np.int64)
    for x in range(N):
        for y in range(N):
            if x != y and not B[x, y]: sym[x, y] = vid[min(lab[x, y], lab[y, x])]
    reps = {}
    for x in range(N):
        for y in range(N):
            if x != y: reps.setdefault(lab[x, y], (x, y))
    lin = []   # (dict coef, rhs)
    for x in range(N):
        cnt = np.bincount(sym[x][sym[x] >= 0], minlength=nv)
        lin.append(({int(i): int(cnt[i]) for i in np.nonzero(cnt)[0]}, p['kU']))
    bad_const = False
    quad = []  # (dict lin coef, dict pair coef, rhs)  meaning lin + pairs - (lam-mu) u_xy == mu
    for r, (x, y) in reps.items():
        zs = np.nonzero(B[x])[0]; col = sym[zs, y]; col = col[col >= 0]
        cnt = np.bincount(col, minlength=nv); c = {int(i): int(cnt[i]) for i in np.nonzero(cnt)[0]}
        if sym[x, y] >= 0: c[int(sym[x, y])] = c.get(int(sym[x, y]), 0) + a
        c = {k: v for k, v in c.items() if v}; rhs = a * b - b * int(B[x, y])
        if c: lin.append((c, rhs))
        elif rhs != 0: bad_const = True
        zz = np.nonzero((sym[x] >= 0) & (sym[:, y] >= 0))[0]
        li, pc = {}, {}
        for z in zz:
            i, j = int(sym[x, z]), int(sym[z, y])
            if i == j: li[i] = li.get(i, 0) + 1
            else:
                k = (min(i, j), max(i, j)); pc[k] = pc.get(k, 0) + 1
        if sym[x, y] >= 0: li[int(sym[x, y])] = li.get(int(sym[x, y]), 0) - (p['lamU'] - p['muU'])
        quad.append((li, pc, p['muU']))
    pairs = sorted({k for _, pc, _ in quad for k in pc})
    sols = []
    if engine == "cpsat":
        from ortools.sat.python import cp_model
        m = cp_model.CpModel(); u = [m.NewBoolVar("") for _ in range(nv)]
        P = {}
        for (i, j) in pairs:
            q = m.NewBoolVar(""); m.AddBoolAnd([u[i], u[j]]).OnlyEnforceIf(q); m.AddBoolOr([u[i].Not(), u[j].Not()]).OnlyEnforceIf(q.Not()); P[(i, j)] = q
        if bad_const: m.AddBoolOr([])
        for c, rhs in lin: m.Add(sum(v * u[k] for k, v in c.items()) == rhs)
        for li, pc, rhs in quad:
            m.Add(sum(v * u[k] for k, v in li.items()) + sum(v * P[k] for k, v in pc.items()) == rhs)
        class CB(cp_model.CpSolverSolutionCallback):
            def on_solution_callback(self):
                sols.append([self.Value(v) for v in u])
                if len(sols) >= cap: self.StopSearch()
        sv = cp_model.CpSolver(); sv.parameters.enumerate_all_solutions = True; sv.parameters.num_workers = 1
        sv.parameters.max_time_in_seconds = tl
        st = sv.StatusName(sv.Solve(m, CB()))
        complete = st in ("OPTIMAL", "INFEASIBLE") and len(sols) < cap
    else:
        from ortools.linear_solver import pywraplp
        sv = pywraplp.Solver.CreateSolver("SCIP"); assert sv is not None
        u = [sv.BoolVar("u%d" % i) for i in range(nv)]
        P = {}
        for (i, j) in pairs:
            q = sv.NumVar(0, 1, "p%d_%d" % (i, j)); sv.Add(q <= u[i]); sv.Add(q <= u[j]); sv.Add(q >= u[i] + u[j] - 1); P[(i, j)] = q
        if bad_const: sv.Add(u[0] <= -1) if nv else None
        for c, rhs in lin: sv.Add(sum(v * u[k] for k, v in c.items()) == rhs)
        for li, pc, rhs in quad:
            sv.Add(sum([v * u[k] for k, v in li.items()] + [v * P[k] for k, v in pc.items()]) == rhs)
        st = "INFEASIBLE"; tstart = time.time(); complete = False
        while True:
            rem = tl - (time.time() - tstart)
            if rem <= 1: st = "TIMEOUT"; break
            sv.SetTimeLimit(int(rem * 1000))
            r = sv.Solve()
            if r in (pywraplp.Solver.OPTIMAL, pywraplp.Solver.FEASIBLE):
                s = [int(round(v.solution_value())) for v in u]; sols.append(s)
                if len(sols) >= cap: st = "CAP"; break
                sv.Add(sum(u[i] for i in range(nv) if s[i]) - sum(u[i] for i in range(nv) if not s[i]) <= sum(s) - 1)
            elif r == pywraplp.Solver.INFEASIBLE: st = "OPTIMAL" if sols else "INFEASIBLE"; complete = True; break
            else: st = "NOT_SOLVED(%d)" % r; break
    nvalid = 0; hits = []
    for s in sols:
        on = np.array(s, dtype=bool); U = np.zeros((N, N), dtype=np.int64); mask = sym >= 0; U[mask] = on[sym[mask]]
        if not check_split(B, U, n, a, b): nvalid += 1; hits.append(U.astype(np.int8))
        else: print("  WARNING: solver solution fails exact check", flush=True)
    print("%s | vars %d pairs %d | %s %s solutions %d complete %s | exact-valid splits %d | %.1fs"
          % (head, nv, len(pairs), engine, st, len(sols), complete, nvalid, time.time() - t0), flush=True)
    if hits:
        tag = os.path.basename(subf).replace(".txt", "")
        np.savez_compressed("/scratch/nl344_2026_11_25/data/symhits3_%s_%s_%s_%d.npz" % (engine, bexpr.replace("+", "_"), tag, si + 1), *hits)
        if N == 144: print("!!! TARGET SPLIT FOUND (exact-checked) in", head, flush=True)
