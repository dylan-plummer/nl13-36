# NL344-1 symmetric layer (own code). For a host B and a group H <= Aut(B) (generators as 0-based permutations),
# decide the H-INVARIANT splits: U = sum of H-orbitals on ordered pairs (symmetric unions), disjoint from B and I,
# with the linear identity (B + a I)(U + b I) = ab J  (signed convention: a = mB, b = mU; NL_g(n) -> a = -g),
# checked on one representative pair per H-orbital (both sides are H-invariant). All 0/1 solutions are enumerated
# with CP-SAT (cap); every solution U is then exact-checked (U srg with the target parameters; V srg; full identity).
# usage: python3 -I sym_layer.py <hosts_npz> <B> <n> <mB> <mU> <subgroups_file> <cap> <tlimit_per_group> [first last]
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from ortools.sat.python import cp_model
from splitcore import params, check_split, is_srg
hz, bexpr, n, a, b, subf, cap, tl = sys.argv[1:9]
n, a, b, cap, tl = int(n), int(a), int(b), int(cap), float(tl)
d = np.load(hz); B = sum(d[k].astype(np.int64) for k in bexpr.split("+")); N = B.shape[0]
p = params(n, a, b)
# parse subgroup file: "SUB i order o ..." then generator lines
subs = []
for line in open(subf):
    if line.startswith("SUB"): subs.append([line.strip(), []])
    elif line.strip(): subs[-1][1].append(np.array([int(t) for t in line.split()]))
lo, hi = (int(sys.argv[9]), int(sys.argv[10])) if len(sys.argv) > 10 else (1, len(subs))
def orbitals(gens):
    lab = np.arange(N * N)
    def fd(x):
        r = x
        while lab[r] != r: r = lab[r]
        while lab[x] != r: lab[x], x = r, lab[x]
        return r
    X, Y = np.meshgrid(np.arange(N), np.arange(N), indexing="ij")
    for g in gens:
        src = (X * N + Y).ravel(); dst = (g[X] * N + g[Y]).ravel()
        for s_, t_ in zip(src.tolist(), dst.tolist()):
            r1, r2 = fd(s_), fd(t_)
            if r1 != r2: lab[r1] = r2
    return np.array([fd(x) for x in range(N * N)]).reshape(N, N)
for si in range(lo - 1, hi):
    head, gens = subs[si]
    t0 = time.time()
    for g in gens: assert (B[np.ix_(g, g)] == B).all(), "generator is not an automorphism of B"
    lab = orbitals(gens)
    # merge with transpose -> symmetric classes; variables only for classes off-diagonal and outside B
    cls = {}
    for x in range(N):
        for y in range(N):
            if x == y or B[x, y]: continue
            r = min(lab[x, y], lab[y, x]); cls.setdefault(r, None)
    keys = sorted(cls); vid = {r: i for i, r in enumerate(keys)}
    sym = np.full((N, N), -1, dtype=np.int64)
    for x in range(N):
        for y in range(N):
            if x != y and not B[x, y]: sym[x, y] = vid[min(lab[x, y], lab[y, x])]
    nv = len(keys)
    if nv > int(os.environ.get("MAXV", "100000")):
        print("%s | vars %d | SKIPPED (more than MAXV variables) = UNKNOWN" % (head, nv), flush=True); continue
    m = cp_model.CpModel(); u = [m.NewBoolVar("u%d" % i) for i in range(nv)]
    # degree: row 0 sum (H need not be transitive: all rows via equations below + explicit row sums)
    reps = {}
    for x in range(N):
        for y in range(N):
            if x != y: reps.setdefault(lab[x, y], (x, y))
    for x in range(N):
        cnt = np.bincount(sym[x][sym[x] >= 0], minlength=nv)
        m.Add(sum(int(cnt[i]) * u[i] for i in np.nonzero(cnt)[0]) == p['kU'])
    neq = 0
    for r, (x, y) in reps.items():
        zs = np.nonzero(B[x])[0]
        col = sym[zs, y]; col = col[col >= 0]
        cnt = np.bincount(col, minlength=nv)
        e = sum(int(cnt[i]) * u[i] for i in np.nonzero(cnt)[0])
        if sym[x, y] >= 0: e = e + a * u[sym[x, y]]
        rhs = a * b - b * int(B[x, y])
        if isinstance(e, int):
            if e != rhs: m.AddBoolOr([])
        else: m.Add(e == rhs)
        neq += 1
    sols = []
    class CB(cp_model.CpSolverSolutionCallback):
        def on_solution_callback(self):
            sols.append([self.Value(v) for v in u])
            if len(sols) >= cap: self.StopSearch()
    sv = cp_model.CpSolver(); sv.parameters.enumerate_all_solutions = True; sv.parameters.num_workers = 1
    sv.parameters.max_time_in_seconds = tl
    st = sv.StatusName(sv.Solve(m, CB()))
    complete = st in ("OPTIMAL", "INFEASIBLE") and len(sols) < cap
    nsrg = 0; nearU = 0; hits = []
    for s in sols:
        U = np.zeros((N, N), dtype=np.int64)
        on = np.array(s, dtype=bool)
        mask = sym >= 0
        U[mask] = on[sym[mask]]
        assert (U == U.T).all()
        if is_srg(U) == (N, p['kU'], p['lamU'], p['muU']):
            nearU += 1
            bad = check_split(B, U, n, a, b)
            if not bad:
                nsrg += 1
                pass
                hits.append(U.astype(np.int8))
    print("%s | vars %d eqs %d | %s solutions %d complete %s | U srg %d | valid splits %d | %.1fs"
          % (head, nv, neq, st, len(sols), complete, nearU, nsrg, time.time() - t0), flush=True)
    if hits:
        tag = os.path.basename(subf).replace(".txt", "")
        np.savez_compressed("/scratch/nl344_2026_11_25/data/symhits_%s_%s_%d.npz" % (bexpr.replace("+", "_"), tag, si + 1), *hits)
        if N == 144: print("!!! TARGET SPLIT FOUND (exact-checked) in", head, flush=True)
