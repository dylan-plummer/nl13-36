"""Independent check (D.P., 30 Nov 2026) of A. Kovaľ's Brady-host verdict: no amorphic scheme of negative Latin square
type (3,4,4) on 144 points has Brady's srg(144,52,16,20) (PDS in SmallGroup(144,68)) as one of its NL_4(12) classes.
Own model, written from the identity (B - g_B I)(U - g_U I) = g_B g_U J for edge-disjoint classes of an NL scheme
(on 1^perp, B - g_B I = -12 P_B and P_B P_U = 0).  Column s_y = N_U(y) inside the 91 B-non-neighbours of y:
  |s_y & N_B(x)| = g_U (g_B + 1)          for x ~_B y,
  |s_y & N_B(x)| - g_B [x in s_y] = g_B g_U  for x !~_B y, x != y.
Candidates: complete CP-SAT enumeration at vertex 0, transported by all automorphisms (spot-checked by direct
enumeration); then pairwise conditions x in s_y <=> y in s_x and |s_x & s_y| = lambda_U or mu_U, arc consistency, and
a complete MAC search.  usage: brady_check.py HOSTS.npz KEY gU"""
import sys, time, numpy as np, igraph as ig
from ortools.sat.python import cp_model
B = np.load(sys.argv[1])[sys.argv[2]].astype(int); gU = int(sys.argv[3]); gB = 4; n = 144
I = np.eye(n, dtype=int); J = np.ones((n, n), int)
assert (B == B.T).all() and not B.diagonal().any() and (B @ B == 52 * I + 16 * B + 20 * (J - I - B)).all(), 'host not srg(144,52,16,20)'
kU, lamU, muU = gU * 13, gU * gU + 3 * gU - 12, gU * (gU + 1)
print(f'host {sys.argv[2]} = srg(144,52,16,20) exactly; U of type NL_{gU}(12) = srg(144,{kU},{lamU},{muU})', flush=True)
g = ig.Graph.Adjacency(B.tolist(), mode='undirected')
auts = g.get_isomorphisms_vf2(g); print('|Aut| =', len(auts), flush=True)
N = [set(np.nonzero(B[x])[0]) for x in range(n)]
class Coll(cp_model.CpSolverSolutionCallback):
    def __init__(s, xs): super().__init__(); s.xs = xs; s.sols = []
    def on_solution_callback(s): s.sols.append(frozenset(i for i, v in s.xs.items() if s.Value(v)))
def cands(y):
    non = [x for x in range(n) if x != y and not B[x, y]]
    m = cp_model.CpModel(); xs = {i: m.NewBoolVar('') for i in non}
    m.Add(sum(xs.values()) == kU)
    for x in range(n):
        if x == y: continue
        e = sum(xs[i] for i in N[x] if i in xs)
        if B[x, y]: m.Add(e == gU * (gB + 1))
        else: m.Add(e - gB * xs[x] == gB * gU)
    sv = cp_model.CpSolver(); sv.parameters.enumerate_all_solutions = True; sv.parameters.num_workers = 1
    cb = Coll(xs); st = sv.Solve(m, cb); return cb.sols, sv.StatusName(st)
t = time.time(); base, st = cands(0); print('vertex 0:', len(base), 'candidates', st, f'{time.time()-t:.0f}s', flush=True)
D = {}
for p in auts:
    y = p[0]
    if y not in D: D[y] = sorted({frozenset(p[i] for i in s) for s in base}, key=sorted)
assert sorted(D) == list(range(n)), 'host not vertex-transitive'
for y in (1, 77):
    t = time.time(); sols, st = cands(y); assert set(sols) == set(D[y]), ('transport mismatch', y)
    print(f'vertex {y}: direct enumeration agrees with transport ({len(sols)}, {st}, {time.time()-t:.0f}s)', flush=True)
k = len(base); S = np.zeros((n, k, n), np.int32)
for y in range(n):
    for i, s in enumerate(D[y]): S[y, i, list(s)] = 1
compat = {}
for y in range(n):
    for x in range(y + 1, n):
        inter = S[y] @ S[x].T; a = S[y][:, x].astype(bool); b = S[x][:, y].astype(bool)
        M = (a[:, None] == b[None, :]) & (inter == np.where(a, lamU, muU)[:, None])
        compat[y, x] = M; compat[x, y] = M.T
def ac(dom):
    ch = True
    while ch:
        ch = False
        for y in range(n):
            for x in range(n):
                if x == y: continue
                new = dom[y] & compat[y, x][:, dom[x]].any(1)
                if new.sum() < dom[y].sum():
                    dom[y] = new; ch = True
                    if not new.any(): return False
    return True
dom = [np.ones(k, bool) for _ in range(n)]
ok = ac(dom)
print('root arc consistency:', 'survives' if ok else 'WIPE-OUT (no scheme)', flush=True)
nodes = 0
def mac(dom):
    global nodes; nodes += 1
    free = [y for y in range(n) if dom[y].sum() > 1]
    if not free: return dom
    y = min(free, key=lambda z: dom[z].sum())
    for i in np.nonzero(dom[y])[0]:
        d2 = [d.copy() for d in dom]; d2[y][:] = False; d2[y][i] = True
        if ac(d2):
            r = mac(d2)
            if r is not None: return r
    return None
sol = mac(dom) if ok else None
print('VERDICT:', 'SOLUTION FOUND' if sol is not None else 'COMPLETE INFEASIBLE', 'MAC nodes', nodes, flush=True)
