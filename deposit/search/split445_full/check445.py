"""Independent check of Kovaľ's (4,4,5) result: for each LS_5(12) host B, find all candidate columns s_y = N_U(y)
of an LS_4(12) graph U in J-I-B with (B+5I)(U+4I) = 20J, i.e. s subset of the 88 B-non-neighbors of y, |s| = 44,
  |s & N_B(x)| = 16            for x ~_B y,
  |s & N_B(x)| + 5[x in s] = 20 for x !~_B y, x != y.
Then (for hosts with candidates everywhere) arc consistency of the pairwise conditions
  x in s_y <=> y in s_x,  |s_x & s_y| = 16 if x ~_U y else 12.
usage: check445.py HOST [all]   (default: one vertex per Aut(B)-orbit)"""
import sys, time, json
sys.path.insert(0, __import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..', '..', 'family'))
import numpy as np, igraph as ig
from ortools.sat.python import cp_model
from nets import local
from construct_family import constituents

def host(name):
    _, X, Y = local()
    if name == 'X': return np.array(X)
    if name == 'Y': return np.array(Y)
    return np.array(constituents('Y', {'Z2': 1, 'Z3': 2, 'Z4': 6}[name])[1][-1])

def orbits(B):
    g = ig.Graph.Adjacency(B.tolist(), mode='undirected')
    gens = g.automorphism_group()
    par = list(range(len(B)))
    def f(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for p in gens:
        for i, j in enumerate(p): par[f(i)] = f(j)
    orb = {}
    for i in range(len(B)): orb.setdefault(f(i), []).append(i)
    return sorted(orb.values(), key=len)

class Coll(cp_model.CpSolverSolutionCallback):
    def __init__(s, xs, cap): super().__init__(); s.xs = xs; s.sols = []; s.cap = cap
    def on_solution_callback(s):
        s.sols.append(frozenset(i for i, v in s.xs.items() if s.Value(v)))
        if len(s.sols) >= s.cap: s.StopSearch()

MU = 4
def candidates(B, y, cap=100000):
    n = len(B); N = [set(np.nonzero(B[x])[0]) for x in range(n)]
    non = [x for x in range(n) if x != y and not B[x, y]]
    m = cp_model.CpModel(); xs = {i: m.NewBoolVar('') for i in non}
    m.Add(sum(xs.values()) == 11 * MU)
    for x in range(n):
        if x == y: continue
        e = sum(xs[i] for i in N[x] if i in xs)
        if B[x, y]: m.Add(e == 4 * MU)
        else: m.Add(e + 5 * xs[x] == 5 * MU)
    sv = cp_model.CpSolver(); sv.parameters.enumerate_all_solutions = True; sv.parameters.num_workers = 1
    cb = Coll(xs, cap); st = sv.Solve(m, cb)
    return cb.sols, sv.StatusName(st)

def arc_consistency(D):
    n = len(D); changed = True; rounds = 0
    while changed:
        changed = False; rounds += 1
        for y in range(n):
            for x in range(n):
                if x == y: continue
                keep = []
                for s in D[y]:
                    a = x in s
                    if any((y in t) == a and len(s & t) == (16 if a else 12) for t in D[x]): keep.append(s)
                if len(keep) < len(D[y]):
                    D[y] = keep; changed = True
                    if not keep: return y, rounds
    return None, rounds

if __name__ == '__main__':
    name = sys.argv[1]; B = host(name)
    for a in sys.argv:
        if a.startswith('mu='): MU = int(a[3:])
    assert (B == B.T).all() and B.sum(1).tolist() == [55] * 144
    orbs = orbits(B); print(name, 'orbit sizes', [len(o) for o in orbs], flush=True)
    reps = list(range(144)) if 'all' in sys.argv else [o[0] for o in orbs]
    D = {}
    for y in reps:
        t = time.time(); sols, st = candidates(B, y)
        D[y] = sols; print(f'  y={y} candidates={len(sols)} status={st} {time.time()-t:.1f}s', flush=True)
    if 'all' in sys.argv and all(D.values()):
        comp = all(frozenset(x for x in range(144) if x != y and not B[x, y]) - s in D[y] for y in D for s in D[y])
        print('closed under complement within non-neighbors:', comp, flush=True)
        dead, rounds = arc_consistency([D[y] for y in range(144)])
        print('arc consistency:', 'wipe-out at column %s after %d rounds' % (dead, rounds) if dead is not None else 'survives', flush=True)
