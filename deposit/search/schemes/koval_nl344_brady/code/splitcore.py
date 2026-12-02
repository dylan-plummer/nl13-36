# SPLIT445-1 core (own code). Exact model of the amorphic split J - I - B = U + V with
#   B of type LS_mB(n), U of type LS_mU(n), V of type LS_mV(n), mB + mU + mV = n + 1,
#   (B + mB I)(U + mU I) = mB mU J   (linear in U),  U srg(n^2, mU(n-1), n-2+(mU-1)(mU-2), mU(mU-1)).
# Entry (x, y) of the linear identity, with U inside the complement of B:
#   x = y        : no condition beyond U * B = 0
#   x ~_B y      : |N_U(y) & N_B(x)| = mU (mB - 1)
#   x !~_B y     : |N_U(y) & N_B(x)| + mB U_xy = mB mU
# A column s_y = N_U(y) (a subset of the B-non-neighbours of y, size mU(n-1)) satisfying the column identities is a
# "candidate". The srg condition on U is pairwise in columns: |s_x & s_y| = lam_U if y in s_x else mu_U, together with
# symmetry y in s_x <=> x in s_y. So the whole problem is a binary CSP on columns with domains = candidates.
import numpy as np

def params(n, mB, mU):
    mV = n + 1 - mB - mU
    kU = mU * (n - 1)
    lamU = n - 2 + (mU - 1) * (mU - 2)
    muU = mU * (mU - 1)
    return dict(mV=mV, kU=kU, lamU=lamU, muU=muU)

def is_srg(A):
    m = A.shape[0]
    A = A.astype(np.int64)
    if not ((A == A.T).all() and (np.diag(A) == 0).all()): return None
    deg = set(A.sum(1).tolist())
    if len(deg) != 1: return None
    A2 = A @ A
    lam = set(A2[A == 1].tolist()); mu = set(A2[(A == 0) & ~np.eye(m, dtype=bool)].tolist())
    if len(lam) > 1 or len(mu) > 1: return None
    return (m, deg.pop(), lam.pop() if lam else None, mu.pop() if mu else None)

def check_split(B, U, n, mB, mU):
    """Exact check of a split (returns list of failures; empty = valid)."""
    N = n * n
    B = B.astype(np.int64); U = U.astype(np.int64)
    I = np.eye(N, dtype=np.int64); J = np.ones((N, N), dtype=np.int64)
    p = params(n, mB, mU)
    bad = []
    if not ((U == U.T).all() and (np.diag(U) == 0).all() and set(np.unique(U)) <= {0, 1}): bad.append("U not a graph")
    if (U * B).sum(): bad.append("U meets B")
    if not ((B + mB * I) @ (U + mU * I) == mB * mU * J).all(): bad.append("linear identity fails")
    Ap = U @ U
    if not (Ap == (p['kU'] - p['muU']) * I + (p['lamU'] - p['muU']) * U + p['muU'] * J).all(): bad.append("U not srg")
    Vm = J - I - B - U
    if is_srg(Vm) != (N, p['mV'] * (n - 1), n - 2 + (p['mV'] - 1) * (p['mV'] - 2), p['mV'] * (p['mV'] - 1)):
        bad.append("V not LS_mV")
    return bad

def column_system(B, y, n, mB, mU):
    """Return (Nbar list, list of (index list, coefficient-of-own-var index or None, rhs))."""
    N = B.shape[0]
    Nbar = [x for x in range(N) if x != y and B[y, x] == 0]
    idx = {x: i for i, x in enumerate(Nbar)}
    eqs = []
    for x in range(N):
        if x == y: continue
        terms = [idx[z] for z in np.nonzero(B[x])[0] if z in idx]
        if B[x, y]:
            eqs.append((terms, None, mU * (mB - 1)))
        else:
            eqs.append((terms, idx[x], mB * mU))
    return Nbar, idx, eqs

def cand_cpsat(B, y, n, mB, mU, tlimit=600.0, cap=10**7):
    from ortools.sat.python import cp_model
    p = params(n, mB, mU)
    Nbar, idx, eqs = column_system(B, y, n, mB, mU)
    m = cp_model.CpModel()
    s = [m.NewBoolVar("s%d" % i) for i in range(len(Nbar))]
    m.Add(sum(s) == p['kU'])
    for terms, own, rhs in eqs:
        e = sum(s[t] for t in terms)
        if own is not None: e = e + mB * s[own]
        m.Add(e == rhs)
    sols = []
    class CB(cp_model.CpSolverSolutionCallback):
        def __init__(self):
            super().__init__()
        def on_solution_callback(self):
            sols.append([i for i in range(len(s)) if self.Value(s[i])])
            if len(sols) >= cap: self.StopSearch()
    sv = cp_model.CpSolver()
    sv.parameters.enumerate_all_solutions = True
    sv.parameters.num_workers = 1
    sv.parameters.max_time_in_seconds = tlimit
    st = sv.Solve(m, CB())
    status = sv.StatusName(st)
    complete = status in ("OPTIMAL", "INFEASIBLE") and len(sols) < cap
    N = B.shape[0]
    out = np.zeros((len(sols), N), dtype=np.uint8)
    for r, sl in enumerate(sols):
        for i in sl: out[r, Nbar[i]] = 1
    # canonical order
    if len(out):
        order = np.lexsort(out.T[::-1])
        out = out[order]
    return out, status, complete, sv.WallTime()
