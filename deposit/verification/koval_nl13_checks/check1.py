# Check 1: rebuild Sections 3-4 of the note from its text alone and test every stated identity.
# Written from the text of the note; no program of the deposit is imported or run. No input files.
# Output: log on stdout; <out_dir>/local_FXY.npy (F, X, Y, D, R, C, T), gensX.json, gens_seed.json for the later checks.
# usage: python3 -I check1.py <out_dir>
import sys, os, itertools, hashlib, json, time
import numpy as np
import pynauty


OUT = sys.argv[1]
t0 = time.time()
def log(*a):
    print(*a, flush=True)

# ---------------------------------------------------------------- Part A
INF = 11
V = list(range(11)) + [INF]
Q = {1, 3, 4, 5, 9}
assert Q == {(x * x) % 11 for x in range(1, 11)}
def add(x, b):
    return INF if x == INF else (x + b) % 11
def mul(x, g):
    return INF if x == INF else (x * g) % 11
half = pow(2, -1, 11)
M0 = [frozenset({INF, 0})] + [frozenset({x, (x * half) % 11}) for x in sorted(Q)]
assert len(set().union(*M0)) == 12 and len(M0) == 6, "M0 perfect matching"
diffs = sorted(min((a - b) % 11, (b - a) % 11) for a, b in (tuple(e) for e in M0[1:]))
assert diffs == [1, 2, 3, 4, 5], diffs
M = {a: [frozenset(add(x, a) for x in e) for e in M0] for a in range(11)}
alledges = [e for a in range(11) for e in M[a]]
assert len(set(alledges)) == 66, "1-factorization of K12"
edge_a = {e: a for a in range(11) for e in M[a]}
h = {a: np.array([1 if (x == INF or ((x - a) % 11) in Q) else -1 for x in V]) for a in range(11)}
for a in range(11):
    assert h[a].sum() == 0
    for b in range(a):
        assert int(h[a] @ h[b]) == 0
        assert len({x for x in V if h[a][x] == 1} & {x for x in V if h[b][x] == 1}) == 3
log("A1 M0 matching, differences distinct up to sign, 1-factorization, h_a orthogonal, positive sets meet in 3: PASS")

idx = lambda i, x: 12 * i + x   # cell (row i, column x)
H = np.zeros((144, 144), dtype=np.int64)
for i in V:
    for j in V:
        if i == j:
            blk = np.ones((12, 12), dtype=np.int64)
        else:
            a = edge_a[frozenset({i, j})]
            blk = np.outer(h[a], h[a])
        H[12 * i:12 * i + 12, 12 * j:12 * j + 12] = blk
assert (H == H.T).all() and (H @ H == 144 * np.eye(144, dtype=np.int64)).all() and (H.sum(1) == 12).all()
J = np.ones((144, 144), dtype=np.int64); I = np.eye(144, dtype=np.int64)
D = (J - H) // 2
def srg(A, want=None):
    n = len(A); k = int(A[0].sum())
    assert (A == A.T).all() and (np.diag(A) == 0).all() and set(np.unique(A)) <= {0, 1} and (A.sum(1) == k).all()
    A2 = A @ A
    lam = set(A2[(A == 1)].tolist()); mu = set(A2[(A == 0) & (np.eye(n) == 0)].tolist())
    assert len(lam) == 1 and len(mu) == 1, (lam, mu)
    p = (n, k, lam.pop(), mu.pop())
    if want: assert p == want, p
    return p
srg(D, (144, 66, 30, 30))
log("A2 Lemma 3.1: H symmetric, H^2=144I, H1=12*1, D=srg(144,66,30,30): PASS")

def f(x):
    if x == INF: return 0
    if x == 0: return INF
    return (-x) % 11 if x in Q else (2 * x) % 11
assert sorted(f(x) for x in V) == sorted(V) and all(f(x) != x for x in V)
assert sorted((f(x) - x) % 11 for x in range(1, 11)) == list(range(1, 11))
for g in Q:
    assert all(f(mul(x, g)) == mul(f(x), g) for x in V), "squares commute with f"
Tblocks = [[idx(i, i) for i in V]] + [[idx(add(i, b), add(f(i), b)) for i in V] for b in range(11)]
Rblocks = [[idx(i, x) for x in V] for i in V]
Cblocks = [[idx(i, x) for i in V] for x in V]
def is_spread(B): return sorted(c for b in B for c in b) == list(range(144)) and all(len(b) == 12 for b in B)
def orth(B1, B2): return all(len(set(a) & set(b)) == 1 for a in B1 for b in B2)
assert is_spread(Tblocks) and is_spread(Rblocks) and is_spread(Cblocks)
assert orth(Rblocks, Cblocks) and orth(Rblocks, Tblocks) and orth(Cblocks, Tblocks)
for b in range(11):
    assert idx(INF, b) in Tblocks[1 + b] and idx(b, INF) in Tblocks[1 + b]
def rel(B):
    A = np.zeros((144, 144), dtype=np.int64)
    for b in B:
        for u in b:
            for v in b:
                if u != v: A[u, v] = 1
    return A
R, C, T = rel(Rblocks), rel(Cblocks), rel(Tblocks)
assert (D * R).sum() == 0 and (D * C).sum() == 0, "rows, columns cocliques of D"
assert (T <= D).all(), "Lemma 3.2: T blocks cliques of D"
# the three preimage sets printed in the proof of Lemma 3.2
want = {0: {0, 2, 6, 7, 8, 10}, 1: {0, 1, 2, 5, 8, 9}, 2: {0, 4, 5, 7, 8, INF}}
for a in (0, 1, 2):
    pos = {INF} | {(a + q) % 11 for q in Q}
    pre = {x for x in V if f(x) in pos}
    assert pre == want[a], (a, pre)
    assert all(len(pre & e) == 1 for e in M[a])
assert all(len(({INF} | Q) & e) == 1 for e in M0)
log("A3 f fixed-point-free permutation, f(x)-x bijective on F11*, commutes with squares; R,C,T pairwise orthogonal spreads;")
log("   T cliques of D; the three printed preimage sets are correct and meet every edge of M_a once: PASS")

F = R + C + T
X = D - T
Y = J - I - D - R - C
srg(F, (144, 33, 12, 6)); srg(X, (144, 55, 22, 20)); srg(Y, (144, 55, 22, 20))
rels = [I, R, C, T, X, Y]
assert (sum(rels) == J).all()
# association scheme: all intersection numbers constant; amorphic: every fusion closes (checked via commuting idempotents)
span = np.stack([r.reshape(-1) for r in rels], 1).astype(np.float64)
for a in range(6):
    for b in range(6):
        P = rels[a] @ rels[b]
        coef = [set(P[rels[c] == 1].tolist()) for c in range(6)]
        assert all(len(s) == 1 for s in coef), (a, b)
        assert (P == rels[b] @ rels[a]).all()
log("A4 Prop 3.3: {I,R,C,T,X,Y} is a commutative association scheme (216 intersection numbers constant);")
log("   F=srg(144,33,12,6) [LS3(12)], X,Y=srg(144,55,22,20) [LS5(12)]: PASS")
# eigenmatrix of the local scheme (exact, integer): common eigenspaces via projections
E0 = J / 144.0
PR = (R + I) / 12.0 - E0; PC = (C + I) / 12.0 - E0; PT = (T + I) / 12.0 - E0
PD = (D + 6 * (I - E0) - 66 * E0) / 12.0
PX = PD - PT
PY = (I - E0) - PD - PR - PC
projs = [E0, PR, PC, PT, PX, PY]
for p in projs:
    assert np.allclose(p @ p, p) and np.allclose(p, p.T)
assert [int(round(np.trace(p))) for p in projs] == [1, 11, 11, 11, 55, 55]
P1 = np.zeros((6, 6), dtype=np.int64)   # P1[a][i] eigenvalue of relation i on eigenspace a
for a, p in enumerate(projs):
    for i, r in enumerate(rels):
        lamv = np.trace(r @ p) / np.trace(p)
        assert np.allclose(r @ p, lamv * p)
        P1[a, i] = int(round(lamv))
log("   local eigenmatrix P1 (rows: const,PR,PC,PT,PX,PY; cols I,R,C,T,X,Y):"); log(P1)

def canon(A):
    n = len(A)
    g = pynauty.Graph(n, adjacency_dict={i: np.nonzero(A[i])[0].tolist() for i in range(n)})
    return g
def cert(A): return hashlib.sha256(pynauty.certificate(canon(A))).hexdigest()
def aut(A):
    gens, m, e, orbits, norb = pynauty.autgrp(canon(A))
    return gens, int(round(m * 10 ** e)), orbits, norb
gX, oX, _, _ = aut(X); gY, oY, _, _ = aut(Y)
log("A5 |Aut X| =", oX, " |Aut Y| =", oY)
assert oX == 190080 and oY == 660
# orbitals of Aut(X): orbits on ordered pairs
par = list(range(144 * 144))
def find(x):
    while par[x] != x:
        par[x] = par[par[x]]; x = par[x]
    return x
for g in gX:
    g = np.array(g)
    img = (g[:, None] * 144 + g[None, :]).reshape(-1)
    for a_, b_ in enumerate(img.tolist()):
        ra, rb = find(a_), find(b_)
        if ra != rb: par[ra] = rb
roots = np.array([find(x) for x in range(144 * 144)]).reshape(144, 144)
orbitals = {}
for r in np.unique(roots):
    m = (roots == r).astype(np.int64); orbitals[int(m[0].sum()) if m.sum() % 144 == 0 else -1] = m
log("   orbital valencies of Aut(X):", sorted(orbitals))
assert sorted(orbitals) == [1, 22, 55, 66]
assert (orbitals[22] == R + T).all() and (orbitals[55] == X).all() and (orbitals[66] == C + Y).all()
log("   Aut(X) has rank 4 with orbital graphs R+T (22), X (55), C+Y (66): PASS")
srg(C + Y, (144, 66, 30, 30))
assert all((C + Y)[np.ix_(b, b)].sum() == 132 for b in Cblocks)
# group preserving a set of colour classes: layered-graph trick with pynauty
def colour_aut(mats):
    k = len(mats); L = max(1, (k).bit_length())
    n = 144
    adj = {v: [] for v in range(n * L)}
    for l in range(L):
        for v in range(n):
            for l2 in range(l + 1, L):
                adj[l * n + v].append(l2 * n + v); adj[l2 * n + v].append(l * n + v)
    for c, Mx in enumerate(mats):
        code = c + 1
        for l in range(L):
            if code >> l & 1:
                us, vs = np.nonzero(Mx)
                for u, v in zip(us.tolist(), vs.tolist()):
                    adj[l * n + u].append(l * n + v)
    g = pynauty.Graph(n * L, adjacency_dict=adj, vertex_coloring=[set(range(l * n, l * n + n)) for l in range(L)])
    gens, m, e, orbits, norb = pynauty.autgrp(g)
    return gens, int(round(m * 10 ** e)), orbits[:n]
_, o_all, orb_all = colour_aut([R, C, T, X, Y])
_, o_XC, _ = colour_aut([X, C])
_, o_grid, _ = colour_aut([X, R, T])
log("   group preserving every class R,C,T,X,Y: order", o_all, "; cell orbits", sorted(np.bincount(np.unique(orb_all, return_inverse=True)[1]).tolist()))
log("   stabilizer of the column spread C in Aut(X): order", o_XC, "; group fixing X, R and T separately: order", o_grid)
assert o_all == 660 and o_XC == 660 and o_grid == 95040
json.dump({"gensX": [list(map(int, g)) for g in gX], "Cblocks": Cblocks, "Rblocks": Rblocks, "Tblocks": Tblocks}, open(os.path.join(OUT, "gensX.json"), "w"))

# lift (Theorem 4.1 / Corollary 4.2)
pts = [(a, b) for a in range(3) for b in range(3)]
dirs = [(1, 0), (0, 1), (1, 1), (1, 2)]
Ld = []
for (dx, dy) in dirs:
    Lm = np.zeros((9, 9), dtype=np.int64)
    for i, p in enumerate(pts):
        for j, q in enumerate(pts):
            if i != j:
                ex, ey = (q[0] - p[0]) % 3, (q[1] - p[1]) % 3
                if (ex * dy - ey * dx) % 3 == 0: Lm[i, j] = 1
    Ld.append(Lm)
assert (sum(Ld) == 1 - np.eye(9, dtype=np.int64)).all()
I9 = np.eye(9, dtype=np.int64)
def lift(Fm, Ks):
    return np.kron(Fm, I9) + sum(np.kron(I + K, L) for K, L in zip(Ks, Ld))
def srg_big(A, want):
    A = A.astype(np.float32)
    n = len(A); k = int(A[0].sum())
    assert (A == A.T).all() and (np.diag(A) == 0).all() and (A.sum(1) == k).all() and ((A == 0) | (A == 1)).all()
    A2 = (A @ A).astype(np.int64)
    Ai = A.astype(np.int64)
    lam = np.unique(A2[Ai == 1]); mu = np.unique(A2[(Ai == 0) & (np.eye(n, dtype=np.int64) == 0)])
    assert len(lam) == 1 and len(mu) == 1, (lam[:5], mu[:5])
    p = (n, k, int(lam[0]), int(mu[0])); assert p == want, p
    return p
seed = lift(F, [X, X, Y, Y])
srg_big(seed, (1296, 481, 172, 182))
log("A6 Corollary 4.2 graph rebuilt from the note text: srg(1296,481,172,182) exact on all pairs: PASS")
G_ = Ld[0] + Ld[1]
assert srg(G_) == (9, 4, 1, 2)
six = []
for pair in itertools.combinations(range(4), 2):
    Ks = [X if d in pair else Y for d in range(4)]
    A = lift(F, Ks); srg_big(A, (1296, 481, 172, 182)); six.append(cert(A))
log("   six choices of the X-directions: all srg; distinct pynauty certificates:", len(set(six)), "(note: one S4-orbit, so 1 expected)")
gs, os_, orbs, norb = aut(seed)
sizes = sorted(np.bincount(np.unique(orbs, return_inverse=True)[1]).tolist())
log("A7 |Aut(seed)| =", os_, "orbits", sizes)
assert os_ == 47520 and sizes == [108, 1188]
json.dump({"gens": [list(map(int, g)) for g in gs]}, open(os.path.join(OUT, "gens_seed.json"), "w"))
seed_cert = cert(seed)
np.save(os.path.join(OUT, "local_FXY.npy"), np.stack([F, X, Y, D, R, C, T]).astype(np.int8))

log("DONE", f"{time.time() - t0:.0f}s")
