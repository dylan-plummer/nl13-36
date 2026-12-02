# SPLIT445-1: build the five LS5(12) hosts. Own code. X, Y rebuilt from the written construction (same logic as
# our verified check_nl13.py); Z2, Z3, Z4 decoded (own decoder) from the deposit graph6 files read AS DATA.
# usage: python3 -I build_local.py <deposit_dir> <out_npz>
import sys, itertools
import numpy as np

dep, outp = sys.argv[1], sys.argv[2]
INF = 11
V = list(range(12))
Q = {1, 3, 4, 5, 9}
inv2 = 6
def add(x, a): return INF if x == INF else (x + a) % 11
M0 = [(INF, 0)] + [(x, (x * inv2) % 11) for x in sorted(Q)]
pairclass = {}
for a in range(11):
    for p, q in M0:
        pairclass[frozenset((add(p, a), add(q, a)))] = a
assert len(pairclass) == 66
h = {a: np.array([1 if (x == INF or (x - a) % 11 in Q) else -1 for x in V]) for a in range(11)}
n = 144
def cell(i, x): return 12 * i + x
H = np.zeros((n, n), dtype=np.int64)
for i in V:
    for j in V:
        Bk = np.ones((12, 12), dtype=np.int64) if i == j else np.outer(h[pairclass[frozenset((i, j))]], h[pairclass[frozenset((i, j))]])
        H[12 * i:12 * i + 12, 12 * j:12 * j + 12] = Bk
assert (H @ H == 144 * np.eye(n, dtype=np.int64)).all()
J = np.ones((n, n), dtype=np.int64); I = np.eye(n, dtype=np.int64)
D = (J - H) // 2
R = np.zeros((n, n), dtype=np.int64); C = np.zeros((n, n), dtype=np.int64)
for i, x, j, y in itertools.product(V, V, V, V):
    if (i, x) != (j, y):
        if i == j: R[cell(i, x), cell(j, y)] = 1
        if x == y: C[cell(i, x), cell(j, y)] = 1
def f(x):
    if x == INF: return 0
    if x == 0: return INF
    return (-x) % 11 if x in Q else (2 * x) % 11
sets = [[cell(i, i) for i in V]] + [[cell(add(i, b), add(f(i), b)) for i in V] for b in range(11)]
assert sorted(sum(sets, [])) == list(range(n))
T = np.zeros((n, n), dtype=np.int64)
for s in sets:
    for u in s:
        for w in s:
            if u != w: T[u, w] = 1
assert (D * T).sum() == T.sum()
X = D - T; Y = J - I - D - R - C; F = R + C + T

def srg(A):
    m = A.shape[0]
    if not ((A == A.T).all() and (np.diag(A) == 0).all()): return None
    deg = set(A.sum(1).tolist())
    if len(deg) != 1: return None
    A2 = A @ A
    lam = set(A2[A == 1].tolist()); mu = set(A2[(A == 0) & ~np.eye(m, dtype=bool)].tolist())
    if len(lam) != 1 or len(mu) != 1: return None
    return (m, deg.pop(), lam.pop(), mu.pop())

def g6_decode(s):
    b = [ord(c) - 63 for c in s.strip()]
    if b[0] == 63:
        m = (b[1] << 12) | (b[2] << 6) | b[3]; rest = b[4:]
    else:
        m = b[0]; rest = b[1:]
    bits = np.unpackbits(np.array(rest, dtype=np.uint8)[:, None], axis=1)[:, 2:].ravel()
    A = np.zeros((m, m), dtype=np.int64)
    iu = [(i, j) for j in range(1, m) for i in range(j)]
    ii = np.array([p[0] for p in iu]); jj = np.array([p[1] for p in iu])
    vals = bits[:len(iu)].astype(np.int64)
    assert not bits[len(iu):].any()
    A[ii, jj] = vals; A[jj, ii] = vals
    return A

out = dict(X=X, Y=Y, F=F, R=R, C=C, T=T, D=D)
for z in ("Z2", "Z3", "Z4"):
    with open("%s/family/graphs/closure_%s.g6" % (dep, z)) as fh:
        lines = [l for l in fh if l.strip()]
    assert len(lines) == 1
    out[z] = g6_decode(lines[0])
for k, A in out.items():
    print(k, srg(A))
for k in ("X", "Y", "Z2", "Z3", "Z4"):
    assert srg(out[k]) == (144, 55, 22, 20), k
# complement split check for the control: J - I - X = F + Y
assert ((J - I - X) == F + Y).all() and (F * Y).sum() == 0
print("control split J-I-X = F + Y: ok")
np.savez_compressed(outp, **{k: v.astype(np.int8) for k, v in out.items()})
print("saved", outp)
