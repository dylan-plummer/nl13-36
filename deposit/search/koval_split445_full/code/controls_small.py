# SPLIT445-1: small control hosts (own code).
#  n = 8: AG(2,8) parallel classes L_0..L_8 (each LS1(8)); unions give LS_m(8).
#  n = 6: Latin-square graphs (rows+cols+symbols, LS3(6)) for the planted INFEASIBLE case (no orthogonal mate of
#         order 6, Tarry 1900), and the rook graph LS2(6) for a small positive.
# usage: python3 -I controls_small.py <out_npz>
import sys, itertools, random
import numpy as np

outp = sys.argv[1]
# GF(8) = F2[x]/(x^3+x+1)
def gmul(a, b):
    r = 0
    for i in range(3):
        if (b >> i) & 1: r ^= a << i
    for d in (4, 3):
        if (r >> d) & 1: r ^= 0b1011 << (d - 3)
    return r
assert all(any(gmul(a, b) == 1 for b in range(1, 8)) for a in range(1, 8))
pts = [(x, y) for x in range(8) for y in range(8)]
pid = {p: i for i, p in enumerate(pts)}
classes = []
for m in range(8):   # y = m x + b
    L = np.zeros((64, 64), dtype=np.int8)
    for b in range(8):
        line = [pid[(x, gmul(m, x) ^ b)] for x in range(8)]
        for u in line:
            for w in line:
                if u != w: L[u, w] = 1
    classes.append(L)
L = np.zeros((64, 64), dtype=np.int8)
for c in range(8):
    line = [pid[(c, y)] for y in range(8)]
    for u in line:
        for w in line:
            if u != w: L[u, w] = 1
classes.append(L)
S = sum(c.astype(np.int64) for c in classes)
assert (S == 1 - np.eye(64, dtype=np.int64)).all()

def lsgraph(Lsq):
    n = len(Lsq)
    A = np.zeros((n * n, n * n), dtype=np.int8)
    for r1, c1, r2, c2 in itertools.product(range(n), repeat=4):
        if (r1, c1) != (r2, c2) and (r1 == r2 or c1 == c2 or Lsq[r1][c1] == Lsq[r2][c2]):
            A[r1 * n + c1, r2 * n + c2] = 1
    return A
def rook(n):
    A = np.zeros((n * n, n * n), dtype=np.int8)
    for r1, c1, r2, c2 in itertools.product(range(n), repeat=4):
        if (r1, c1) != (r2, c2) and (r1 == r2 or c1 == c2):
            A[r1 * n + c1, r2 * n + c2] = 1
    return A
def transversals(Lsq):
    n = len(Lsq)
    return sum(1 for p in itertools.permutations(range(n)) if len({Lsq[r][p[r]] for r in range(n)}) == n)
cyc6 = [[(r + c) % 6 for c in range(6)] for r in range(6)]
# a Latin square of order 6 with many transversals: random search (deterministic seed)
rng = random.Random(20261124)
best = None
for trial in range(4000):
    sq = [[None] * 6 for _ in range(6)]
    def fill(k):
        if k == 36: return True
        r, c = divmod(k, 6)
        syms = list(range(6)); rng.shuffle(syms)
        for s in syms:
            if all(sq[r][j] != s for j in range(c)) and all(sq[i][c] != s for i in range(r)):
                sq[r][c] = s
                if fill(k + 1): return True
        sq[r][c] = None
        return False
    fill(0)
    t = transversals(sq)
    if best is None or t > best[0]: best = (t, [row[:] for row in sq])
    if t >= 8: break
print("cyclic Z6 transversals:", transversals(cyc6), " random square transversals:", best[0], best[1])
out = {"AG8_%d" % i: c for i, c in enumerate(classes)}
out["LS6_cyc"] = lsgraph(cyc6)
out["LS6_rnd"] = lsgraph(best[1])
out["ROOK6"] = rook(6)
np.savez_compressed(outp, **out)
print("saved", outp)
