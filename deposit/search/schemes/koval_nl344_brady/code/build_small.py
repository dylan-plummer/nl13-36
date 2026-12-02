# NL344-1 (own code): control hosts. Cyclotomic classes of GF(16) (e = 3) and GF(81) (e = 4), Cayley graphs on the
# additive group. GF(p^4) built from a monic quartic whose root is checked to be primitive.
# usage: python3 -I build_small.py <out_npz>
import sys, itertools
import numpy as np
sys.path.insert(0, "/scratch/nl344_2026_11_25/code")
from splitcore import is_srg
def field(p, poly):     # poly: coefficients c0..c3 of x^4 = -(c0 + c1 x + c2 x^2 + c3 x^3)? we use x^4 = sum r_i x^i
    q = p ** 4
    def mulx(v):
        top = v[3]; w = [0, v[0], v[1], v[2]]
        return tuple((w[i] + top * poly[i]) % p for i in range(4))
    pw = [(1, 0, 0, 0)]
    for _ in range(q - 2): pw.append(mulx(pw[-1]))
    assert len(set(pw)) == q - 1, "not primitive"
    assert mulx(pw[-1]) == (1, 0, 0, 0)
    elems = list(itertools.product(range(p), repeat=4))
    idx = {e: i for i, e in enumerate(elems)}
    log = {pw[i]: i for i in range(q - 1)}
    return elems, idx, log
def cyclo(p, poly, e):
    elems, idx, log = field(p, poly)
    q = len(elems)
    sub = lambda a, b: tuple((x - y) % p for x, y in zip(a, b))
    Cs = [np.zeros((q, q), dtype=np.int8) for _ in range(e)]
    for a in elems:
        for b in elems:
            if a != b: Cs[log[sub(b, a)] % e][idx[a], idx[b]] = 1
    return Cs
out = {}
# GF(16): x^4 = x + 1 (x^4 + x + 1 primitive)
C16 = cyclo(2, [1, 1, 0, 0], 3)
for i, C in enumerate(C16): out["GF16_C%d" % i] = C; print("GF16_C%d" % i, is_srg(C.astype(np.int64)))
# GF(81): x^4 = -(x + 2) = 2x + 1  (x^4 + x + 2)
C81 = cyclo(3, [1, 2, 0, 0], 4)
for i, C in enumerate(C81): out["GF81_C%d" % i] = C; print("GF81_C%d" % i, is_srg(C.astype(np.int64)))
for S in [(0, 1), (0, 2), (0, 1, 2)]:
    print("GF81 union", S, is_srg(sum(C81[i].astype(np.int64) for i in S)))
np.savez_compressed(sys.argv[1], **out)
