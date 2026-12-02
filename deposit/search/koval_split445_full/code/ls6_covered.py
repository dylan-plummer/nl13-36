# SPLIT445-1: a Latin square of order 6 in which EVERY cell lies on a transversal (so every column of the LS1 model
# has candidates), for a planted INFEASIBLE case that must be decided at the CSP level (no mate: Tarry 1900).
# usage: python3 -I ls6_covered.py <small_npz_in> <out_npz>
import sys, itertools, random
import numpy as np
inp, outp = sys.argv[1], sys.argv[2]
rng = random.Random(7)
def rand_ls():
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
    fill(0); return sq
for trial in range(20000):
    sq = rand_ls()
    tr = [p for p in itertools.permutations(range(6)) if len({sq[r][p[r]] for r in range(6)}) == 6]
    cov = {(r, p[r]) for p in tr for r in range(6)}
    if len(cov) == 36: break
print("trial", trial, "transversals", len(tr), "covered cells", len(cov), sq)
A = np.zeros((36, 36), dtype=np.int8)
for r1, c1, r2, c2 in itertools.product(range(6), repeat=4):
    if (r1, c1) != (r2, c2) and (r1 == r2 or c1 == c2 or sq[r1][c1] == sq[r2][c2]): A[r1 * 6 + c1, r2 * 6 + c2] = 1
d = dict(np.load(inp)); d["LS6_cov"] = A
np.savez_compressed(outp, **d)
