# NL344-1: why the BR68 column candidates fail. For column 0 candidates s and every other column y: how many
# candidate pairs pass symmetry (s_0[y] = s_y[0]) and how many pass the srg inner-product condition.
import sys, numpy as np
sys.path.insert(0, "/scratch/nl344_2026_11_25/code")
from splitcore import params
cf, n, mB, mU = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
p = params(n, mB, mU); z = np.load(cf); N = 144
C = [z["y%d" % y].astype(np.int64) for y in range(N)]
c0 = C[0]
print("column-0 candidates (as neighbour lists):")
for s in c0: print("  ", np.nonzero(s)[0].tolist())
print("pairwise overlaps of column-0 candidates:", (c0 @ c0.T).tolist())
sym_ok = 0; both_ok = 0; dead = []
for y in range(1, N):
    S = (c0[:, y][:, None] == C[y][:, 0][None, :])
    G = c0 @ C[y].T; tgt = np.where(c0[:, y][:, None] == 1, p['lamU'], p['muU'])
    ok = S & (G == tgt)
    sym_ok += int(S.any()); both_ok += int(ok.any())
    if not ok.any(): dead.append(y)
print("columns y with a symmetric pair: %d/143; with a fully compatible pair: %d/143" % (sym_ok, both_ok))
print("columns incompatible with EVERY column-0 candidate (first 20):", dead[:20], "count", len(dead))
for a in range(len(c0)):
    cnt = sum(1 for y in range(1, N) if ((c0[a, y] == C[y][:, 0]) & ((c0[a] @ C[y].T) == (p['lamU'] if c0[a, y] else p['muU']))).any())
    print("candidate %d of column 0: supported in %d of 143 other columns" % (a, cnt))
