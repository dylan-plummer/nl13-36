# NL344-1 symmetric layer, ENGINE 2 (C DFS with exact RREF rows instead of CP-SAT; same orbital system builder). For a host B and a group H <= Aut(B) (generators as 0-based permutations),
# decide the H-INVARIANT splits: U = sum of H-orbitals on ordered pairs (symmetric unions), disjoint from B and I,
# with the linear identity (B + a I)(U + b I) = ab J  (signed convention: a = mB, b = mU; NL_g(n) -> a = -g),
# checked on one representative pair per H-orbital (both sides are H-invariant). All 0/1 solutions are enumerated
# with CP-SAT (cap); every solution U is then exact-checked (U srg with the target parameters; V srg; full identity).
# usage: python3 -I sym_layer.py <hosts_npz> <B> <n> <mB> <mU> <subgroups_file> <cap> <tlimit_per_group> [first last]
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import subprocess
from math import gcd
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
    reps = {}
    for x in range(N):
        for y in range(N):
            if x != y: reps.setdefault(lab[x, y], (x, y))
    rows = []
    for x in range(N):
        cnt = np.bincount(sym[x][sym[x] >= 0], minlength=nv)
        rows.append(({int(i): int(cnt[i]) for i in np.nonzero(cnt)[0]}, p['kU']))
    infeasible_const = False
    for r, (x, y) in reps.items():
        zs = np.nonzero(B[x])[0]
        col = sym[zs, y]; col = col[col >= 0]
        cnt = np.bincount(col, minlength=nv)
        c = {int(i): int(cnt[i]) for i in np.nonzero(cnt)[0]}
        if sym[x, y] >= 0: c[int(sym[x, y])] = c.get(int(sym[x, y]), 0) + a
        c = {k: v for k, v in c.items() if v}
        rhs = a * b - b * int(B[x, y])
        if not c:
            if rhs != 0: infeasible_const = True
            continue
        rows.append((c, rhs))
    # dedupe, then exact fraction-free RREF (integer rows, gcd-normalised)
    uniq = {}
    for c, rhs in rows: uniq[(tuple(sorted(c.items())), rhs)] = (c, rhs)
    rows = list(uniq.values())
    M = [[0] * nv + [rhs] for _, rhs in rows]
    for i, (c, rhs) in enumerate(rows):
        for k, v in c.items(): M[i][k] = v
    def norm(r):
        g = 0
        for v in r: g = gcd(g, v)
        if g > 1: r = [v // g for v in r]
        return r
    piv = 0; pivcols = []
    for colj in range(nv):
        pr = next((i for i in range(piv, len(M)) if M[i][colj] != 0), None)
        if pr is None: continue
        M[piv], M[pr] = M[pr], M[piv]
        P = M[piv]
        for i in range(len(M)):
            if i != piv and M[i][colj] != 0:
                f1, f2 = P[colj], M[i][colj]
                M[i] = norm([f1 * a_ - f2 * b_ for a_, b_ in zip(M[i], P)])
        M[piv] = norm(M[piv]); pivcols.append(colj); piv += 1
    lines = []
    for c, rhs in rows:
        lines.append("%d %d" % (rhs, len(c)) + "".join(" %d %d" % kv for kv in sorted(c.items())))
    for i in range(len(M)):
        tt = [(j, M[i][j]) for j in range(nv) if M[i][j] != 0]
        if not tt:
            if M[i][-1] != 0: infeasible_const = True
            continue
        lines.append("%d %d" % (M[i][-1], len(tt)) + "".join(" %d %d" % q for q in tt))
    if infeasible_const: lines.append("1 0")
    inp = "%d %d\n" % (nv, len(lines)) + "\n".join(lines) + "\n"
    try:
        r = subprocess.run([os.path.dirname(os.path.abspath(__file__)) + "/cand_dfs2"], input=inp, capture_output=True, text=True, timeout=tl)
        out = r.stdout.strip().splitlines(); status = "COMPLETE"
        assert out and out[-1].startswith("COUNT"), (r.stdout[-200:], r.stderr[-200:])
        solsl = out[:-1]
    except subprocess.TimeoutExpired as e:
        status = "TIMEOUT"; solsl = []
    nsrg = 0; nearU = 0; hits = []
    for l in solsl:
        on = np.zeros(nv, dtype=bool)
        for t in l.split(): on[int(t)] = True
        U = np.zeros((N, N), dtype=np.int64); mask = sym >= 0; U[mask] = on[sym[mask]]
        if is_srg(U) == (N, p['kU'], p['lamU'], p['muU']):
            nearU += 1
            if not check_split(B, U, n, a, b): nsrg += 1; hits.append(U.astype(np.int8))
    print("%s | vars %d rank %d | DFS2 %s solutions %d | U srg %d | valid splits %d | %.1fs"
          % (head, nv, piv, status, len(solsl), nearU, nsrg, time.time() - t0), flush=True)
    if hits:
        tag = os.path.basename(subf).replace(".txt", "")
        np.savez_compressed("/scratch/nl344_2026_11_25/data/symhits2_%s_%s_%d.npz" % (bexpr.replace("+", "_"), tag, si + 1), *hits)
        if N == 144: print("!!! TARGET SPLIT FOUND (exact-checked) in", head, flush=True)
