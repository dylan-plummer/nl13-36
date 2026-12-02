# Check 2: Propositions 5.1 and 5.2 of the note, recomputed from the X and Y of check1.py.
# Input: <out_dir>/local_FXY.npy (check1.py) and graphs38.json (check1b.py); the deposit files only for comparison.
# usage: python3 -I check2.py <out_dir> [<deposit_dir>]
import sys, os, json, time, hashlib, itertools
from collections import Counter, defaultdict
import numpy as np
import pynauty
OUT = sys.argv[1]
t0 = time.time()
def log(*a): print(*a, flush=True)
loc = np.load(os.path.join(OUT, "local_FXY.npy")).astype(np.int64)
F, X, Y = loc[0], loc[1], loc[2]
n = 144
I = np.eye(n, dtype=np.int64); J = np.ones((n, n), dtype=np.int64)
FULL = (1 << n) - 1

def pg(A):
    return pynauty.Graph(len(A), adjacency_dict={i: np.nonzero(A[i])[0].tolist() for i in range(len(A))})
def cert(A): return hashlib.sha256(pynauty.certificate(pg(A))).hexdigest()
def autg(A):
    gens, m, e, orbits, norb = pynauty.autgrp(pg(A))
    return [list(g) for g in gens], int(round(m * 10 ** e))
def srg(A, want):
    k = int(A[0].sum())
    assert (A == A.T).all() and (np.diag(A) == 0).all() and set(np.unique(A)) <= {0, 1} and (A.sum(1) == k).all()
    A2 = A @ A; m = len(A)
    lam = set(A2[A == 1].tolist()); mu = set(A2[(A == 0) & (np.eye(m) == 0)].tolist())
    assert (m, k, lam, mu) == (want[0], want[1], {want[2]}, {want[3]}), (m, k, lam, mu)

def cocliques12(B):
    non = [0] * n
    for v in range(n):
        m = 0
        for w in np.nonzero(B[v] == 0)[0].tolist():
            if w != v: m |= 1 << w
        non[v] = m
    out = []
    def rec(mask, cand, size):
        if size == 12:
            out.append(mask); return
        while cand:
            if size + bin(cand).count("1") < 12: return
            low = cand & -cand
            v = low.bit_length() - 1
            cand ^= low
            rec(mask | low, cand & non[v], size + 1)
    rec(0, FULL, 0)
    return out

def analyse(B, name):
    """all 12-cocliques, all spreads, all nets of B; orbits of nets under Aut(B); residual B' per net"""
    srg(B, (144, 55, 22, 20))
    gens, order = autg(B)
    cocl = cocliques12(B)
    nc = len(cocl)
    cidx = {m: i for i, m in enumerate(cocl)}
    through = defaultdict(list)
    for i, m in enumerate(cocl):
        mm = m
        while mm:
            low = mm & -mm; through[low.bit_length() - 1].append(i); mm ^= low
    # spreads by exact cover
    spreads = []
    def cover(used, chosen):
        if used == FULL:
            spreads.append(tuple(sorted(chosen))); return
        p = (~used & FULL); p = (p & -p).bit_length() - 1
        for i in through[p]:
            if cocl[i] & used == 0:
                cover(used | cocl[i], chosen + [i])
    cover(0, [])
    spreads = sorted(set(spreads))
    ns = len(spreads)
    # orthogonality: s orth t iff every block of s meets every block of t (then exactly once)
    bad = []
    for i in range(nc):
        b = 0
        for j in range(nc):
            if bin(cocl[i] & cocl[j]).count("1") != 1: b |= 1 << j
        bad.append(b)
    smask = [sum(1 << i for i in s) for s in spreads]
    sbad = [0] * ns
    for a, s in enumerate(spreads):
        for i in s: sbad[a] |= bad[i]
    orthn = [set() for _ in range(ns)]
    for a in range(ns):
        for b in range(a + 1, ns):
            if sbad[a] & smask[b] == 0:
                orthn[a].add(b); orthn[b].add(a)
    nets = []
    for a in range(ns):
        for b in orthn[a]:
            if b > a:
                for c in orthn[a] & orthn[b]:
                    if c > b: nets.append((a, b, c))
    # orbits of nets under Aut(B)
    sidx = {s: i for i, s in enumerate(spreads)}
    cperm = []
    for g in gens:
        pm = []
        for m in cocl:
            im = 0; mm = m
            while mm:
                low = mm & -mm; im |= 1 << g[low.bit_length() - 1]; mm ^= low
            pm.append(cidx[im])
        cperm.append(pm)
    sperm = [[sidx[tuple(sorted(pm[i] for i in s))] for s in spreads] for pm in cperm]
    nidx = {t: i for i, t in enumerate(nets)}
    par = list(range(len(nets)))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    for sp in sperm:
        for i, t in enumerate(nets):
            j = nidx[tuple(sorted(sp[a] for a in t))]
            ri, rj = find(i), find(j)
            if ri != rj: par[ri] = rj
    orbs = defaultdict(list)
    for i in range(len(nets)): orbs[find(i)].append(i)
    log(f"{name}: |Aut|={order} 12-cocliques={nc} spreads={ns} orthogonal pairs={sum(len(o) for o in orthn)//2} nets={len(nets)} net orbits={len(orbs)} orbit sizes={sorted(len(v) for v in orbs.values())}  [{time.time()-t0:.0f}s]")
    def netF(t):
        Fm = np.zeros((n, n), dtype=np.int64)
        for a in t:
            for i in spreads[a]:
                vs = [v for v in range(n) if cocl[i] >> v & 1]
                Fm[np.ix_(vs, vs)] = 1
        Fm[np.diag_indices(n)] = 0
        return Fm
    reps = []
    for r, members in sorted(orbs.items(), key=lambda kv: kv[1][0]):
        t = nets[members[0]]
        Fm = netF(t)
        srg(Fm, (144, 33, 12, 6))
        Bp = J - I - Fm - B
        srg(Bp, (144, 55, 22, 20))
        reps.append(dict(size=len(members), F=Fm, Bp=Bp, cert=cert(Bp)))
    return dict(order=order, ncocl=nc, nspreads=ns, nnets=len(nets), reps=reps, gens=gens)

hosts = {}          # cert -> (name, matrix)
cX, cY = cert(X), cert(Y)
queue = [("X", X), ("Y", Y)]
known = {cX: "X", cY: "Y"}
results = {}
while queue:
    name, B = queue.pop(0)
    res = analyse(B, name)
    results[name] = res
    hosts[name] = B
    tgt = Counter()
    for r in res["reps"]:
        if r["cert"] not in known:
            nm = f"W{len(known)-1}"
            known[r["cert"]] = nm; queue.append((nm, r["Bp"]))
        tgt[known[r["cert"]]] += 1
    cnt_nets = Counter()
    for r in res["reps"]: cnt_nets[known[r["cert"]]] += r["size"]
    log(f"   nets of {name} lead to (net orbits): {dict(tgt)} ; (nets): {dict(cnt_nets)}")
log("closure: hosts found =", len(known), {v: results[v]["order"] for v in known.values()})

# compare with the deposit's host files (data)
if len(sys.argv) > 2:
    DEP = sys.argv[2]
    def g6(path):
        s = open(path, "rb").read().strip()
        b = [c - 63 for c in s]; assert b[0] == 63; m = (b[1] << 12) | (b[2] << 6) | b[3]; assert m == 144; b = b[3:]
        bits = np.unpackbits(np.array(b[1:], dtype=np.uint8)[:, None], axis=1)[:, 2:].reshape(-1)
        A = np.zeros((m, m), dtype=np.int64); iu = np.triu_indices(m, 1); order = np.lexsort((iu[0], iu[1]))
        A[iu[0][order], iu[1][order]] = bits[:m * (m - 1) // 2]
        return A + A.T
    for z in ("Z2", "Z3", "Z4"):
        c = cert(g6(os.path.join(DEP, "family", "graphs", f"closure_{z}.g6")))
        log(f"   deposit closure_{z} is our host", known.get(c, "NOT FOUND"))

# ---------------- Proposition 5.2
# decomposition classes = net orbits of Y (every decomposition contains a copy of Y if the closure table holds)
allY = all(known[r["cert"]] == "Y" for nm in results if nm != "Y" for r in results[nm]["reps"])
noYY = all(known[r["cert"]] != "Y" for r in results["Y"]["reps"])
log("every net of a host other than Y leads to Y:", allY, "; no net of Y leads to Y:", noYY)
pts = [(a, b) for a in range(3) for b in range(3)]
Ld = []
for (dx, dy) in [(1, 0), (0, 1), (1, 1), (1, 2)]:
    Lm = np.zeros((9, 9), dtype=np.int64)
    for i, p in enumerate(pts):
        for j, q in enumerate(pts):
            if i != j and (((q[0] - p[0]) * dy - (q[1] - p[1]) * dx) % 3 == 0): Lm[i, j] = 1
    Ld.append(Lm)
I9 = np.eye(9, dtype=np.int64)
def lift(Fm, Ks):
    A = np.kron(Fm, I9) + sum(np.kron(I + K, L) for K, L in zip(Ks, Ld))
    Af = A.astype(np.float32); A2 = (Af @ Af).astype(np.int64)
    assert (A.sum(1) == 481).all() and set(np.unique(A)) == {0, 1}
    assert (A2 == 299 * np.eye(1296, dtype=np.int64) - 10 * A + 182).all()
    return A
dep38 = {}
p38 = os.path.join(OUT, "graphs38.json")
if os.path.exists(p38):
    dep38 = {tuple(tuple(x) for x in v["k4_hist"]): k for k, v in json.load(open(p38)).items()}
    assert len(dep38) == 38
found = {}       # cert -> description
def k4hist(A):
    # plane translations are automorphisms of every lift, so the count depends only on the cell: 144 vertices suffice
    Af = A.astype(np.float32); cnt = []
    for cell in range(144):
        nb = np.nonzero(A[9 * cell])[0]
        S = Af[np.ix_(nb, nb)]
        cnt.append(int((S * (S @ S)).sum(dtype=np.float64)) // 6)
    c = Counter(cnt)
    return tuple((v, 9 * m) for v, m in sorted(c.items()))
def record(A, desc):
    # identification by the distribution of 4-cliques through a vertex (the invariant named in the note)
    c = k4hist(A)
    found.setdefault(c, []).append(desc)
    return dep38.get(c, "?")
# canonical copy of each F'
byF = defaultdict(list)
for ti, r in enumerate(results["Y"]["reps"]):
    g = pg(r["F"]); lab = pynauty.canon_label(g)
    lab = np.array(lab)
    Fc = r["F"][np.ix_(lab, lab)]
    key = Fc.tobytes()
    byF[key].append((ti, Fc, Y[np.ix_(lab, lab)], r["Bp"][np.ix_(lab, lab)], known[r["cert"]]))
log("Prop 5.2: decomposition classes (net orbits of Y):", len(results["Y"]["reps"]), "; isomorphism classes of F':", len(byF))
first = []; second = []; unpaired_total = 0
for fi, (key, lst) in enumerate(sorted(byF.items(), key=lambda kv: kv[1][0][0])):
    Fc = lst[0][1]
    N = J - I - Fc
    gens, oF = autg(Fc)
    # all labelled constituents on Fc: orbit of the transported ones under Aut(Fc)
    def kb(M): return np.packbits(M.astype(np.uint8)).tobytes()
    cons = {}
    stack = []
    for (ti, _, Yc, Bc, hn) in lst:
        for M, nm in ((Yc, "Y"), (Bc, hn)):
            k = kb(M)
            if k not in cons: cons[k] = (M, nm, ti); stack.append(k)
    while stack:
        k = stack.pop(); M, nm, ti = cons[k]
        for g in gens:
            g = np.array(g)
            M2 = np.zeros_like(M); M2[np.ix_(g, g)] = M
            k2 = kb(M2)
            if k2 not in cons: cons[k2] = (M2, nm, ti); stack.append(k2)
    keys = sorted(cons)
    decs = sorted({tuple(sorted((k, kb(N - cons[k][0])))) for k in keys})
    assert all(d[1] in cons for d in decs)
    # every multiset of 4 constituents with sum 2N (paired or not): pair sums
    Ms = {k: cons[k][0] for k in keys}
    pairsum = defaultdict(list)
    for a, b in itertools.combinations_with_replacement(range(len(keys)), 2):
        pairsum[(Ms[keys[a]] + Ms[keys[b]]).astype(np.int8).tobytes()].append((a, b))
    quads = set()
    for sk, ab in pairsum.items():
        comp = (2 * N - np.frombuffer(sk, dtype=np.int8).reshape(n, n)).astype(np.int8).tobytes()
        for p1 in ab:
            for p2 in pairsum.get(comp, []):
                quads.add(tuple(sorted(p1 + p2)))
    kpos = {k: i for i, k in enumerate(keys)}
    partner = {kpos[k]: kpos[kb(N - cons[k][0])] for k in keys}
    def paired(qd):
        c = Counter(qd)
        return all(c[i] == c[partner[i]] for i in c)
    unp = [qd for qd in quads if not paired(qd)]
    unpaired_total += len(unp)
    # orbits of quads under Aut(Fc)
    gperm = []
    for g in gens:
        g = np.array(g); pm = []
        for k in keys:
            M2 = np.zeros((n, n), dtype=np.int64); M2[np.ix_(g, g)] = Ms[k]; pm.append(kpos[kb(M2)])
        gperm.append(pm)
    seen = set(); orbreps = []
    for qd in sorted(quads):
        if qd in seen: continue
        orbreps.append(qd); seen.add(qd); st = [qd]
        while st:
            w = st.pop()
            for pm in gperm:
                w2 = tuple(sorted(pm[i] for i in w))
                if w2 not in seen: seen.add(w2); st.append(w2)
    k1 = k2 = 0
    for qd in orbreps:
        c = Counter(qd)
        kind = 1 if len(c) == 2 else 2
        # order as (B1, B1', B2, B2') ; any order is S4-equivalent
        A = lift(Fc, [Ms[keys[i]] for i in qd])
        nm = record(A, (fi, qd, kind))
        (first if kind == 1 else second).append(nm)
        if kind == 1: k1 += 1
        else: k2 += 1
    log(f"  F' class {fi}: |Aut F'|={oF} classes of decompositions here={len(lst)} labelled constituents={len(keys)} labelled decompositions={len(decs)} balanced quadruples={len(quads)} unpaired={len(unp)} orbits: first kind {k1}, second kind {k2}  [{time.time()-t0:.0f}s]")
log("Prop 5.2 totals: orbits of first kind", len(first), "; of second kind", len(second), "; unpaired balanced quadruples", unpaired_total)
log("distinct 4-clique distributions among all lifts:", len(found))
log("first-kind classes:", len(set(first)), sorted(set(first)))
log("second-kind classes:", len(set(second)), sorted(set(second)))
log("classes both kinds:", sorted(set(first) & set(second)))
if dep38:
    log("lifts not among the deposit's 38:", sum(1 for c in found if c not in dep38), "; deposit graphs not reached:", sorted(set(dep38.values()) - {dep38[c] for c in found if c in dep38}))
log("DONE", f"{time.time()-t0:.0f}s")
