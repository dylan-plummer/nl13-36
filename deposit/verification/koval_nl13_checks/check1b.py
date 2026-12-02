# Check 1b: the graph6 files of the deposit, read as data (Part B: the 38 graphs; Part C: the 144-point files),
# the eigenvalue tables of Section 6 (Part D) and the fusion count over all 2^29 colourings (Part E).
# Automorphism groups of the 1296-vertex graphs are taken from Traces (dreadnaut "At"); the 38 graphs are told apart
# by the distribution of 4-cliques through a vertex. Needs <out_dir>/local_FXY.npy from check1.py.
# usage: python3 -I check1b.py <deposit_dir> <out_dir>
import sys, os, itertools, hashlib, json, time, subprocess, re
import numpy as np
import pynauty
DEP = sys.argv[1]; OUT = sys.argv[2]
t0 = time.time()
def log(*a): print(*a, flush=True)
loc = np.load(os.path.join(OUT, "local_FXY.npy")).astype(np.int64)
F, X, Y, D, R, C, T = loc
I = np.eye(144, dtype=np.int64); J = np.ones((144, 144), dtype=np.int64)
P1 = np.array([[1,11,11,11,55,55],[1,11,-1,-1,-5,-5],[1,-1,11,-1,-5,-5],[1,-1,-1,11,-5,-5],[1,-1,-1,-1,7,-5],[1,-1,-1,-1,-5,7]])
def srg(A, want=None):
    n = len(A); k = int(A[0].sum())
    assert (A == A.T).all() and (np.diag(A) == 0).all() and set(np.unique(A)) <= {0, 1} and (A.sum(1) == k).all()
    A2 = A @ A
    lam = set(A2[(A == 1)].tolist()); mu = set(A2[(A == 0) & (np.eye(n) == 0)].tolist())
    assert len(lam) == 1 and len(mu) == 1, (lam, mu)
    p = (n, k, lam.pop(), mu.pop())
    if want: assert p == want, p
    return p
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
def canon(A):
    n = len(A)
    return pynauty.Graph(n, adjacency_dict={i: np.nonzero(A[i])[0].tolist() for i in range(n)})
def cert(A): return hashlib.sha256(pynauty.certificate(canon(A))).hexdigest()
def aut(A):
    gens, m, e, orbits, norb = pynauty.autgrp(canon(A))
    return gens, int(round(m * 10 ** e)), orbits, norb
def traces(A, tag):
    n = len(A); NL = chr(10)
    fn = "/tmp/nl13chk_%s.dre" % tag
    with open(fn, "w") as f:
        f.write("At" + NL + "n=%d $=0 g" % n + NL)
        for i in range(n):
            nb = [str(j) for j in np.nonzero(A[i])[0].tolist() if j > i]
            f.write("%d: %s;" % (i, " ".join(nb)) + NL)
        f.write(NL.join(["$$", "x", "o", "q", ""]))
    out = subprocess.run(["dreadnaut"], stdin=open(fn), capture_output=True, text=True).stdout
    os.remove(fn)
    m = re.search("([0-9]+) orbits?; grpsize=([0-9.e+]+)", out)
    if not m: raise RuntimeError(out[-2000:])
    norb = int(m.group(1)); gs = m.group(2)
    order = int(gs) if gs.isdigit() else int(round(float(gs)))
    tail = out[m.end():]
    sizes = sorted(int(x) for x in re.findall("[(]([0-9]+)[)]", tail))
    return order, norb, sizes
def g6(path):
    s = open(path, "rb").read().strip()
    if s.startswith(b">>graph6<<"): s = s[10:]
    b = [c - 63 for c in s]
    if b[0] < 63: n, p = b[0], 1
    elif b[1] < 63: n, p = (b[1] << 12) | (b[2] << 6) | b[3], 4
    else: raise ValueError
    bits = np.unpackbits(np.array(b[p:], dtype=np.uint8)[:, None], axis=1)[:, 2:].reshape(-1)
    A = np.zeros((n, n), dtype=np.int8)
    iu = np.triu_indices(n, 1)
    order = np.lexsort((iu[0], iu[1]))    # column-major upper triangle
    need = n * (n - 1) // 2
    assert len(bits) >= need and not bits[need:].any() and len(bits) - need < 6
    A[iu[0][order], iu[1][order]] = bits[:need]
    return A + A.T
gdir = os.path.join(DEP, "family", "graphs")
res = {}
certs = {}
hist4 = {}
for i in range(38):
    name = f"nl13_{i}"
    A = g6(os.path.join(gdir, name + ".g6")).astype(np.int64)
    srg_big(A, (1296, 481, 172, 182))
    order, norb, sizes = traces(A, name)
    c = ""
    Af = A.astype(np.float32)
    cnt = np.zeros(1296, dtype=np.int64)
    for v in range(1296):
        nb = np.nonzero(A[v])[0]
        S = Af[np.ix_(nb, nb)]
        cnt[v] = int((S * (S @ S)).sum(dtype=np.float64)) // 6
    hv, hc = np.unique(cnt, return_counts=True)
    hist4[name] = tuple(zip(hv.tolist(), hc.tolist()))
    tot = int(cnt.sum()) // 4
    res[name] = dict(aut=order, norb=norb, orbits=sizes, cert=c, k4_total=tot, k4_min=int(cnt.min()), k4_hist=[list(x) for x in hist4[name]])
    log(f"B {name}: srg OK |Aut|={order} n_orbits={norb} orbit sizes={sizes if norb <= 12 else str(sizes[:6]) + '...'} K4 total={tot} min/vertex={int(cnt.min())} distinct per-vertex values={len(hv)}  [{time.time() - t0:.0f}s]")
    json.dump(res, open(os.path.join(OUT, "graphs38.json"), "w"), indent=0)
from collections import Counter
log("B summary: |Aut| histogram (Traces)", sorted(Counter(r["aut"] for r in res.values()).items()))
log("B distinct 4-clique-per-vertex distributions:", len(set(hist4.values())), "; distinct K4 totals:", len(set(r["k4_total"] for r in res.values())))
log("B graphs with two vertex orbits:", [n for n, r in res.items() if r["norb"] == 2], "; vertex-transitive:", [n for n, r in res.items() if r["norb"] == 1], "; orbit numbers:", sorted(Counter(r["norb"] for r in res.values()).items()))
log("B orders divisible by 1296:", [r["aut"] for r in res.values() if r["aut"] % 1296 == 0])

# ---------------------------------------------------------------- Part C
loc = {}
for pref, cntf, want in (("ls3", 27, (144, 33, 12, 6)), ("ls5", 5, (144, 55, 22, 20)), ("ls6", 89, (144, 66, 30, 30))):
    cs = {}
    for i in range(cntf):
        A = g6(os.path.join(gdir, f"{pref}_{i}.g6")).astype(np.int64); srg(A, want)
        cs[f"{pref}_{i}"] = cert(A)
    loc[pref] = cs
    log(f"C {pref}: {cntf} files all srg{want}; distinct classes {len(set(cs.values()))}")
for nm, A in (("X", X), ("Y", Y), ("F", F), ("D", D), ("C+Y", C + Y)):
    c = cert(A)
    log(f"C our {nm} is isomorphic to:", [n for cs in loc.values() for n, cc in cs.items() if cc == c])
for z in ("Z2", "Z3", "Z4"):
    A = g6(os.path.join(gdir, f"closure_{z}.g6")).astype(np.int64); srg(A, (144, 55, 22, 20))
    log(f"C closure_{z}: |Aut| = {aut(A)[1]}; isomorphic to", [n for n, cc in loc["ls5"].items() if cc == cert(A)])

# ---------------------------------------------------------------- Part D (Section 6 formulas, exact eigenvalue tables)
# plane eigenvalues: columns I9, L1..L4 ; rows const, V1..V4
P2 = np.array([[1, 2, 2, 2, 2]] + [[1] + [2 if d == e else -1 for d in range(4)] for e in range(4)])
def spec(terms):
    # terms: list of (local eigen-row vector over local eigenspaces, plane coefficient vector over (I9,L1..L4))
    out = set()
    nloc = len(terms[0][0])
    for a in range(nloc):
        for b in range(5):
            out.add((a == 0 and b == 0, sum(int(t[0][a]) * int(P2[b] @ np.array(t[1])) for t in terms)))
    return out
Ipl = [1, 0, 0, 0, 0]; Gp = [0, 1, 1, 0, 0]; Gq = [0, 0, 0, 1, 1]; L1 = [0, 1, 0, 0, 0]; L2 = [0, 0, 1, 0, 0]
# (4,4,5) LS scheme: eigenspaces const, W_B, W_U, W_U'
B = [55, 7, -5, -5]; U = [44, -4, 8, -4]; U2 = [44, -4, -4, 8]; one = [1, 1, 1, 1]
s11 = spec([(B, Ipl), (U, Gp), (U2, Gq)])
s12 = spec([(U, Ipl), (U2, Gp), ([b + 1 for b in B], Gq)])
log("D (4,4,5): first graph spectrum", sorted(s11), " second", sorted(s12))
assert {v for t, v in s11 if t} == {407} and {v for t, v in s11 if not t} == {11, -25}
assert {v for t, v in s12 if t} == {444} and {v for t, v in s12 if not t} == {12, -24}
# (3,4,4) NL scheme: eigenspaces const, W1, W2, W3
A1 = [39, -9, 3, 3]; A2 = [52, 4, -8, 4]; A3 = [52, 4, 4, -8]
t11 = spec([(A1, Ipl), (A2, L1), (A3, L2), ([a + 1 for a in A1], Gq)])
t12 = spec([(A2, Ipl), (A3, L1), ([a + 1 for a in A1], L2), (A2, Gq)])
log("D (3,4,4): first graph spectrum", sorted(t11), " second", sorted(t12))
assert {v for t, v in t11 if t} == {407} and {v for t, v in t11 if not t} == {11, -25}
assert {v for t, v in t12 if t} == {444} and {v for t, v in t12 if not t} == {12, -24}
log("D Section 6: all four displayed lifts have spectra {407,11,-25} = NL11(36) and {444,12,-24} = NL12(36): PASS")

# ---------------------------------------------------------------- Part E (fusions of the product scheme)
# colouring: local relation i gets a subset S_i of plane relations (I9,L1..L4); I (x) I9 excluded.
sub = np.array([[(s >> j) & 1 for j in range(5)] for s in range(32)])            # 32 x 5
q = sub @ P2.T                                                                     # 32 x 5 : plane eigenvalue of subset on plane eigenspace b
def table(i, allowed):
    # contribution of relation i with subset s to eigenvalue at (a,b): P1[a,i]*q[s,b] -> shape (len(allowed), 30)
    return (P1[:, i][None, :, None] * q[allowed][:, None, :]).reshape(len(allowed), 30)
allow0 = [s for s in range(32) if not (s & 1)]
tabs = [table(0, allow0)] + [table(i, list(range(32))) for i in range(1, 6)]
left = (tabs[0][:, None, None, :] + tabs[1][None, :, None, :] + tabs[2][None, None, :, :]).reshape(-1, 30)
right = (tabs[3][:, None, None, :] + tabs[4][None, :, None, :] + tabs[5][None, None, :, :]).reshape(-1, 30)
log("E enumerating", len(left), "x", len(right), "=", len(left) * len(right), "colourings")
hits = []; deg481 = 0
for li in range(len(left)):
    tot = left[li][None, :] + right
    ok0 = tot[:, 0] == 481
    deg481 += int(ok0.sum())
    if not ok0.any(): continue
    cand = np.nonzero(ok0)[0]
    tt = tot[cand, 1:]
    ok = ((tt == 13) | (tt == -23)).all(1)
    for r in cand[ok]:
        hits.append((li, int(r)))
log("E colourings with degree 481:", deg481, "; colourings giving NL13(36):", len(hits))
def decode(li, r):
    a = li // (32 * 32); b = (li // 32) % 32; c = li % 32
    d = r // (32 * 32); e = (r // 32) % 32; g = r % 32
    return [allow0[a], b, c, d, e, g]
names = ["I", "R", "C", "T", "X", "Y"]; pn = ["I9", "L1", "L2", "L3", "L4"]
for hh in hits:
    s = decode(*hh)
    log("   ", {names[i]: [pn[j] for j in range(5) if s[i] >> j & 1] for i in range(6)})
log("DONE", f"{time.time() - t0:.0f}s")
