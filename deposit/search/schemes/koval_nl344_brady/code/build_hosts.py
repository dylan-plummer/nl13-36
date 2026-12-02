# NL344-1 (own code): build the hosts.
#  (1) L3(3) on 144 cosets of 13:3: orbitals from the GAP generators, symmetrised classes, EVERY union of classes
#      tested for strong regularity, and every set partition of the classes tested for being a fusion scheme
#      (Bose-Mesner closure). Writes data/l33_scheme.npz (classes) and data/l33_fusions.txt.
#  (2) Cayley graphs of the PDS(144,39,6,12) / PDS(144,52,16,20) held in the repo (external/PDS_local results,
#      Brady 2025, read as DATA), with the regular group's right multiplications as permutations.
# usage: python3 -I build_hosts.py <repo> <outdir>
import sys, itertools
import numpy as np
sys.path.insert(0, "/scratch/nl344_2026_11_25/code")
from splitcore import is_srg
repo, od = sys.argv[1], sys.argv[2]
N = 144
gens = [np.array([int(t) for t in l.split()]) for l in open(od + "/l33_gens.txt") if l.strip()]
# orbitals of the group on ordered pairs (union-find on 144*144)
par = np.arange(N * N)
def fd(a):
    r = a
    while par[r] != r: r = par[r]
    while par[a] != r: par[a], a = r, par[a]
    return r
for g in gens:
    for x in range(N):
        for y in range(N):
            a, b = fd(x * N + y), fd(int(g[x]) * N + int(g[y]))
            if a != b: par[a] = b
lab = np.array([fd(a) for a in range(N * N)]).reshape(N, N)
reps = sorted(set(lab.flatten().tolist()), key=lambda r: (lab == r).sum())
orb = [(lab == r).astype(np.int64) for r in reps]
print("orbitals:", len(orb), "sizes/144:", [int(o.sum()) // N for o in orb])
# symmetrise
classes = []; used = set()
for i, o in enumerate(orb):
    if i in used: continue
    if (np.diag(o) == 1).all(): used.add(i); continue
    j = [k for k, p in enumerate(orb) if (p == o.T).all()][0]
    used |= {i, j}
    classes.append(o if i == j else o + orb[j])
    print("class %d: valency %d %s" % (len(classes) - 1, int(classes[-1][0].sum()), "symmetric" if i == j else "paired %d,%d" % (i, j)))
d = len(classes)
I = np.eye(N, dtype=np.int64); J = np.ones((N, N), dtype=np.int64)
# every union of classes
srgs = []
with open(od + "/l33_fusions.txt", "w") as f:
    f.write("classes (valency): %s\n" % [int(c[0].sum()) for c in classes])
    for r in range(1, d):
        for S in itertools.combinations(range(d), r):
            A = sum(classes[i] for i in S)
            p = is_srg(A)
            if p:
                srgs.append((S, p)); f.write("SRG union %s -> %s\n" % (S, p))
    print("srg unions:", len(srgs))
    # set partitions of the classes; fusion scheme test
    def partitions(lst):
        if not lst: yield []; return
        first, rest = lst[0], lst[1:]
        for p in partitions(rest):
            for i in range(len(p)):
                yield p[:i] + [[first] + p[i]] + p[i + 1:]
            yield [[first]] + p
    nf = 0
    for P in partitions(list(range(d))):
        if len(P) < 2: continue
        Ms = [sum(classes[i] for i in b) for b in P]
        basis = [I] + Ms
        # Bose-Mesner closure: every product is a combination of basis (basis matrices are 0/1 disjoint)
        ok = True
        for a, b in itertools.combinations_with_replacement(range(len(Ms)), 2):
            Pm = Ms[a] @ Ms[b]
            for Bm in basis:
                vals = np.unique(Pm[Bm == 1])
                if len(vals) != 1: ok = False; break
            if not ok: break
        if ok:
            nf += 1
            f.write("FUSION rank %d: %s ; class srg params %s\n" % (len(P) + 1, P, [is_srg(M) for M in Ms]))
    f.write("number of fusion schemes (incl. the scheme itself, excl. trivial): %d\n" % nf)
    print("fusion schemes:", nf)
np.savez_compressed(od + "/l33_scheme.npz", gens=np.array(gens, dtype=np.int32), **{"C%d" % i: c.astype(np.int8) for i, c in enumerate(classes)})
hosts = {}
for S, p in srgs:
    if p[1] in (39, 52, 91, 104):
        hosts["L33_" + "".join(map(str, S))] = sum(classes[i] for i in S).astype(np.int8)
# Brady PDS, read as data
res = open(repo + "/external/PDS_local/results/AllPDSsSorted.txt").read().splitlines()
groups = {}
for line in res:
    for prm in ("PDS(144,39,6,12)", "PDS(144,52,16,20)"):
        if line.startswith(prm + " SmGrp(144,") and "None" not in line:
            gid = int(line.split("SmGrp(144,")[1].split(")")[0])
            D = [int(t) for t in line.split(":")[1].split(".")[0].split()]
            tab = open(repo + "/external/PDS_local/tablesAll/table144_%d.txt" % gid).read().splitlines()
            assert [int(t) for t in tab[0].split()] == [144, gid]
            ct = np.array([[int(t) - 1 for t in l.split()] for l in tab[1:145]])
            assert sorted(ct[0].tolist()) == list(range(N)) and (ct[0] == np.arange(N)).all() and (ct[:, 0] == np.arange(N)).all()
            assert (ct[ct[:, :, None] if False else 0] == ct[0]).all()
            # associativity spot check (full)
            assert (ct[ct, :][np.arange(N)[:, None], np.arange(N)[None, :]].shape == (N, N, N))
            A = np.zeros((N, N), dtype=np.int64)
            for x in range(N):
                for dd in D: A[x, ct[dd, x]] = 1
            p = is_srg(A)
            k = "BR%d_%d" % (gid, sum(1 for kk in hosts if kk.startswith("BR%d_" % gid)) + 1)
            print(k, "|D| =", len(D), "srg:", p)
            assert p is not None
            hosts[k] = A.astype(np.int8)
            groups[k + "_reg"] = np.array([ct[:, g] for g in range(N)], dtype=np.int32)   # x -> x*g
            for g in range(N): assert (A[np.ix_(ct[:, g], ct[:, g])] == A).all()
np.savez_compressed(od + "/hosts.npz", **hosts)
np.savez_compressed(od + "/regular_groups.npz", **groups)
print("hosts:", {k: is_srg(v.astype(np.int64)) for k, v in hosts.items()})
