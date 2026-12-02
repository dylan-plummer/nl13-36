# SPLIT445-1: automorphism group generators and vertex orbits of hosts via dreadnaut (own wrapper).
# usage: python3 -I aut_hosts.py <npz> <key>[,key...] <out_npz>
import sys, subprocess, re
import numpy as np

npz, keys, outp = sys.argv[1], sys.argv[2].split(","), sys.argv[3]
data = np.load(npz)
res = {}
def dread_input(A):
    m = A.shape[0]
    lines = ["n=%d g" % m]
    for i in range(m):
        nb = np.nonzero(A[i, i + 1:])[0] + i + 1
        lines.append(" ".join(map(str, nb.tolist())) + (";" if i < m - 1 else "."))
    return "\n".join(lines) + "\n"
for k in keys:
    A = data[k].astype(np.int64)
    m = A.shape[0]
    r = subprocess.run(["dreadnaut"], input="-m\nAs\nl=0\n" + dread_input(A) + "x\no\nq\n", capture_output=True, text=True, timeout=3600)
    o = r.stdout
    # generators: lines of cycles before the "level"/"grpsize" summary; collect all cycle text
    txt = o.replace("\n   ", " ")
    gens = []
    for line in txt.splitlines():
        s = line.strip()
        if s.startswith("(") and ")" in s:
            perm = list(range(m))
            for cyc in re.findall(r"\(([^)]*)\)", s):
                c = [int(t) for t in cyc.split()]
                for a, b in zip(c, c[1:] + c[:1]): perm[a] = b
            gens.append(perm)
    grp = [l for l in o.splitlines() if "grpsize" in l]
    # verify generators
    P = []
    for g in gens:
        g = np.array(g)
        assert (A[np.ix_(g, g)] == A).all()
        P.append(g)
    # orbits by union-find
    par = list(range(m))
    def fd(a):
        while par[a] != a: par[a] = par[par[a]]; a = par[a]
        return a
    for g in P:
        for a in range(m): par[fd(a)] = fd(int(g[a]))
    orb = {}
    for a in range(m): orb.setdefault(fd(a), []).append(a)
    print(k, grp[0].strip() if grp else "?", "gens", len(P), "orbit sizes", sorted(len(v) for v in orb.values()), flush=True)
    res[k + "_gens"] = np.array(P, dtype=np.int32) if P else np.zeros((0, m), dtype=np.int32)
    res[k + "_reps"] = np.array(sorted(min(v) for v in orb.values()), dtype=np.int32)
np.savez_compressed(outp, **res)
