# Input check (30 Nov 2026): the hosts Z2, Z3, Z4 in hosts.npz equal the graph6 files closure_Z2/3/4.g6 of this
# repository, decoded by our own decoder (the same one as in build_local.py); X and Y are re-checked as srg.
# usage: python3 -I hosts_match.py <hosts_npz> <dir with closure_Z2.g6, closure_Z3.g6, closure_Z4.g6>
import sys, hashlib
import numpy as np
hz, gdir = sys.argv[1], sys.argv[2]
H = np.load(hz)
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
def srg(A):
    m = A.shape[0]; A2 = A @ A; I = np.eye(m, dtype=bool)
    return (m, set(A.sum(1).tolist()), set(A2[A == 1].tolist()), set(A2[(A == 0) & ~I].tolist()))
for z in ("Z2", "Z3", "Z4"):
    raw = open("%s/closure_%s.g6" % (gdir, z), "rb").read()
    lines = [l for l in raw.decode("ascii").splitlines() if l.strip()]
    assert len(lines) == 1
    A = g6_decode(lines[0])
    print(z, "sha256(closure_%s.g6) =" % z, hashlib.sha256(raw).hexdigest(),
          "equal to hosts.npz:", bool((A == H[z].astype(np.int64)).all()), "srg:", srg(A))
for k in ("X", "Y"):
    print(k, "srg:", srg(H[k].astype(np.int64)))
