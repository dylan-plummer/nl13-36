# NL344-1: add union keys to the small-host file (GF81 C0+C1, C0+C2), exact-checked.
import sys
sys.path.insert(0, "/scratch/nl344_2026_11_25/code")
import numpy as np
from splitcore import is_srg
f = sys.argv[1]; d = dict(np.load(f))
for a, b in [(0, 1), (0, 2)]:
    M = d["GF81_C%d" % a].astype(np.int64) + d["GF81_C%d" % b]
    assert is_srg(M) == (81, 40, 19, 20); d["GF81_C%d%d" % (a, b)] = M.astype(np.int8)
np.savez_compressed(f, **d); print(sorted(d))
