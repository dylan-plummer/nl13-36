# NL344-1: transported candidate sets vs directly enumerated ones (exact set equality). usage: <transported> <direct> <ys>
import sys, numpy as np
a, b = np.load(sys.argv[1]), np.load(sys.argv[2])
for y in sys.argv[3].split(","):
    A = {r.tobytes() for r in a["y" + y].astype(np.uint8)}; B = {r.tobytes() for r in b["y" + y].astype(np.uint8)}
    print("y=%s transported %d direct %d equal %s" % (y, len(A), len(B), A == B))
