# NL344-1: keep only the representative column(s) of a candidate file (expand_cand.py input). usage: <in> <y,..> <out>
import sys, numpy as np
z = np.load(sys.argv[1]); np.savez_compressed(sys.argv[3], **{"y%s" % y: z["y%s" % y] for y in sys.argv[2].split(",")})
print({k: z[k].shape for k in z.files})
