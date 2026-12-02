# NL344-1: how many solutions in a solution file are invariant under the group of SUB <i> of a subgroup file.
# usage: inv_count.py <sols.npz> <subgroups_file> <i>
import sys
import numpy as np
z = np.load(sys.argv[1]); i = int(sys.argv[3])
subs = []
for l in open(sys.argv[2]):
    if l.startswith("SUB"): subs.append([])
    elif l.strip(): subs[-1].append(np.array([int(t) for t in l.split()]))
gens = subs[i - 1]
c = sum(1 for k in z.files if all((z[k][np.ix_(g, g)] == z[k]).all() for g in gens))
print("solutions invariant under SUB %d: %d of %d" % (i, c, len(z.files)))
