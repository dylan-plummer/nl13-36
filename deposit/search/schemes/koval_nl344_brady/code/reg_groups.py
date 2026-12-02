# NL344-1: regular groups of the Brady hosts (right multiplications) in the sym_layer format.
import sys, numpy as np
d = np.load(sys.argv[1])
for k in d.files:
    with open(sys.argv[2] + "/reg_%s.txt" % k.replace("_reg", ""), "w") as f:
        f.write("SUB 1 order 144 regular group of %s\n" % k)
        for g in d[k]: f.write(" ".join(map(str, g.tolist())) + "\n")
print(d.files)
