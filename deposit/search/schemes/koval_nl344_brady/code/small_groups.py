# NL344-1: prescribed groups for the small controls, written in the sym_layer subgroup-file format.
#  GF(p^4) additive group (translations) = regular group of the cyclotomic Cayley graphs; and translations x
#  multiplication by the e-th powers (the group of the cyclotomic scheme), every permutation checked on B later.
# usage: python3 -I small_groups.py <p> <poly c0,c1,c2,c3> <e> <out>
import sys, itertools
p = int(sys.argv[1]); poly = [int(t) for t in sys.argv[2].split(",")]; e = int(sys.argv[3]); outf = sys.argv[4]
elems = list(itertools.product(range(p), repeat=4)); idx = {x: i for i, x in enumerate(elems)}
def mulx(v):
    top = v[3]; w = [0, v[0], v[1], v[2]]
    return tuple((w[i] + top * poly[i]) % p for i in range(4))
pw = [(1, 0, 0, 0)]
for _ in range(p ** 4 - 2): pw.append(mulx(pw[-1]))
log = {x: i for i, x in enumerate(pw)}
def mul(a, b):
    if a == (0,) * 4 or b == (0,) * 4: return (0,) * 4
    return pw[(log[a] + log[b]) % (p ** 4 - 1)]
add = lambda a, b: tuple((x + y) % p for x, y in zip(a, b))
trans = [[idx[add(x, t)] for x in elems] for t in [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]]
mult = [[idx[mul(x, pw[e])] for x in elems]]
with open(outf, "w") as f:
    f.write("SUB 1 order %d translations+mult_by_w^%d\n" % (p ** 4 * (p ** 4 - 1) // e, e))
    for g in trans + mult: f.write(" ".join(map(str, g)) + "\n")
    f.write("SUB 2 order %d translations (regular)\n" % p ** 4)
    for g in trans: f.write(" ".join(map(str, g)) + "\n")
