# NL344-1: write a subgroup file holding only the trivial group on N points. usage: <N> <out>
import sys
N = int(sys.argv[1])
open(sys.argv[2], "w").write("SUB 1 order 1 trivial group\n" + " ".join(map(str, range(N))) + "\n")
