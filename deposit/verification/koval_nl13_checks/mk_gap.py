# Write the GAP input check3.g from the generators saved by check1.py (own data, built from the note text).
# usage: python3 -I mk_gap.py <out_dir>   (writes <out_dir>/check3.g)
import json, sys, os
OUT = sys.argv[1]
d = json.load(open(os.path.join(OUT, "gensX.json")))
s = json.load(open(os.path.join(OUT, "gens_seed.json")))
def perms(gs): return "[" + ",\n".join("PermList([" + ",".join(str(x + 1) for x in g) + "])" for g in gs) + "]"
def blocks(B): return "Set(List(" + str([[x + 1 for x in b] for b in B]) + ", Set))"
with open(os.path.join(OUT, "check3.g"), "w") as f:
    f.write("G := Group(" + perms(d["gensX"]) + ");;\n")
    f.write("Cb := " + blocks(d["Cblocks"]) + ";; Rb := " + blocks(d["Rblocks"]) + ";; Tb := " + blocks(d["Tblocks"]) + ";;\n")
    f.write("S := Group(" + perms(s["gens"]) + ");;\n")
    f.write(r'''
Print("|Aut X| = ", Size(G), " transitive ", IsTransitive(G,[1..144]), " rank ", Length(Orbits(Stabilizer(G,1),[1..144])), "\n");
M := DerivedSubgroup(G);;
Print("derived subgroup: order ", Size(M), " simple ", IsSimpleGroup(M), " perfect ", IsPerfectGroup(M), "; |C_G(G')| = ", Size(Centralizer(G,M)), "\n");
Print("G' isomorphic to MathieuGroup(12): ", IsomorphismGroups(M, MathieuGroup(12)) <> fail, "\n");
P := Stabilizer(M,1);;
Print("point stabilizer in G': order ", Size(P), " simple ", IsSimpleGroup(P), " iso PSL(2,11): ", IsomorphismGroups(P, PSL(2,11)) <> fail, "\n");
SC := Stabilizer(G, Cb, OnSetsSets);;
Print("stabilizer of the column spread in Aut X: order ", Size(SC), " iso PSL(2,11): ", IsomorphismGroups(SC, PSL(2,11)) <> fail, " inside G': ", IsSubgroup(M,SC), "\n");
Print("  it fixes R: ", ForAll(GeneratorsOfGroup(SC), g -> OnSetsSets(Rb,g)=Rb), " fixes T: ", ForAll(GeneratorsOfGroup(SC), g -> OnSetsSets(Tb,g)=Tb), "\n");
Print("  orbit length of the column spread under Aut X: ", Size(G)/Size(SC), "; under G': ", Size(M)/Size(SC), "\n");
Print("G' fixes R: ", ForAll(GeneratorsOfGroup(M), g -> OnSetsSets(Rb,g)=Rb), " fixes T: ", ForAll(GeneratorsOfGroup(M), g -> OnSetsSets(Tb,g)=Tb), "\n");
out := First(GeneratorsOfGroup(G), g -> not g in M);;
Print("an element outside G' maps R to T: ", OnSetsSets(Rb,out)=Tb, " and T to R: ", OnSetsSets(Tb,out)=Rb, "\n");
Print("|Aut(seed)| = ", Size(S), " orbits ", SortedList(List(Orbits(S,[1..1296]),Length)), "\n");
ds := DerivedSeriesOfGroup(S);; N := ds[Length(ds)];;
Print("perfect residual N: order ", Size(N), " simple ", IsSimpleGroup(N), " iso PSL(2,11): ", IsomorphismGroups(N, PSL(2,11)) <> fail, " normal ", IsNormal(S,N), "\n");
C := Centralizer(S,N);;
Print("C = C_S(N): order ", Size(C), " IdGroup ", IdGroup(C), " ; IdGroup(S3 wr C2) = ", IdGroup(WreathProduct(SymmetricGroup(3),CyclicGroup(IsPermGroup,2))), "\n");
Print("|N meet C| = ", Size(Intersection(N,C)), " ; |N|*|C| = ", Size(N)*Size(C), " (direct product iff this equals |S| and the intersection is trivial)\n");
QUIT;
''')
print("written")
