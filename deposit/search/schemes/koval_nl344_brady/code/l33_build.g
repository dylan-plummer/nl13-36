# NL344-1 (own code): L3(3) acting on the 144 cosets of 13:3 (normaliser of a Sylow 13). Writes generators
# (0-based images) of the action, and for every conjugacy class of subgroups of L3(3) its image generators.
G := PSL(3,3);;
S := SylowSubgroup(G, 13);;
H := Normalizer(G, S);;
Print("|G| = ", Size(G), " |H| = ", Size(H), " StructureDescription(H) = ", StructureDescription(H), "\n");
hom := ActionHomomorphism(G, RightCosets(G, H), OnRight);;
A := Image(hom);;
Print("degree ", NrMovedPoints(A), " transitive ", IsTransitive(A, [1..144]), " rank ", Length(OrbitsDomain(Stabilizer(A,1), [1..144])), "\n");
Print("subdegrees ", List(OrbitsDomain(Stabilizer(A,1), [1..144]), Length), "\n");
out := OutputTextFile("/scratch/nl344_2026_11_25/data/l33_gens.txt", false);;
SetPrintFormattingStatus(out, false);
for g in GeneratorsOfGroup(A) do
  AppendTo(out, JoinStringsWithSeparator(List([1..144], i -> String(i^g - 1)), " "), "\n");
od;
CloseStream(out);
cls := ConjugacyClassesSubgroups(A);;
Print("number of subgroup classes ", Length(cls), "\n");
out := OutputTextFile("/scratch/nl344_2026_11_25/data/l33_subgroups.txt", false);;
SetPrintFormattingStatus(out, false);
for i in [1..Length(cls)] do
  K := Representative(cls[i]);
  gens := GeneratorsOfGroup(K);
  if Length(gens) = 0 then gens := [()]; fi;
  AppendTo(out, "SUB ", i, " order ", Size(K), " norbits ", Length(OrbitsDomain(K, [1..144])), " name ", StructureDescription(K), "\n");
  for g in gens do
    AppendTo(out, JoinStringsWithSeparator(List([1..144], j -> String(j^g - 1)), " "), "\n");
  od;
od;
CloseStream(out);
QUIT;
