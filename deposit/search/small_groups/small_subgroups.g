SizeScreen([100000,24]);;
for label in ["Y","Z2","Z3","Z4","X"] do
  Read(Concatenation("../../family/generators_",label,".g"));
  ccs:=Filtered(ConjugacyClassesSubgroups(G),c->Size(Representative(c))>=2 and Size(Representative(c))<=31);;
  out:=OutputTextFile(Concatenation("small_",label,".txt"),false);; SetPrintFormattingStatus(out,false);
  for c in ccs do
    H:=Representative(c);
    AppendTo(out,Size(H)," ",List(GeneratorsOfGroup(H),p->List([1..144],i->i^p-1)),"\n");
  od;
  CloseStream(out);
  Print(label," |G|=",Size(G)," classes with 2<=|H|<=31: ",Length(ccs),"\n");
od;
QUIT;
