SizeScreen([100000,24]);;
D:="../../family/";
for label in ["Y","Z2","Z3","Z4","X"] do
  Read(Concatenation(D,"generators_",label,".g"));
  ccs:=Filtered(ConjugacyClassesSubgroups(G),c->Size(Representative(c))>=24);;
  k:=0;
  for c in ccs do
    H:=Representative(c); k:=k+1;
    out:=OutputTextFile(Concatenation("hgroups/H_",label,"_",String(k),"_",String(Size(H)),".json"),false); SetPrintFormattingStatus(out,false);
    AppendTo(out,List(GeneratorsOfGroup(H),p->List([1..144],i->i^p-1)),"\n"); CloseStream(out);
  od;
  Print(label," |G|=",Size(G)," classes with |H|>=24: ",Length(ccs),"\n");
od;
QUIT;
