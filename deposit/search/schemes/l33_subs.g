SizeScreen([100000,24]);;
G:=PSL(3,3); A:=Image(IsomorphismPermGroup(AutomorphismGroup(G)));; S:=Normalizer(A,SylowSubgroup(A,13));;
act:=Action(A,RightCosets(A,S),OnRight);;
ccs:=Filtered(ConjugacyClassesSubgroups(act),c->Size(Representative(c))>=24);; k:=0;
for c in ccs do H:=Representative(c); k:=k+1;
  out:=OutputTextFile(Concatenation("hgroups_l33/H_L33_",String(k),"_",String(Size(H)),".json"),false); SetPrintFormattingStatus(out,false);
  AppendTo(out,List(GeneratorsOfGroup(H),p->List([1..144],i->i^p-1)),"\n"); CloseStream(out); od;
Print("L3(3):2 subgroup classes with |H|>=24: ",Length(ccs),"\n");
QUIT;
