SizeScreen([1000000,24]);;
for label in ["Z2","Z3","Z4"] do
  Read(Concatenation("generators_",label,".g"));
  list:=[G];;
  for H in list do
    g:=List(GeneratorsOfGroup(H),p->List([1..144],i->i^p-1));
    PrintTo(Concatenation("subgroup_",label,"_",String(Position(list,H)),".json"),String(g));
    for K in MaximalSubgroupClassReps(H) do
      if Size(K)>=32 and not ForAny(list,L->Size(K)=Size(L) and IsConjugate(G,K,L)) then Add(list,K);fi;
    od;
  od;
  Print(label," groups ",Length(list),"\n");
od;
QUIT;
