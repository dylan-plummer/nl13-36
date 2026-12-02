for nm in ["L33","L33.2"] do
  if nm="L33" then G:=PSL(3,3); else G:=AutomorphismGroup(PSL(3,3)); G:=Image(IsomorphismPermGroup(G)); fi;
  S:=Normalizer(G,SylowSubgroup(G,13));
  act:=Action(G,RightCosets(G,S),OnRight);
  Print(nm," |G|=",Size(G)," degree ",NrMovedPoints(act)," rank ",Length(OrbitsDomain(Stabilizer(act,1),[1..NrMovedPoints(act)])),"\n");
  out:=OutputTextFile(Concatenation("H_",nm,".json"),false); SetPrintFormattingStatus(out,false);
  AppendTo(out,List(GeneratorsOfGroup(act),p->List([1..NrMovedPoints(act)],i->i^p-1)),"\n"); CloseStream(out);
od;
QUIT;
