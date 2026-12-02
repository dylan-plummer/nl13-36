# Export group data for amorphic Cayley-scheme search: multiplication table, inverses, and orbits of cyclic
# subgroups A <= Aut(G) (one per conjugacy class of elements of Aut(G), orders in [mino,maxo]).
SizeScreen([100000,24]);;
Export:=function(n,i,mino,maxo,path)
  local G,el,N,mt,inv,Aut,ccl,out,c,a,A,orbs,cnt,seen,key;
  G:=SmallGroup(n,i); el:=AsSSortedList(G); N:=Length(el);
  mt:=List(el,x->List(el,y->Position(el,x*y)-1));
  inv:=List(el,x->Position(el,x^-1)-1);
  Aut:=AutomorphismGroup(G);
  out:=OutputTextFile(Concatenation(path,"/g",String(n),"_",String(i),".txt"),false); SetPrintFormattingStatus(out,false);
  AppendTo(out,"N ",N,"\nID ",IdGroup(G),"\nSTRUCT ",StructureDescription(G),"\nAUT ",Size(Aut),"\nMT ",mt,"\nINV ",inv,"\n");
  cnt:=0; seen:=[];
  for c in ConjugacyClasses(Aut) do
    a:=Representative(c);
    if Order(a)>=mino and Order(a)<=maxo then
      A:=Group(a);
      orbs:=List(Orbits(A,el,OnPoints),o->List(o,x->Position(el,x)-1));
      key:=SortedList(List(orbs,Length));
      AppendTo(out,"A ",Order(a)," ",orbs,"\n"); cnt:=cnt+1;
    fi;
  od;
  CloseStream(out);
  return cnt;
end;;
