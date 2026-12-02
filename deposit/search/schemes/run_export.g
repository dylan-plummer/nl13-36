Read("export_groups.g");
for i in [1..NrSmallGroups(144)] do
  c:=Export(144,i,2,36,"groups"); Print(i," ",c,"\n");
od;
for i in [1..NrSmallGroups(64)] do if IdGroup(ElementaryAbelianGroup(64))=[64,i] then Export(64,i,2,63,"groups"); Print("64 ",i,"\n"); fi; od;
Export(81,15,2,80,"groups"); Print("81 15\n");
QUIT;
