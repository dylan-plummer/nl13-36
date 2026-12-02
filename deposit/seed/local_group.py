"""Recover generators fixing each colour on 144 cells for identification in GAP."""
import numpy as np
import pynauty
from construct import local
F,X,Y=local()
t=len(F)
N={v:set() for v in range(3*t)}
for i in range(t):
    for a,rel in enumerate((X,Y),1):
        v=a*t+i
        N[v].add(i);N[i].add(v)
        N[v].update(a*t+int(j) for j in np.flatnonzero(rel[i]))
c=[set(range(i*t,(i+1)*t)) for i in range(3)]
G=pynauty.Graph(3*t,adjacency_dict={v:list(n) for v,n in N.items()},vertex_coloring=c)
gens,m,e,_,_=pynauty.autgrp(G)
assert round(m*10**e)==660
for g in gens:
    z=g[:t]
    assert all(np.array_equal(B[np.ix_(z,z)],B) for B in (F,X,Y))
print('G:=Group(List('+str([[x+1 for x in g[:t]] for g in gens])+',PermList));;')
print('Print("Local group order ",Size(G),", structure ",StructureDescription(G),"\\n");')
print('QUIT;')
