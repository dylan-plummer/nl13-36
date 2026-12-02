"""Align isomorphic Latin square graphs before pairing two complementary edge decompositions."""
import hashlib,itertools,json
from collections import defaultdict,Counter
from pathlib import Path
import numpy as np,pynauty
from witnesses import build_all,HERE

def asgraph(A):
 return pynauty.Graph(len(A),adjacency_dict={i:np.flatnonzero(row).tolist() for i,row in enumerate(A)})
def key(A):return np.packbits(A,axis=None).tobytes()
def matrix(b):return np.unpackbits(np.frombuffer(b,np.uint8)).reshape(144,144).astype(np.int32)
def all_splits():
 catalog={}
 for name,F,X,Y in build_all():
  G=asgraph(F);p=pynauty.canon_label(G);f=key(F[np.ix_(p,p)])
  a=key(X[np.ix_(p,p)]);b=key(Y[np.ix_(p,p)])
  catalog.setdefault(f,set()).add(min(a,b))
 for t,(f,seeds) in enumerate(catalog.items()):
  F=matrix(f);non=1-np.eye(144,dtype=int)-F
  gen,man,exp,_,_=pynauty.autgrp(asgraph(F))
  size=round(man*10**exp)
  def rep(A):return min(key(A),key(non-A))
  queue=sorted(seeds);seen=set(queue)
  for a in queue:
   A=matrix(a)
   for p in gen:
    b=rep(A[np.ix_(p,p)])
    if b not in seen:seen.add(b);queue.append(b)
  idx={b:i for i,b in enumerate(queue)};actions=[]
  for p in gen:actions.append([idx[rep(matrix(a)[np.ix_(p,p)])] for a in queue])
  done=set();reps=[]
  for ij in itertools.combinations_with_replacement(range(len(queue)),2):
   if ij in done:continue
   done.add(ij);orb=[ij]
   for i,j in orb:
    for h in actions:
     zz=tuple(sorted((h[i],h[j])))
     if zz not in done:done.add(zz);orb.append(zz)
   reps.append((ij,len(orb)))
  print(t,'Aut(F)',size,'splits',len(queue),'pair orbits',len(reps),flush=True)
  yield t,F,queue,reps
if __name__=='__main__':
 for _ in all_splits():pass
