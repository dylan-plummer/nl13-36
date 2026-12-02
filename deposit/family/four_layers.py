"""Classify all balanced four-layer lifts from all 3-nets supported by X or Y."""
import itertools,collections,hashlib,json
from pathlib import Path
import numpy as np,igraph as ig,pynauty
from paired import all_splits,key,matrix,asgraph
from classify import srg_signature
from witnesses import lift,check,write_g6,HERE
def all_layers(F,queue):
 N=1-np.eye(len(F),dtype=np.int32)-F
 nk=int.from_bytes(key(N),'big');sz=len(key(N))
 states=[int.from_bytes(z,'big') for z in queue]
 states=sorted(set(states)|{nk^s for s in states})
 idx={s:i for i,s in enumerate(states)}
 pairs=collections.defaultdict(list)
 for i,j in itertools.combinations_with_replacement(range(len(states)),2):
  a,b=states[i],states[j];pairs[a&b,a|b].append((i,j))
 sets=set()
 for (inter,union),ij in pairs.items():
  for a,b in itertools.product(ij,pairs.get((nk^union,nk^inter),[])):
   sets.add(tuple(sorted(a+b)))
 mats=[matrix(z.to_bytes(sz,'big')) for z in states]
 gen,*_=pynauty.autgrp(asgraph(F))
 perm=[[idx[int.from_bytes(key(M[np.ix_(p,p)]),'big')] for M in mats] for p in gen]
 seen=set()
 for word in sorted(sets):
  if word in seen:continue
  orb=[word];seen.add(word)
  for w in orb:
   for p in perm:
    a=tuple(sorted(p[i] for i in w))
    if a not in seen:orb.append(a);seen.add(a)
  assert all(w in sets for w in orb)
  paired=all(word.count(i)==word.count(idx[nk^states[i]]) for i in word)
  yield word,len(orb),paired,[mats[i] for i in word]
 assert seen==sets
def main():
 d=json.loads((HERE/'catalog.json').read_text());catalog=d['witnesses'];out=HERE/'graphs'
 seen={(v['edge_profile_sha256'],v['coloured_canonical_sha256']):k for k,v in catalog.items() if k.startswith('nl13')}
 results=[]
 for t,F,queue,reps in all_splits():
  for word,size,pair,layers in all_layers(F,queue):
   A=lift(F,layers);check(A,481,172,182);sig,c,col=srg_signature(A)
   if (sig,c) not in seen:
    label=f'nl13_{len(seen)}';seen[sig,c]=label;write_g6(A,out/(label+'.g6'))
    aut=ig.Graph.Adjacency(A.tolist(),mode='undirected').count_automorphisms(color=col,sh='flm')
    catalog[label]=dict(source='full four-layer enumeration',automorphisms=aut,edge_profile_sha256=sig,coloured_canonical_sha256=c)
    print('new',label,t,word,pair,aut,flush=True)
   results.append(dict(latin_type=t,layers=word,orbit=size,paired=pair,graph=seen[sig,c]))
 print('layer orbits',len(results),'ordinary graphs',len(set(r['graph'] for r in results)),'unpaired',sum(not r['paired'] for r in results),flush=True)
 assert set(seen.values())=={r['graph'] for r in results}
 (HERE/'full_catalog.json').write_text(json.dumps(dict(witnesses=catalog,layer_orbits=results),indent=1))
if __name__=='__main__':main()
