"""Classify all ordinary local fusions of the five-class schemes furnished by the net census."""
import json,hashlib,itertools
from collections import Counter
import numpy as np,igraph as ig,pynauty
from nets import HERE,local
from witnesses import check,certificate,write_g6,net_relation

def main():
 _,X,Y=local();seen={};out=HERE/'graphs';counts=Counter()
 for label,B in [('X',X),('Y',Y)]:
  for o,ex in enumerate(json.loads((HERE/f'net_orbits_{label}.json').read_text())):
   lines=[net_relation([s]) for s in ex['spreads']]
   left=1-np.eye(144,dtype=np.int32)-sum(lines)-B;parts=lines+[B,left]
   for w in itertools.product((0,1),repeat=5):
    t=sum(a*b for a,b in zip(w,[1,1,1,5,5]))
    if t not in (3,5,6):continue
    A=sum(a*b for a,b in zip(w,parts));k=11*t
    c=certificate(A)
    if c in seen:continue
    check(A,k,12+t*t-3*t,t*(t-1));j=counts[t];counts[t]+=1
    g=ig.Graph.Adjacency(A.tolist(),mode='undirected');order=g.count_automorphisms()
    path=out/f'ls{t}_{j}.g6';write_g6(A,path)
    seen[c]=dict(file=path.name,source=[label,o,w],automorphisms=order,cliques12=len(g.cliques(12,12)),cocliques12=len(g.complementer(loops=False).cliques(12,12)),canonical_sha256=hashlib.sha256(c).hexdigest())
 print('classes',dict(counts),flush=True)
 (HERE/'local_fusions.json').write_text(json.dumps(list(seen.values()),indent=1))
if __name__=='__main__':main()
