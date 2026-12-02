"""Exhaust Latin nets in a local complement by fixing their three blocks at one point."""
from itertools import combinations
import json
from nets import blocks,local,HERE
import igraph as ig
import pynauty
import numpy as np

def classify(A,tag):
    C=blocks(A);idx={b:i for i,b in enumerate(C)}
    Z=np.zeros((len(C),144),np.int16)
    for i,b in enumerate(C):Z[i,list(b)]=1
    cross=Z@Z.T
    G=ig.Graph.Adjacency(A.tolist(),mode='undirected')
    def actions(col=None):
        return [tuple(idx[tuple(sorted(p[v] for v in b))] for b in C)
                for p in G.automorphism_group(color=col)]
    fix=actions([1]+[0]*143);full=actions()
    choices={t for t in combinations(np.flatnonzero(Z[:,0]).tolist(),3) if all(cross[i,j]==1 for i,j in combinations(t,2))}
    tri_seen=set();reps=[];net_seen=set();examples=[]
    adj=ig.Graph.Adjacency((cross==0).tolist(),mode='undirected')
    for tri in sorted(choices):
        if tri in tri_seen:continue
        orbit=[tri];tri_seen.add(tri)
        for el in orbit:
            for p in fix:
                new=tuple(sorted(p[x] for x in el))
                if new not in tri_seen:tri_seen.add(new);orbit.append(new)
        domains=[]
        for k in range(3):
            a,b,c=tri[k],tri[(k+1)%3],tri[(k+2)%3]
            av=np.flatnonzero((cross[a]==0)&(cross[b]==1)&(cross[c]==1)).tolist()
            g=adj.induced_subgraph(av)
            ds=[tuple(sorted([a,*[av[h] for h in z]])) for z in g.cliques(11,11)]
            domains.append(ds)
        domains.sort(key=len);n=0
        if domains[0]:
            a1=np.array(domains[1]);a2=np.array(domains[2])
            for d in domains[0]:
                allowed=(cross[list(d)]==1).all(axis=0)
                ds1=a1[allowed[a1].all(axis=1)];ds2=a2[allowed[a2].all(axis=1)]
                for e in ds1:
                    allowed2=(cross[e]==1).all(axis=0)
                    for f in ds2[allowed2[ds2].all(axis=1)]:
                        n+=1
                        net=tuple(sorted((d,tuple(e.tolist()),tuple(f.tolist()))))
                        if net in net_seen:continue
                        orb=[net];net_seen.add(net)
                        for v in orb:
                            for p in full:
                                w=tuple(sorted(tuple(sorted(p[x] for x in s)) for s in v))
                                if w not in net_seen:net_seen.add(w);orb.append(w)
                        examples.append(dict(size=len(orb),spreads=[[C[i] for i in s] for s in net]))
                        print('new net orbit',tag,len(examples),len(orb),flush=True)
                        (HERE/f'net_orbits_{tag}.json').write_text(json.dumps(examples))
        reps.append((len(orbit),n))
        print(tag,'anchors',len(orbit),'domain sizes',[len(s) for s in domains],'nets',n,flush=True)
    assert len(choices)==len(tri_seen)
    total=sum(r*n for r,n in reps);assert total==len(net_seen)
    print(tag,'full count',total,'orbit lengths',[e['size'] for e in examples],flush=True)
if __name__=='__main__':
 _,X,Y=local()
 for lab,A in [('X',X),('Y',Y)]:classify(A,lab)
