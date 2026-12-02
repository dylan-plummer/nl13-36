"""Certify graph isomorphism with intrinsic vertex colours derived from counts of four-cliques."""
import ctypes
from collections import Counter
import hashlib,itertools,json
from pathlib import Path
import numpy as np
import pynauty
import igraph as ig
from witnesses import build_all,certificate,order,lift,check,HERE,write_g6
kernel=ctypes.CDLL('/tmp/nl13_edge_cliques.so').edge_counts
def intrinsic(A):
    a=np.ascontiguousarray(A,dtype=np.uint8);n=len(a);v=np.arange(n)
    for dx,dy in ((0,1),(1,0)):
        p=9*(v//9)+3*((v//3+dx)%3)+(v+dy)%3
        assert np.array_equal(a[np.ix_(p,p)],a)
    c=np.full((n//9,n),-1,np.int32)
    assert kernel(ctypes.c_void_p(a.ctypes.data),n,ctypes.c_void_p(c.ctypes.data))==0
    profile=[tuple(sorted(Counter(z[z>=0].tolist()).items())) for z in c]
    types=sorted(set(profile));col=[types.index(x) for x in profile for _ in range(9)]
    bytype=tuple(sorted(Counter(profile).items()))
    return col,hashlib.sha256(repr(bytype).encode()).hexdigest()
def srg_signature(A):
    col,signature=intrinsic(A)
    cell=[set(i for i,z in enumerate(col) if z==w) for w in sorted(set(col))]
    graph=pynauty.Graph(len(A),adjacency_dict={i:np.flatnonzero(z).tolist() for i,z in enumerate(A)},vertex_coloring=cell)
    c=pynauty.certificate(graph)
    return signature,hashlib.sha256(c).hexdigest(),col
def main():
    out=HERE/'graphs';out.mkdir(exist_ok=True)
    small={};large={};catalog={};products={}
    for name,F,X,Y in build_all():
        ids=[]
        for lab,B in [('x',X),('y',Y)]:
            check(B,55,22,20);c=certificate(B)
            if c not in small:
                key=f'local_{len(small)}';small[c]=key;write_g6(B,out/(key+'.g6'))
                catalog[key]=dict(source=name+lab,automorphisms=order(B),canonical_sha256=hashlib.sha256(c).hexdigest())
            ids.append(small[c])
        ident=tuple(range(144))
        perms=[ident]
        for p in ig.Graph.Adjacency(F.tolist(),mode='undirected').automorphism_group():
            if not np.array_equal(X[np.ix_(p,p)],X):perms.append(tuple(p));break
        for i,p in enumerate(perms):
            A=lift(F,[X,Y,X[np.ix_(p,p)],Y[np.ix_(p,p)]])
            check(A,481,172,182)
            sig,c,col=srg_signature(A)
            if (sig,c) not in large:
                key=f'nl13_{len(large)}';large[sig,c]=key;write_g6(A,out/(key+'.g6'))
                aut=ig.Graph.Adjacency(A.tolist(),mode='undirected').count_automorphisms(color=col,sh='flm')
                catalog[key]=dict(source=name,permutation=list(p),automorphisms=aut,edge_profile_sha256=sig,coloured_canonical_sha256=c,constituents=ids)
                print(key,name,i,aut,'intrinsic classes',len(set(col)),flush=True)
            products[name+'_'+str(i)]=large[sig,c]
            (HERE/'catalog.json').write_text(json.dumps(dict(witnesses=catalog,products=products),indent=1))
if __name__=='__main__':main()
