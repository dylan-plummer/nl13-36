import sys, glob, numpy as np, pynauty, igraph as ig
sys.path.insert(0,str(__import__('pathlib').Path(__file__).resolve().parent))
from verify_srg import read_graph6, check_srg
D=str(__import__('pathlib').Path(__file__).resolve().parent.parent/'family'/'graphs')+'/'
L=np.load('local.npz')
mine={'X':L['X'],'Y':L['Y']}
def cert(A): return pynauty.certificate(pynauty.Graph(len(A),adjacency_dict={i:list(np.flatnonzero(A[i])) for i in range(len(A))}))
mc={k:cert(v) for k,v in mine.items()}
for f in sorted(glob.glob(D+'ls5_*.g6'))+sorted(glob.glob(D+'local_*.g6'))+sorted(glob.glob(D+'closure_*.g6')):
    A=read_graph6(f)
    deg=set(A.sum(1)); 
    try: check_srg(A,(144,55,22,20)); s='srg(144,55,22,20)'
    except AssertionError: s='deg %s'%deg
    g=pynauty.Graph(144,adjacency_dict={i:list(np.flatnonzero(A[i])) for i in range(144)})
    _,m,e,orb,no=pynauty.autgrp(g)
    G=ig.Graph.Adjacency(A.tolist(),mode='undirected'); Gc=G.complementer(loops=False)
    c=cert(A); same=[k for k in mc if mc[k]==c]
    print(f.split('/')[-1],s,'|Aut|',round(m*10**e),'orbits',no,'omega',G.clique_number(),'alpha',Gc.clique_number(),'=my',same)
