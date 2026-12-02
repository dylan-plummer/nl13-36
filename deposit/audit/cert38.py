import sys, numpy as np, pynauty, hashlib, glob
sys.path.insert(0,str(__import__('pathlib').Path(__file__).resolve().parent))
from verify_srg import read_graph6, check_srg
D=str(__import__('pathlib').Path(__file__).resolve().parent.parent/'family'/'graphs')+'/'
files=sorted(glob.glob(D+'nl13_*.g6'),key=lambda f:int(f.split('_')[-1][:-3]))
part=int(sys.argv[1]); P=int(sys.argv[2])
for f in files[part::P]:
    A=read_graph6(f); check_srg(A,(1296,481,172,182))
    g=pynauty.Graph(1296,adjacency_dict={i:list(np.flatnonzero(A[i])) for i in range(1296)})
    c=hashlib.sha256(pynauty.certificate(g)).hexdigest()
    gens,m,e,orb,no=pynauty.autgrp(g)
    print(f.split('/')[-1],c,round(m*10**e),no,flush=True)
