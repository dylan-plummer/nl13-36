"""Search (4,4,5)-type L-amorphic schemes on 144 points: LS4(12) graph U inside the complement of an LS5(12) graph B,
invariant under a subgroup H of Aut(B) with 2<=|H|<=31 (classes not covered by the earlier >=32 exclusion).
Engine: split_orbits.run from ../nl13_extensions_20261124 (linear projection condition + quadratic SRG condition)."""
import sys, json, ast
from pathlib import Path
import numpy as np, networkx as nx
E=Path(__file__).resolve().parents[2]/'family'  # deposit layout (was the working directory nl13_extensions_20261124)
sys.path.insert(0,str(E))
from split_orbits import run
HERE=Path(__file__).resolve().parent
def host(label):
    name={'X':'ls5_1','Y':'ls5_0','Z2':'closure_Z2','Z3':'closure_Z3','Z4':'closure_Z4'}[label]
    return nx.to_numpy_array(nx.read_graph6(E/'graphs'/f'{name}.g6'),nodelist=range(144),dtype=int)
jobs=[]
for label in ['Y','Z2','Z3','Z4','X']:
    for k,line in enumerate((HERE/f'small_{label}.txt').read_text().splitlines()):
        size,rest=line.split(' ',1); jobs.append((int(size),label,k,ast.literal_eval(rest)))
jobs.sort(key=lambda j:(-j[0],j[1],j[2]))
part,P,limit=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3])
H={}
for size,label,k,gens in jobs[part::P]:
    if label not in H: H[label]=host(label)
    A=H[label]
    assert all(np.array_equal(A[np.ix_(p,p)],A) for p in gens)
    nv,st,B=run(A,[np.array(p) for p in gens],4,limit)
    print(label,k,size,nv,st,flush=True)
    if B is not None:
        np.save(HERE/f'FOUND_{label}_{k}.npy',B); print('FOUND',label,k,flush=True)
