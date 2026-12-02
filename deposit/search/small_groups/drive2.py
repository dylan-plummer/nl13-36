"""Resume of drive.py. Fixes: Y is taken in the labelling of its generators (seed construct.local()), and the
search resumes from round1 logs. Jobs already INFEASIBLE in round 1 are skipped, except Y, which is rerun on the
correct host. Usage: drive2.py PART NPARTS LIMIT."""
import sys, ast
from pathlib import Path
import numpy as np, networkx as nx
E=Path(__file__).resolve().parents[2]/'family'  # deposit layout (was the working directory nl13_extensions_20261124)
sys.path.insert(0,str(E))
from split_orbits import run
from nets import local
HERE=Path(__file__).resolve().parent
def host(label):
    if label=='Y': return np.asarray(local()[2],dtype=int)
    name={'X':'ls5_1','Z2':'closure_Z2','Z3':'closure_Z3','Z4':'closure_Z4'}[label]
    return nx.to_numpy_array(nx.read_graph6(E/'graphs'/f'{name}.g6'),nodelist=range(144),dtype=int)
done=set()
for f in (HERE/'round1').glob('run_*.log'):
    for line in f.read_text().splitlines():
        p=line.split()
        if len(p)==5 and p[4]=='INFEASIBLE' and p[0]!='Y': done.add((p[0],int(p[1])))
jobs=[]
for label in ['Y','Z2','Z3','Z4','X']:
    for k,line in enumerate((HERE/f'small_{label}.txt').read_text().splitlines()):
        size,rest=line.split(' ',1)
        if (label,k) not in done: jobs.append((int(size),label,k,ast.literal_eval(rest)))
jobs.sort(key=lambda j:(-j[0],j[1],j[2]))
part,P,limit=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3])
if part==0: print('remaining jobs',len(jobs),flush=True)
Hs={}
for size,label,k,gens in jobs[part::P]:
    if label not in Hs: Hs[label]=host(label)
    A=Hs[label]
    assert all(np.array_equal(A[np.ix_(p,p)],A) for p in gens),(label,k)
    nv,st,B=run(A,[np.array(p) for p in gens],4,limit)
    print(label,k,size,nv,st,flush=True)
    if B is not None:
        np.save(HERE/f'FOUND_{label}_{k}.npy',B); print('FOUND',label,k,flush=True)
