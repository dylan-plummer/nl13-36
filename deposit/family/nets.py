"""Find orthogonal parallel classes of maximum cocliques of either local graph."""
from pathlib import Path
from itertools import combinations
import sys, json
import igraph as ig
import numpy as np
from ortools.sat.python import cp_model
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'srg1296_nl13_20261124'))
from construct import local
def blocks(A):
 g=ig.Graph.Adjacency((~(A.astype(bool)|np.eye(len(A),dtype=bool))).tolist(),mode='undirected')
 return sorted(tuple(sorted(c)) for c in g.cliques(12,12))
def options(A,n,limit):
 C=blocks(A)
 model=cp_model.CpModel()
 incidence=[[i for i,c in enumerate(C) if j in c] for j in range(144)]
 colours=[[model.new_bool_var('') for c in C] for _ in range(n)]
 used=[model.new_bool_var('') for c in C]
 for i in range(len(C)):model.add(sum(x[i] for x in colours)==used[i])
 for v,row in enumerate(incidence):
  for x in colours:model.add_exactly_one(x[i] for i in row)
  for w in range(v):
   hits=set(row)&set(incidence[w])
   if len(hits)>1:model.add_at_most_one(used[i] for i in hits)
 for x,y in zip(colours,colours[1:]):
  model.add(sum(i*x[i] for i in incidence[0])<sum(i*y[i] for i in incidence[0]))
 solver=cp_model.CpSolver();solver.parameters.num_workers=4;solver.parameters.max_time_in_seconds=limit
 st=solver.solve(model)
 return solver.status_name(st),[[C[i] for i in range(len(C)) if solver.value(x[i])] for x in colours] if st in (cp_model.FEASIBLE,cp_model.OPTIMAL) else []
if __name__=='__main__':
 _,X,Y=local()
 for lab,A in [('X',X),('Y',Y)]:
  for n in (4,3):
   result,C=options(A,n,120)
   print(lab,n,result,flush=True)
   if C:(HERE/f'{lab}_net{n}.json').write_text(json.dumps(C))
