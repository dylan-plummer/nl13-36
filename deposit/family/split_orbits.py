"""Search for an invariant LS4(12) graph disjoint from one verified LS5(12) constituent."""
from pathlib import Path
import json,sys
from collections import Counter
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from ortools.sat.python import cp_model
from nets import HERE,local
def run(A,gens,t=4,limit=6):
 n=len(A);allpairs=np.arange(n*n)
 perms=np.array(gens);cols=np.concatenate([(p[:,None]*n+p).ravel() for p in perms])
 joined=coo_matrix((np.ones(len(cols)),(np.tile(allpairs,len(perms)),cols)),shape=(n*n,n*n))
 _,orbit=connected_components(joined,directed=False);orb=orbit.reshape(n,n)
 _,ids=np.unique(orbit,return_index=True)
 sym=np.minimum(orb,orb.T);valid=(~A.astype(bool))&~np.eye(n,dtype=bool)
 model=cp_model.CpModel();cls=sorted(set(sym[valid].tolist()))
 x={k:model.new_bool_var('') for k in cls};vs=lambda k:x.get(k,0)
 if t==4:model.add(x[cls[0]]==0)  # the two degree-44 graphs can be exchanged
 xmat=np.where(valid,sym,-1)
 for w in ids:
  i,j=divmod(int(w),n);rhs=5*t*(i!=j)-t*A[i,j]
  counts=Counter(xmat[A[i].astype(bool),j].tolist());counts[xmat[i,j]]+=5
  model.add(sum(v*vs(u) for u,v in counts.items())==rhs)
 for i in np.unique(np.where(np.eye(n,dtype=bool),orb,-1)):
  if i<0:continue
  a=np.where(orb==i)[0][0];counts=Counter(xmat[a].tolist());model.add(sum(v*vs(u) for u,v in counts.items())==11*t)
 def solve(tm):
  s=cp_model.CpSolver();s.parameters.num_workers=2;s.parameters.max_time_in_seconds=tm
  st=s.solve(model)
  if st in (cp_model.FEASIBLE,cp_model.OPTIMAL):
   B=np.isin(xmat,[u for u in x if s.value(x[u])]).astype(np.int32)
   if np.all(B@B==(11*t-t*(t-1))*np.eye(n)+(12-2*t)*B+t*(t-1)):return 'FOUND',B
  return s.status_name(st),None
 res,B=solve(2)
 if B is not None or res=='INFEASIBLE':return len(x),res,B
 products={}
 for i,j in zip(*np.unravel_index(np.unique(sym,return_index=True)[1],sym.shape)):
  if i==j:continue
  terms=Counter()
  for u,v in zip(xmat[i],xmat[j]):
   if u<0 or v<0:continue
   terms[min(u,v),max(u,v)]+=1
  summands=[]
  for (u,v),b in terms.items():
   if u==v:y=x[u]
   else:
    if (u,v) not in products:
     y=model.new_bool_var('');model.add_multiplication_equality(y,[x[u],x[v]]);products[u,v]=y
    y=products[u,v]
   summands.append(b*y)
  model.add(sum(summands)==t*(t-1)+(12-2*t)*vs(xmat[i,j]))
 res,B=solve(limit)
 return len(x),res,B
def main():
 F,X,Y=local()
 for label,A in [('Y',Y),('X',X)]:
  for f in sorted(HERE.glob('subgroup_'+label+'_*json'),key=lambda f:int(f.stem.split('_')[-1])):
   gens=json.loads(f.read_text());z,res,B=run(A,gens)
   print(f.stem,z,res,flush=True)
   if B is not None:
    np.save(HERE/('split_'+f.stem+'.npy'),B);return
if __name__=='__main__':main()
