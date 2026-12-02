import numpy as np
L=np.load('local.npz'); N=144
rels=[np.eye(N,dtype=int)]+[L[k] for k in 'RCTXY']
S=sum(rels); assert (S==1).all()
# closure: every product is a nonnegative integer combination of relations (constant on each relation)
ok=True
for a in rels:
  for b in rels:
    Pm=a@b
    for c in rels:
      vals=set(Pm[c==1])
      if len(vals)!=1: ok=False
print('association scheme (5 classes R,C,T,X,Y):',ok)
for k in 'RCTXY':
    ev,cnt=np.unique(np.round(np.linalg.eigvalsh(L[k].astype(float)),6),return_counts=True); print(k,dict(zip(ev,cnt)))
