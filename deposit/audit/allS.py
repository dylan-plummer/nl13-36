import numpy as np, itertools, json
from prodenum import eigmat
n,E=eigmat((1,1,1,5,5)); n2,E2=eigmat((1,1,1,1))
subs=[c for r in range(6) for c in itertools.combinations(range(5),r)]
G=np.array([E2[list(c)].sum(0) if c else np.zeros(5,dtype=np.int64) for c in subs])
XY=np.array(list(itertools.product(range(32),repeat=2)))
add=E[4][None,:,None]*G[XY[:,0]][:,None,:]+E[5][None,:,None]*G[XY[:,1]][:,None,:]
sols=[]
for t0 in range(32):
    if 0 in subs[t0]: continue
    for r,c,t in itertools.product(range(32),repeat=3):
        base=np.outer(E[0],G[t0])+np.outer(E[1],G[r])+np.outer(E[2],G[c])+np.outer(E[3],G[t])
        tot=(base[None]+add).reshape(len(XY),-1)
        ok=(tot[:,0]==481)&np.all((tot[:,1:]==13)|(tot[:,1:]==-23),axis=1)
        for idx in np.flatnonzero(ok):
            sols.append([subs[t0],subs[r],subs[c],subs[t],subs[XY[idx,0]],subs[XY[idx,1]]])
print(len(sols)); json.dump(sols,open('nl13_S.json','w'))
for s in sols: print(s)
