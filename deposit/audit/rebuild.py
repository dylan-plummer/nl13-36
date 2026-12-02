# independent rebuild of NL_13(36) from PROOF.txt description only
import numpy as np, itertools, sys
sys.path.insert(0,str(__import__('pathlib').Path(__file__).resolve().parent))
from verify_srg import read_graph6, check_srg
INF=11; V=list(range(12)); Qr={1,3,4,5,9}; inv2=pow(2,-1,11)
def add(x,a): return INF if x==INF else (x+a)%11
M0=[(INF,0)]+[(x,x*inv2%11) for x in sorted(Qr)]
M=[[tuple(sorted((add(p,a),add(q,a)))) for p,q in M0] for a in range(11)]
edges=set(e for Ma in M for e in Ma); assert len(edges)==66
match_of={e:a for a in range(11) for e in M[a]}
h=np.array([[1 if (v==INF or (v-a)%11 in Qr) else -1 for v in V] for a in range(11)])
assert (h@h.T == 12*np.eye(11)).all() and (h.sum(1)==0).all()
N=144; H=np.zeros((N,N),int)
cell=lambda i,j:12*i+j
for i in V:
  for j in V:
    if i==j: blk=np.ones((12,12),int)
    else: a=match_of[tuple(sorted((i,j)))]; blk=np.outer(h[a],h[a])
    for x in V:
      for y in V: H[cell(i,x),cell(j,y)]=blk[x,y]
assert (H@H==144*np.eye(N)).all()
D=(1-H)//2
f={INF:0,0:INF}; f.update({x:(-x)%11 for x in Qr}); f.update({x:2*x%11 for x in range(1,11) if x not in Qr})
assert sorted(f.values())==V
trans=[[(v,v) for v in V]]+[[(add(x,a),add(f[x],a)) for x in V] for a in range(11)]
cells=sorted(c for t in trans for c in t); assert cells==[(i,j) for i in V for j in V]
R=np.zeros((N,N),int);C=np.zeros((N,N),int);T=np.zeros((N,N),int)
for i in V:
  for x in V:
    for j in V:
      for y in V:
        if (i,x)!=(j,y):
          if i==j: R[cell(i,x),cell(j,y)]=1
          if x==y: C[cell(i,x),cell(j,y)]=1
tid={c:k for k,t in enumerate(trans) for c in t}
for c1 in tid:
  for c2 in tid:
    if c1!=c2 and tid[c1]==tid[c2]: T[cell(*c1),cell(*c2)]=1
assert (D*T==T).all(), 'transversals not cliques'
assert not (D*R).any() and not (D*C).any()
I=np.eye(N,dtype=int); J=np.ones((N,N),int)
F=R+C+T; X=D-T; Y=J-I-D-R-C
assert ((F+X+Y)==J-I).all() and F.min()>=0 and X.min()>=0 and Y.min()>=0
for name,Mx in [('F',F),('X',X),('Y',Y)]:
    ev=np.unique(np.round(np.linalg.eigvalsh(Mx.astype(float)),6)); print(name,Mx.sum(1)[0],ev)
P=np.zeros((9,9),int)
for a in range(9):
  for b in range(9):
    if a!=b and (a//3==b//3 or a%3==b%3): P[a,b]=1
Qp=np.ones((9,9),int)-np.eye(9,dtype=int)-P
A=np.kron(F,np.eye(9,dtype=int))+np.kron(X+I,P)+np.kron(Y+I,Qp)
check_srg(A.astype(np.uint8),(1296,481,172,182)); print('rebuilt: srg(1296,481,172,182) OK')
B=read_graph6(str(__import__('pathlib').Path(__file__).resolve().parent.parent/'seed'/'srg1296_481_172_182.g6'))
print('identical to stored g6:',bool((A==B).all()))
np.savez('local.npz',F=F,X=X,Y=Y,R=R,C=C,T=T,D=D)
