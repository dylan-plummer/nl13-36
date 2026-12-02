"""All SRG fusions of (L-type amorphic scheme ms on n^2) x (L-type amorphic ms2 on n2^2).
Relations i=0 (identity), 1..s ; eigenspaces a=0 (constant), 1..s.  A = sum over local i of R_i (x) (sum_{j in T_i} S_j)."""
import numpy as np, itertools, csv, sys
from collections import defaultdict
rows=list(csv.DictReader(open(str(__import__('pathlib').Path(__file__).resolve().parent/'brouwer_table_snapshot_20261124.csv'))))
status={(int(r['v']),int(r['k']),int(r['lam']),int(r['mu'])):(r['status'],r['comments']) for r in rows}
def eigmat(ms):
    n=sum(ms)-1; s=len(ms)
    E=np.zeros((s+1,s+1),dtype=np.int64)  # E[i,a]
    E[0,:]=1
    for i in range(1,s+1):
        m=ms[i-1]; E[i,0]=m*(n-1)
        for a in range(1,s+1): E[i,a]=(n-m) if a==i else -m
    return n,E
def run(ms,ms2,label):
    n,E=eigmat(ms); n2,E2=eigmat(ms2); s=len(ms); t=len(ms2)
    subs=[c for r in range(t+2) for c in itertools.combinations(range(t+1),r)]
    G=np.array([E2[list(c)].sum(0) if c else np.zeros(t+1,dtype=np.int64) for c in subs])  # g-vector over b
    nsub=len(subs)
    # group local classes by size
    groups=defaultdict(list)
    for i,m in enumerate(ms,1): groups[m].append(i)
    gl=list(groups.values())
    found=defaultdict(list)
    v=(n*n2)**2
    lastg=gl[-1]; firstg=gl[:-1]
    last_combos=np.array(list(itertools.combinations_with_replacement(range(nsub),len(lastg))))
    def first_iter(k):
        if k==len(firstg): yield []; return
        for c in itertools.combinations_with_replacement(range(nsub),len(firstg[k])):
            for rest in first_iter(k+1): yield [c]+rest
    for t0 in range(nsub):
        if 0 in subs[t0]: continue   # identity x identity excluded
        for fc in first_iter(0):
            choice={}
            for grp,c in zip(firstg,fc):
                for i,x in zip(grp,c): choice[i]=x
            # eigenvalues e[a,b] = sum_i E[i,a]*G[choice_i,b]; vectorize over last group
            base=np.outer(E[0],G[t0])
            for i,x in choice.items(): base=base+np.outer(E[i],G[x])
            tot=base[None,:,:].repeat(len(last_combos),0)
            for col,i in enumerate(lastg):
                tot=tot+E[i][None,:,None]*G[last_combos[:,col]][:,None,:]
            flat=tot.reshape(len(last_combos),-1)
            k=flat[:,0]; rest=flat[:,1:]
            mx=rest.max(1); mn=rest.min(1)
            two=((rest==mx[:,None])|(rest==mn[:,None])).all(1)&(mx!=mn)&(k>0)&(k<v-1)
            for idx in np.flatnonzero(two):
                K=int(k[idx]); t1=int(mx[idx]); t2=int(mn[idx])
                if K in (t1,t2): continue
                mu=K+t1*t2; lam=mu+t1+t2
                if mu<=0: continue
                key=(v,K,lam,mu)
                if len(found[key])<3:
                    sel={0:subs[t0],**{i:subs[x] for i,x in choice.items()},**{i:subs[x] for i,x in zip(lastg,last_combos[idx])}}
                    found[key].append(sel)
    print('==',label,'n=%d x n2=%d -> v=%d'%(n,n2,v))
    for key in sorted(found):
        v_,K,lam,mu=key
        kk=min(K,v_-1-K)
        st=status.get(key,('NOT IN TABLE',''))
        N=n*n2; typ=''
        for m in range(1,N+1):
            if K==m*(N-1) and lam==N-2+(m-1)*(m-2) and mu==m*(m-1): typ='LS_%d(%d)'%(m,N)
            if K==m*(N+1) and lam==-N+m*m+3*m and mu==m*(m+1): typ='NL_%d(%d)'%(m,N)
        print(st[0],key,typ,st[1][:60],'| e.g.',found[key][0])
    return found
if __name__=="__main__":
    which=sys.argv[1]
    if which=='a':
        run((1,1,1,5,5),(1,1,1,1),'new local (1,1,1,5,5) x AG(2,3)')
        run((1,1,1,10),(1,1,1,1),'3-net(12) (1,1,1,10) x AG(2,3)')
        run((1,1,1,5,5),(1,1,1),'new local x AG(2,2)')
        run((1,1,1,10),(1,1,1),'3-net(12) x AG(2,2)')
    elif which=='b':
        run((1,1,1,1,9),(1,1,1,1),'4-net(12) x AG(2,3)')
        run((1,1,1,4),(1,1,1,4),'3-net(6) x 3-net(6)')
