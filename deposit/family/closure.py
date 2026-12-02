"""Close the operation that replaces a degree-55 constituent by its residual off a 3-net."""
import numpy as np,json
import networkx as nx
from nets import HERE,options,local
from anchored import classify
from witnesses import check,certificate,write_g6,net_relation
def main():
    _,X,Y=local();seen={certificate(X):'X',certificate(Y):'Y'}
    queue=[('X',X),('Y',Y)];out=[]
    for label,A in queue:
        file=HERE/f'net_orbits_{label}.json'
        if not file.exists():classify(A,label)
        for index,r in enumerate(json.loads(file.read_text())):
            F=net_relation(r['spreads']);W=1-np.eye(144,dtype=np.int32)-F-A
            check(W,55,22,20)
            c=certificate(W)
            if c not in seen:
                lab='Z'+str(len(seen));seen[c]=lab;queue.append((lab,W));write_g6(W,HERE/'graphs'/f'closure_{lab}.g6')
                st,net=options(W,4,60);print('discovered',lab,'from',label,index,'four net',st,flush=True)
                if net:
                    (HERE/'closure4.json').write_text(json.dumps(dict(file=f'closure_{lab}.g6',net=net)));return
            out.append(dict(initial=label,net=index,partner=seen[c],orbit=r['size']))
        print('finished host',label,'nodes',len(seen),'edges',len(out),flush=True)
    (HERE/'closure.json').write_text(json.dumps(out,indent=1));print('closure complete',len(seen),len(out),flush=True)
if __name__=='__main__':main()
