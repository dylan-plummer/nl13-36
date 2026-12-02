"""Replay the colour-preserving group restrictions for the proposed 44+44 split."""
import argparse
import json
from pathlib import Path
import numpy as np
from nets import local,HERE
from construct_family import constituents
from split_orbits import run

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--seconds',type=float,default=90,help='time limit per quadratic model')
    args=parser.parse_args()
    _, X,Y=local()
    hosts={'X':X,'Y':Y}
    for i in (1,2,6):
        hosts[{1:'Z2',2:'Z3',6:'Z4'}[i]]=constituents('Y',i)[1][-1]
    base=HERE/'subgroups' if (HERE/'subgroups').is_dir() else HERE
    size={'X':96,'Y':4,'Z2':2,'Z3':5,'Z4':18}
    for label,A in hosts.items():
        files=sorted(base.glob(f'subgroup_{label}_*.json'))
        assert len(files)==size[label]
        for f in files:
            gen=json.loads(f.read_text().replace(chr(92)+'\n',''))
            assert all(np.array_equal(A[np.ix_(p,p)],A) for p in gen)
            if f.stem=='subgroup_Y_1':
                _,st,B=run(A,gen,3,args.seconds);assert st=='FOUND' and B is not None
            _,st,B=run(A,gen,4,args.seconds)
            print(f.stem,st,flush=True)
            if st!='INFEASIBLE':raise RuntimeError(f'{f.stem} returned {st}')
if __name__=='__main__':main()
