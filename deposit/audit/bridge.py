import io, contextlib, itertools
from prodenum import run
seen=set()
types=[t for t in itertools.combinations_with_replacement(range(1,12),3) if sum(t)==13]
types+=[t for t in itertools.combinations_with_replacement(range(1,11),4) if sum(t)==13]
for ms in types:
    buf=io.StringIO()
    with contextlib.redirect_stdout(buf): run(ms,(1,1,1,1),str(ms))
    opn=[l.split(' e.g.')[0][2:].strip()+' e.g.'+l.split(' e.g.')[1] for l in buf.getvalue().splitlines() if l.startswith('?')]
    if opn: print(ms, opn, flush=True)
    else: print(ms,'none',flush=True)
