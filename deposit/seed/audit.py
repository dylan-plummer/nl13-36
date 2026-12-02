"""Independently read the graph6 witness and count every pair using integer bitsets."""
import hashlib
import sys
from collections import Counter
from pathlib import Path
path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('srg1296_481_172_182.g6')
record=path.read_bytes()
data=record.rstrip(b'\r\n')
assert data[0]==126 and data[1]!=126 and all(63<=b<=126 for b in data)
n=sum((b-63)<<(6*(2-i)) for i,b in enumerate(data[1:4]))
assert n==1296 and len(data)==4+(n*(n-1)//2+5)//6
bits=((b-63)>>t&1 for b in data[4:] for t in (5,4,3,2,1,0))
adj=[0]*n
for j in range(1,n):
    for i in range(j):
        if next(bits):
            adj[i]|=1<<j
            adj[j]|=1<<i
assert not any(bits)
assert all(a.bit_count()==481 and not(a>>i&1) for i,a in enumerate(adj))
counts=Counter()
for i,a in enumerate(adj):
    for j in range(i):
        counts[(a>>j&1,(a&adj[j]).bit_count())]+=1
assert counts=={(1,172):311688,(0,182):527472},counts
print(f'{n} vertices, all of degree 481')
print(f'{counts[1,172]:,} adjacent pairs have 172 common neighbors')
print(f'{counts[0,182]:,} nonadjacent pairs have 182 common neighbors')
print(f'{sum(counts.values()):,} unordered pairs checked')
print(f'SHA-256 {hashlib.sha256(record).hexdigest()}')
