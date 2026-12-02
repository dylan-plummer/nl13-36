"""Read every exported graph6 witness independently and check all unordered vertex pairs."""
from collections import Counter
from pathlib import Path
from hashlib import sha256
import json
HERE=Path(__file__).resolve().parent
def decode(data):
 data=data.rstrip(b'\r\n');assert all(63<=b<=126 for b in data)
 assert data[0]==126 and data[1]!=126
 n=(data[1]-63)*4096+(data[2]-63)*64+data[3]-63
 assert len(data)==4+(n*(n-1)//2+5)//6
 it=((b-63)>>t&1 for b in data[4:] for t in (5,4,3,2,1,0))
 N=[0]*n
 for j in range(n):
  for i in range(j):
   if next(it):N[j]|=1<<i;N[i]|=1<<j
 assert not any(it)
 return N
def verify(p,k,l,m):
 N=decode(p.read_bytes());n=len(N);assert all(a.bit_count()==k for a in N)
 for i,a in enumerate(N):
  for j in range(i):
   assert (a&N[j]).bit_count()==(l if a>>j&1 else m),(p,i,j)
 return n*(n-1)//2
def main():
 records=[]
 for tag,pars in [('nl13',(481,172,182)),('ls3',(33,12,6)),('ls5',(55,22,20)),('ls6',(66,30,30))]:
  files=sorted((HERE/'graphs').glob(tag+'_*.g6'));pairs=0
  for f in files:
   pairs+=verify(f,*pars)
   records.append((f.name,sha256(f.read_bytes()).hexdigest()))
  print(tag,len(files),'graphs;',pairs,'pairs checked',flush=True)
 (HERE/'SHA256SUMS').write_text(''.join(f'{h}  graphs/{f}\n' for f,h in records))
if __name__=='__main__':main()
