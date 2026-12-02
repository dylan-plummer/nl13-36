"""Enumerate all symmetric constant-on-relation blocks on at most nine copies of the local five-class scheme."""
from pathlib import Path
import csv,sys
from math import isqrt
from itertools import product
from collections import Counter
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'affine_residual_20261124'))
from weighted_quotients import rows
def bits(a):
 return sum(int(x)<<i for i,x in enumerate(a[np.triu_indices(len(a))]))
def palettes(base,count,total,r,s):
 t=len(base);choices=[]
 for i in range(t):
  opts=[]
  for j in range(t):
   opts.append([z for z in (0,1) if 0<=total[i,j]-z<count and (i!=j or s<=base[i,j]+12*z<=r)])
  local=[]
  for word in product(*opts):
   x=np.array(word);v=base[i]+12*x
   if v@v==(r+s)*v[i]-r*s: local.append((x,v))
  if not local:return []
  choices.append(local)
 out=[]
 def rec(xs,vs):
  i=len(xs)
  if i==t:
   out.append(bits(np.array(xs)));return
  for x,v in choices[i]:
   if all(x[j]==old[i] and v@q==(r+s)*v[j] for j,(old,q) in enumerate(zip(xs,vs))):
    rec(xs+[x],vs+[v])
 rec([],[])
 return out
def compatible(base,total,n,r,s):
 cs=palettes(base,n,total,r,s)
 if not cs:return False
 options=set(cs);one=bits(total==1);two=bits(total==2);three=bits(total==3)
 if n==2:return any((one^a) in options for a in cs)
 for a in cs:
  singles=(one&~a)|(two&a);doubles=(two&~a)|three
  for b in cs:
   if b&doubles!=doubles or b&~(singles|doubles):continue
   if (b^singles) in options:return True
 return False
def main():
 inventory=HERE/'inventory.tsv'
 if not inventory.exists():inventory=HERE.parent/'construction_outlook_20261123/inventory.tsv'
 inv=list(csv.DictReader(inventory.open(),delimiter='\t'))
 diag={11*(5*a+b) for a in range(3) for b in range(4)};off=diag|{x+1 for x in diag}
 for row in inv:
  v,k,l,m=map(int,(row[x] for x in ('v','k','lambda','mu')))
  if row['campaign_status']!='open' or v%144 or not 2<=v//144<=9:continue
  d=isqrt((l-m)**2+4*(k-m));assert d*d==(l-m)**2+4*(k-m)
  r=(l-m+d)//2;s=r-d;t=v//144
  Hcount=0
  for H in rows(t,k,l,m,12,(144,off,diag)):
   Hcount+=1;F=H%11;S=H//11;base=F-S
   if compatible(base,S//5,2,r,s) and compatible(base,S%5,3,r,s):break
  else:print(v,k,l,m,Hcount,'excluded',flush=True);continue
  print(v,k,l,m,Hcount,'HIT',flush=True)
if __name__=='__main__':main()
