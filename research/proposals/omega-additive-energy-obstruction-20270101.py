"""Finite checks of the CRT/energy identities only; not the asymptotic Ω claim."""
import numpy as np
import random, math
from fractions import Fraction
from math import prod
rng=random.Random(2027010100)
ps=[2,3,5,7,11,13]; W=prod(ps); P=30000
Z=np.ones(P+1,dtype=bool); Z[:3]=False
for p in ps: Z[p::p]=False
tests=0
for k in range(2,6):
 for _ in range(100):
  offsets=[0]+sorted(rng.sample(range(1,500),k-1)); nu=[len({h%p for h in offsets}) for p in ps]
  term=prod(Fraction(p-v,p) for p,v in zip(ps,nu))
  x=np.arange(W); good=np.ones(W,dtype=bool)
  for p in ps:
   for h in offsets: good&=((x+h)%p!=0)
  assert int(good.sum())==W*term
  n=P-max(offsets); zz=Z[:n+1].copy()
  for h in offsets[1:]:zz &=Z[h:h+n+1]
  assert abs(Fraction(int(zz.sum()))-Fraction(n-2)*term)<=W*term
  tests+=1
print('CRT k-tuples checked:',tests)
P=1000000;N=10100000006
isprime=np.ones(P+1,dtype=bool);isprime[:2]=False
for p in range(2,math.isqrt(P)+1):
 if isprime[p]:isprime[p*p::p]=False
pr=np.flatnonzero(isprime);m=len(pr)-1
qs=pr[(pr>P**.68)&(pr<=P**.82)]; marks=np.zeros(P+1,dtype=np.int16)
assert all((N//2)%int(p)!=0 for p in pr) # N/2 prime >P
for q in qs: marks[N%q::q]+=1
marks[::2]=0; marks[:3]=0
assert max(marks)<=2
candidates=np.flatnonzero(marks);U=marks.sum();prob=m/U
rg=np.random.default_rng(2027010100)
a=np.zeros(P+1,dtype=np.int8); a[candidates]=(rg.random(len(candidates))<np.minimum(1,prob*marks[candidates])).astype(np.int8)
if int(a.sum())>m:a[rg.choice(np.flatnonzero(a),int(a.sum())-m,replace=False)]=0
elif int(a.sum())<m:
 rest=candidates[a[candidates]==0];a[rg.choice(rest,m-int(a.sum()),replace=False)]=1
assert int(a.sum())==m and np.all(marks[a>0]>0)
# Every label has an actual q anchor and the maximal possible cofactor is <P.
assert max(N//int(q) for q in qs)<P
for q in qs: assert N%q < q
ft=np.fft.rfft(a,n=2**(2*P+1).bit_length());ac=np.fft.irfft(abs(ft)**2);ac_int=np.rint(ac).astype(np.int64);assert np.max(abs(ac-ac_int))<1e-7
E=sum(int(x)**2 for x in ac_int);assert ac_int[0]==m and np.all(ac_int[1:2*P+1:2]==0)
for h in rng.sample(range(1,P),100):assert ac_int[h]==int(np.dot(a[:-h].astype(np.int64),a[h:].astype(np.int64)))
print('P,N,m,support,marks,p0',P,N,m,len(candidates),U,prob)
print('E_+(A), normalized E/(P^3/L^4), max nonzero-shift correlation',E,E/(P**3/math.log(P)**4),max(ac_int[1:]))
dft=(abs(ft[0])**4+abs(ft[-1])**4+2*np.sum(abs(ft[1:-1])**4))/len(ac_int)
assert abs(dft-E)<.2
print('DFT normalized quartic',dft,'difference',dft-E)
