import numpy as np, math
from fractions import Fraction as Q
def primes(n):
 a=np.ones(n+1,dtype=bool);a[:2]=False
 for p in range(2,math.isqrt(n)+1):
  if a[p]:a[p*p::p]=False
 return np.flatnonzero(a)
def threshold(P,beta):
 a,b=beta.numerator,beta.denominator;y=int(P**float(beta))
 while (y+1)**b<=P**a:y+=1
 while y**b>P**a:y-=1
 return y
for P in [101,199,499,1009,5003,10007]:
    lo=int(P**(5/3)); hi=int(P**(42/25))
    while lo**3<P**5:lo+=1
    while (lo-1)**3>=P**5:lo-=1
    while hi**25>P**42:hi-=1
    while (hi+1)**25<=P**42:hi+=1
    lo+=(lo&1);hi-=(hi&1)
    p=primes(P);ls=p[p>2];qs=p[p*p>P];m=len(ls)
    k=np.zeros(hi+1,dtype=np.uint8);rad=np.ones(hi+1,dtype=np.int64)
    for q in qs:k[q::q]+=1;rad[q::q]*=q
    v=(k>=2);assert np.all(np.arange(hi+1)[v]%rad[v]==0)
    cof=np.arange(hi+1,dtype=np.int64)//rad
    grid=np.zeros((hi-lo)//2+1,dtype=np.int32)
    for l in ls:grid+=v[lo-l:hi-l+1:2]
    for beta,c,R0 in [(Q(1,5),Q(1,10),Q(3646,10000)),(Q(1,4),Q(1,10),Q(3913,10000)),(Q(3,10),Q(3,20),Q(3938,10000))]:
      th=threshold(P,beta)
      v2=v&(cof<=th)
      t=np.zeros_like(grid)
      for l in ls:t+=v2[lo-l:hi-l+1:2]
      ok=(grid*R0.denominator<=m*R0.numerator)&(t*c.denominator<=m*c.numerator)
      w=int(np.argmax(t));N=lo+2*w
      assert t[w]==sum(bool(v2[N-l]) for l in ls)
      print(P,str(beta),th,int(t[w]),m,N,'fails',int((~ok).sum()),'range',len(ok),flush=True)

