import numpy as np, math
def primes(n):
 a=np.ones(n+1,dtype=bool);a[:2]=False
 for p in range(2,math.isqrt(n)+1):
  if a[p]:a[p*p::p]=False
 return np.flatnonzero(a)
# exact finite K band via exponent comparisons
for P in [101,199,499,1009,5003,10007,20011]:
    lo=int(P**(5/3)); hi=int(P**(42/25))
    while lo**3<P**5:lo+=1
    while (lo-1)**3>=P**5:lo-=1
    while hi**25>P**42:hi-=1
    while (hi+1)**25<=P**42:hi+=1
    lo+=(lo&1);hi-=(hi&1)
    p=primes(P);ls=p[p>2];qs=p[p*p>P];m=len(ls)
    k=np.zeros(hi+1,dtype=np.uint8)
    for q in qs:k[q::q]+=1
    v=(k>=2)
    # sum on prime labels exact integer counts, iterate labels
    c=np.zeros((hi-lo)//2+1,dtype=np.int32)
    for l in ls:c+=v[lo-l:hi-l+1:2]
    w=int(np.argmax(c));N=lo+2*w
    assert c[w]==sum(bool(v[N-l]) for l in ls)
    print(P,lo,hi,N,int(c[w]),m,int(c.min()),float(c[w])/m,flush=True)

