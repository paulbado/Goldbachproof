from math import isqrt
import random
rng=random.Random(27010207)
def ps(n):
    a=bytearray(b'\1')*(n+1)
    a[:2]=b'\0\0'
    for i in range(2,isqrt(n)+1):
        if a[i]: a[i*i::i]=b'\0'*((n-i*i)//i+1)
    return [i for i in range(3,n+1,2) if a[i]]
checks=0; candidates=0
for P in [101,503,1009,2003,5003,10007,20011,50021,100003,200003]:
    I=ps(P); p=I[-2]; I=I[:-1]; IS=set(I)
    lo=1
    while (p*lo+p)**3<P**5: lo+=1
    hi=max(lo,int(P**1.68/p)+2)
    for _ in range(50):
        h=rng.randrange(lo|1,hi+3,2)
        T=[j for j in I if (p-j)*(h+2)<p+3]
        assert T
        first=T[0]
        candidates+=len(T)
        for j in T[1:]:
            q=first
            N=j+p*h
            assert q*(h+2)+3>N
            for r in I:
                if q<=r<p:
                    bmin=max(h+2,(N-q+r-1)//r)
                    bmax=(N-3)//r
                    assert all((N-r*b not in IS or N-r*b>q) for b in range(bmin|1,bmax+1,2))
            checks+=1
P,N,p,j,h,q=101,2328,97,97,23,89
assert N==j+p*h and q*(h+2)+3<=N
I=ps(P); S=set(I)
pairs=[(r,b) for r in I if q<=r<p for b in range(h+2,(N-3)//r+1,2) if 3<=N-r*b<=q and N-r*b in S]
assert not pairs
assert (N-5)%P==0
print(f"500 cofactor fibers, {candidates} tail primes, {checks} excluded late candidates; exact sprint separating example checked")
