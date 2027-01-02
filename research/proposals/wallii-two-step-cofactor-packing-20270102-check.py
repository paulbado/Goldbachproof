from math import isqrt
from collections import defaultdict
import random

def sieve(n):
    p=bytearray(b'\x01')*(n+1)
    p[:2]=b'\0\0'
    for k in range(2,isqrt(n)+1):
        if p[k]: p[k*k::k]=b'\0'*((n-k*k)//k+1)
    return [i for i in range(3,n+1,2) if p[i]]

rng=random.Random(2027010206)
total=0; collisions=0; example=None
for P in [101,503,1009,2003,5003,10007,20011]:
    I=sieve(P); high=[q for q in I if q*q>P]
    lo=2
    hi=P*P
    while lo<hi:
        mid=(lo+hi)//2
        if mid**3>=P**5: hi=mid
        else: lo=mid+1
    lower=lo+(lo%2)
    upper=int(P**1.68)//2*2
    for _ in range(15):
        N=2*rng.randint(lower//2,max(lower,upper)//2)
        G={i:[] for i in I}
        S=set(I)
        for q in high:
            for i in range(N%q,P+1,q):
                if i in S: G[i].append(q)
        pairs={}; asink={}; prodsink={}; groups=defaultdict(list)
        for i in I:
            for q in G[i]:
                a=(N-i)//q
                for s in G[q]:
                    b=(N-q)//s
                    assert a*b>P and a*s>P
                    path=(i,q,s,a,b)
                    for key,tab in [((a,b),pairs),((a,s),asink),((a*b,s),prodsink)]:
                        assert key not in tab, (N,P,path,tab.get(key))
                        tab[key]=path
                    groups[a*b].append(path)
                    total+=1
        for prod,L in groups.items():
            if len(L)>1:
                collisions+=1
                if example is None: example=(P,N,prod,L)
print("exact paths",total,"products repeated across different sinks",collisions,"example",example)
