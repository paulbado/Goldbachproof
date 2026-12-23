"""Exact finite certificates of the CRT construction for small windows."""
from math import prod
def prime(n):
    return n>=2 and all(n%i for i in range(2,int(n**.5)+1))
def nextprime(n):
    while not prime(n): n+=1
    return n
for H in range(2,7):
    R=2*H
    roots=[p for p in range(3,R+1) if prime(p)]
    M=2*prod(r*r for r in roots)
    residue=0
    s=R
    for r in roots:
        s=nextprime(s+1)
        residue+=M*((r-residue)*pow(M,-1,s)%s)
        M*=s
    P=nextprime(12*M+1)
    D=(P//(2*M)+1)*M
    start=6*P+(residue-6*P)%M
    starts=list(range(start,6*P+P//3+1,M))
    assert len(starts)>=4 and len(set(n%D for n in starts))==len(starts)
    checked=0
    for n in starts:
        for i in range(R):
            N=n+i*D
            assert N%M==residue and 6*P<=N<2*(R+1)*P
            # Every possible cofactor, without enumerating labels through P.
            for b in range(3,R+1,2):
                r=next(p for p in roots if b%p==0)
                assert N%r==0
                if (N-r)%b==0:
                    q=(N-r)//b
                    assert b==r and any(q%t==0 and q>t for t in range(R+1,s+1))
                checked+=1
    print(H,P,D,start,len(starts),checked)
