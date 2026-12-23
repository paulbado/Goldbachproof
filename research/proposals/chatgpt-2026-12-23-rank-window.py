"""Self-contained exact CRT certificate. Uses integer comparisons only."""
from math import gcd,isqrt
assert __debug__
def prime(n):
    return n>=2 and (n==2 or (n%2 and all(n%i for i in range(3,isqrt(n)+1,2))))
def next_prime(n,step):
    while not prime(n):
        n+=step
    return n
def icbrt(n):
    a,b=0,1
    while b**3<=n:b*=2
    while a+1<b:
        m=(a+b)//2
        if m**3<=n:a=m
        else:b=m
    return a
P=next_prime(10**12+1,2)
p=next_prime(P-2,-2)
Q=icbrt(P**4)+1
assert (Q-1)**3<P**4<Q**3
M=2*3*5*7
H=9
u0=next(a for a in range(M) if all(gcd(a+i,M)>1 for i in range(1,H+1)))
Qmax=Q+3*P
def valid(N):
    assert N%M==0 and P**5<N**3<8*P**5
    lo=(N-P+Qmax-1)//Qmax
    hi=(N-2)//Q
    for u in range(lo,hi+1):
        d=gcd(u,M)
        assert d>1
        if prime(d) and (N-d)%u==0 and Q<=(N-d)//u<=Qmax:
            return False
    return True

Z=icbrt(P)
Js=[0,1,p-1,53,123456789]
for j in Js:
    tried=kept=0
    first=None
    for U in range(u0,13*Z//10+1,M):
        if 10*U<11*Z:continue
        start=(U+H-1)*Q
        r=M*((j*pow(M,-1,p))%p)
        for N in range(start+(r-start)%(p*M),start+Q,p*M):
            assert N%p==j and (N-P)>U*Qmax and N<(U+H)*Q
            tried+=1
            if valid(N):
                kept+=1
                if first is None:first=N
    assert kept
    print('P,p,Q,Qmax,U0 residue,j,first,kept,tried:',P,p,Q,Qmax,u0,j,first,kept,tried)
# Independent audit of a small full dyad: the only possible row for each u
# must be a multiple of gcd(u,N), so test it and the primality of q directly.
P=10007
N=4812054
assert prime(P) and P**5<N**3<8*P**5
Q=icbrt(P**4)+1
R=icbrt(8*P**4)
seen=[]
for u in range(1,N//Q+1,2):
    for q in range(max(Q,(N-P+u-1)//u),min(R,(N-3)//u)+1):
        if prime(q):
            seen.append(u)
            assert not prime(N-q*u)
print('small dyad',P,N,sorted(set(seen)),len(seen))
