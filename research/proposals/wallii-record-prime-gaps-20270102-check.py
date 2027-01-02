"""Exact diagnostics for high prefix-record transition inequalities.

Actual arithmetic records use only available prime factors < P. They are
not asserted BadFamily; the local rank-cut premise is checked explicitly.
No extrapolation from finite tests.
"""
from bisect import bisect_left,bisect_right
from math import isqrt
from random import Random

def primes(n):
    s=bytearray(b'\1')*(n+1);s[:2]=b'\0\0'
    for a in range(2,isqrt(n)+1):
        if s[a]:
            s[a*a:n+1:a]=b'\0'*(((n-a*a)//a)+1)
    return [a for a in range(n+1) if s[a]]

PS=primes(200000)
PSset=set(PS)
def nextp(x): return PS[bisect_right(PS,x)]

def allowed_maxes(P,N):
    # Factor all N-i for prime i in [3,P] via interval sieve.
    lo=N-P
    residual=list(range(lo,N-2));mx=[0]*len(residual)
    for q in PS:
        if q>isqrt(N):break
        for v in range(((lo+q-1)//q)*q,N-2,q):
            t=v-lo
            if residual[t]%q==0:
                if q<P:mx[t]=max(mx[t],q)
                while residual[t]%q==0:residual[t]//=q
    for t,v in enumerate(residual):
        if 1<v<P:mx[t]=max(mx[t],v)
    out=[]
    for i in PS[1:bisect_right(PS,P)]:
        r=mx[N-i-lo]
        if r and (not out or r>out[-1][1]):out.append((i,r,(N-i)//r))
    return out

# Rational exact sector via N^3>=P^5, N^25<=P^42.
def sector(P,N):return N%2==0 and N>P and N**3>=P**5 and N**25<=P**42

def inspect(P,N,prev,new):
    i0,r0,b0=prev;i,r,b=new
    assert i0<i and r0<r and b0>b and b%2==b0%2==1
    di=i-i0;dr=r-r0
    assert dr*b==r0*(b0-b)-di
    # relevant new r >= .75 P, and predecessor coverage i <= next prime of r0
    if 4*r<3*P or i>r or i>nextp(r0):return False,False,0,0
    assert 5*N*dr>=P*P # dr>=2D, D=P^2/(10N)
    if 10*N*(r-i)>P*P:return True,False,0,0
    g=nextp(r0)-r0
    assert dr<=2*g and 10*N*g>=P*P
    assert r0<=r<=r0+2*g
    assert 10*N*dr*g>=P*P*dr # g>=D (multiply by dr)
    return True,True,dr,g*g

rng=Random(83007)
heights=records=eligible=late=0
for P in [101,503,1009,2003,5003,10007,20011,50021]:
    # construct deterministic approximate interval and then exact test
    a=int(P**(5/3))+2;b=int(P**1.68)-2
    for _ in range(20):
        N=2*(rng.randrange(a,b)//2)
        if not sector(P,N):continue
        heights+=1;rs=allowed_maxes(P,N);records+=len(rs)
        mass=energy=0
        for old,new in zip(rs,rs[1:]):
            e,l,dr,gg=inspect(P,N,old,new);eligible+=e;late+=l;mass+=dr;energy+=gg
        assert mass*P*P<=20*N*energy
# Directed search for special *actual factor equations* with local premises.
# No requirement that other positions satisfy BadFamily: not a counterexample.
witness=None
for r in PS[2:bisect_left(PS,50000)]:
    P=nextp(r)
    r0=PS[bisect_left(PS,r)-1]
    dr=r-r0
    if 4*r<3*P:continue
    lo=int(P**(5/3)/r)-3;hi=int(P**1.68/r)+3
    for b in range(max(3,lo)|1,hi+1,2):
        i=r
        i0=i-2*r0+dr*b
        if i0 not in PSset or not 3<=i0<i:continue
        N=i+r*b
        if sector(P,N):
            e,l,dr_,gg=inspect(P,N,(i0,r0,b+2),(i,r,b))
            assert e and l
            witness=(P,N,i0,r0,b+2,i,r,b,dr);break
    if witness:break
print("heights",heights,"records",records,"eligible high transitions",eligible,"late tested",late)
print("one local witness",witness)
assert witness
Pw,Nw,i0,r0,b0,i,r,b,dr=witness
rs=allowed_maxes(Pw,Nw)
assert (i0,r0,b0) in rs and (i,r,b) in rs
assert rs.index((i,r,b))==rs.index((i0,r0,b0))+1
print("witness allowed-factor record sequence:",rs)
# Early singleton record obstruction to prefix-only tests.
P=1009;p=PS[bisect_left(PS,P)-1]
for h in range(3,P,2):
    N=3+p*h
    if sector(P,N):
        assert allowed_maxes(P,N)==[(3,p,h)]
        # N-5 prime or not, check that at least one odd-prime label
        # fails the actual BadFamily condition (prime or factor >= P).
        viol=[i for i in PS[1:bisect_right(PS,P)] if all((N-i)%q for q in PS[:bisect_left(PS,P)])]
        print("singleton relaxed example:",P,N,p,h,"labels with no allowed prime divisor:",viol[:3])
        break
else: raise AssertionError("no singleton height")
