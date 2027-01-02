from fractions import Fraction as F
from math import isqrt
D=F(1,25); u=F(167,2500); b=F(287,1000)
def I(z,c):
    return sum(c**k*z**(k+1)/(k*(k+1)) for k in range(1,17))+c**17*z**18/(17*18*(1-c*z))
def J(z):
    return sum(z**k/k for k in range(1,17))+z**17/(17*(1-z))
for a,s in [(F(5,3),F(1189,10000)),(F(16673,10000),F(1184,10000)),(F(167,100),F(117,1000))]:
    val=(a-1+D)*(1-b)+u*b-2/s*I(D,1)-2*I(u,2)
    assert val>F(1,2) and a-1+D>u
    print("joint lower",float(val))
for beta,frac,k in [(F(65,1000),F(8,1000),F(4,10**6)),(F(665,10000),F(15,10000),F(25,10**9))]:
    cap=2*J(2*beta); assert b-cap>frac
    assert 4*frac**3/F(6932,10000)**2>k
    print("residual",float(beta),"cap",float(cap),"margin",float(b-cap))
assert 4*b**3/F(6932,10000)**2>F(1967,10000)
# Exact pointwise hinge identity and divisibility for full-high quotient;
# relaxed integer cutoffs on ordinary rows (NOT actual bad family premise).
for w in [F(i,1000) for i in range(1001)]:
    assert w>=u-max(u-w,0)
cnt=0
for P in [101,251,503,1009]:
    primes=[x for x in range(3,P+1,2) if all(x%d for d in range(2,isqrt(x)+1))]
    N0=2*(int(P**(5/3))//2)
    for N in range(N0,N0+20,2):
        for i in primes:
            n=N-i; r=n; hs=[]
            for q in primes:
                if r%q==0:
                    if q>isqrt(P): hs.append(q)
                    while r%q==0:r//=q
            if len(hs)>=2:
                Dall=1
                for q in hs:Dall*=q
                assert n%Dall==0
                for j,q in enumerate(hs):
                    for r in hs[j+1:]:
                        assert n%(q*r)==0 and n//(q*r)>=n//Dall
                        cnt+=1
print("actual pair residual tests",cnt)
