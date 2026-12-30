from fractions import Fraction as Q
from math import comb, log
from random import Random
from itertools import product
from scipy.special import betainc, beta
from scipy.integrate import quad
from sympy import factorint, primerange

def ints_at(s,b):
    # integral_0^s g(v) dv, integral_0^s v*g(v) dv, for 0<=s<=1
    G=sum(Q(2*b*(-1)**j*comb(b-1,j),2*j+2)*s**(2*j+2) for j in range(b))
    H=sum(Q(2*b*(-1)**j*comb(b-1,j),2*j+3)*s**(2*j+3) for j in range(b))
    return G,H

def f_at(s,b):
    G,H=ints_at(abs(s),b)
    return (1 if s>=0 else -1)*(abs(s)*G-H)

def check_profile(t,b):
    u=sum(t)
    ss=[]
    for I in product((0,1),repeat=len(t)):
        sig=(-1)**sum(I); s=u-2*sum((x for x,e in zip(t,I) if e),Q(0))
        ss.append((sig,s))
    # S_f/L as full divisor sum. Right side = integral g(v) sum sig*(s-v)_+
    sc=sum(sig*f_at(s,b)/2 for sig,s in ss)
    rhs=sum(sig*f_at(s,b) for sig,s in ss if s>0)
    assert sc==rhs
    # F_+(v)=-F_-(v) and F_0=0 on odd composite profiles
    for v in [Q(0),Q(1,100),Q(1,7),Q(1,2),Q(1)]:
        fp=sum(sig*max(Q(0),s+v)/2 for sig,s in ss)
        fm=sum(sig*max(Q(0),s-v)/2 for sig,s in ss)
        assert fp==-fm
    return sc

rng=Random(138)
signs=set(); count=0
for b in [1,2,4,8,16]:
    assert ints_at(Q(1),b)[0]==1
    assert sum(Q(2*b*(-1)**j*comb(b-1,j),2*j+4) for j in range(b))==Q(1,b+1)
    for k in [3,5,7]:
        for _ in range(20):
            a=[rng.randrange(1,50) for _ in range(k)]
            t=[Q(97*x,100*sum(a)) for x in a]
            sc=check_profile(t,b)
            if sc: signs.add(1 if sc>0 else -1)
            count+=1
assert signs=={-1,1}
print("exact profile identities",count,"both score signs",signs)

# Independent numerical quadrature on integer squarefree odd composite rows.
# log endpoints are dimensionless and the integration is split at all kinks.
rows=0; maxerr=0.; mass={b:0. for b in [2,8,32,128,512]}
for p in list(primerange(5,500))+[1009,2003,5003,10007,100003]:
    N=3*p+3; L=log(N)
    for i in primerange(21*N//100+1,(24*N+99)//100):
        n=N-i; fac=factorint(n)
        if len(fac)<3 or len(fac)%2==0 or max(fac.values())>1:continue
        t=[log(q)/L for q in fac]; u=sum(t)
        ss=[((-1)**sum(I),u-2*sum(x for x,e in zip(t,I) if e)) for I in product((0,1),repeat=len(t))]
        for b in mass:
            def J(s):
                a=abs(s)
                return (1 if s>=0 else -1)*(a*(1-a*a)**b+b*beta(1.5,b)*betainc(1.5,b,a*a))
            full=-sum(sig*J(s)/2 for sig,s in ss)
            mass[b]+=abs(full)*log(i)*L
            if rows<120:
                def integrand(v):
                    return 2*b*v*(1-v*v)**(b-1)*sum(sig*max(0.,s-v) for sig,s in ss)
                val=quad(integrand,0.,1.,points=sorted(set(s for _,s in ss if 0<s<1)),epsabs=1e-10)[0]
                maxerr=max(maxerr,abs(full-val))
                assert abs(full-val)<1e-9
        rows+=1
print("integer odd-composite rows",rows,"quadrature rows",min(rows,120),"max error",maxerr)
print("finite pooled unnormalized absolute masses",mass)
