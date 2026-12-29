"""Rational margins and exact congruence checks for the switched-core sieve."""
from fractions import Fraction as F
from math import gcd, isqrt, log, prod
from random import Random

def f(x):return F(str(x))
def cert():
    eta=f('.001')
    # Kmax, s0, original lambda, switch lambda, small cofactor boundary, direct lambda
    rows=[('1.68','1.22','.025','.08','.09','.10'),
          ('1.75','1.22','.008','.035','.045','.09'),
          ('1.79','1.20','.002','.005','.015','.09')]
    for k,s0,l0,l,wc,ld in (map(F,row) for row in rows):
        t0=s0/2
        # Original strip, from a5a2f13, equation (1).
        m0=min(1-s0-l0+F(1,4),(3-k-s0-3*l0-eta)/2,
               1-s0+(F(5,3)-1-l0)/2)
        assert F(5,3)-s0-l0>0
        # Switched strip: x=K-t, w=K-s; 1-x+min(u,w)/2 >=
        # min(1.25-K+t, 1-K/2).
        m=min(1+F(1,4)-k+t0-l,1-k/2-l,
              (3-2*k+t0-3*l-eta)/2,
              1-k/2-l,
              (2-2*k+3*t0-3*l)/2,wc-l,
              t0-l)
        # small-cofactor switch: u+w <= K/2+w/2
        md=1-k/2-wc/2-ld
        assert min(m0,m,md)>0
        cap=max(2/l0,8/l**2,8/ld**2)
        print('K<=',float(k),'old/switch/direct margins',m0,m,md,
              'caps',float(2/l0),float(8/l**2),float(8/ld**2),'max',float(cap))
    # At K=1.8, original high-frequency and switch high-frequency
    # constraints intersect at s=1.2 when t=s/2 (lambda=eta=0).
    K=F(9,5);s=F(6,5)
    assert 3-K-s==0 and 3-2*K+s/2==0

def primes(n):
    a=bytearray(b'\1')*(n+1);a[:2]=b'\0\0'
    for p in range(2,isqrt(n)+1):
        if a[p]:a[p*p::p]=b'\0'*((n-p*p)//p+1)
    return [p for p in range(2,n+1) if a[p]]

def p_factors(n):
    out=[]
    for p in primes(isqrt(n)+1):
        if n%p==0:
            out.append(p)
            while n%p==0:n//=p
    if n>1:out.append(n)
    return out

def divs_from(ps):
    ds=[1]
    for p in ps:ds=ds+[d*p for d in ds]
    return ds

def density_checks():
    for d in (1,2,3,5,6,10,15,30,42,70,105):
        ps=p_factors(d);assert prod(ps)==d
        expected=prod(2*p-1 for p in ps)
        for n in range(2,50,2):
            r=107
            assert gcd(r,d)==1
            brute=sum((q*(n-r*v*q))%d==0 for v in range(d) for q in range(d))
            assert brute==expected
    rng=Random(291225);tests=0
    for _ in range(5000):
        ps=rng.sample([2,3,5,7,11],rng.randrange(0,5));d=prod(ps)
        N=2*rng.randint(1000,100000);P=rng.randint(50,700)
        r=rng.choice([17,19,23,29]);v=rng.randint(1,60)
        nq=[p for p in ps if N%p==0]
        a=prod(p for p in nq if v%p==0);assert v%a==0
        w=v//a
        n0=prod(nq)
        bs=divs_from([p for p in ps if n0%p and v%p])
        lo=(N-P+r*v-1)//(r*v); hi=(N-1)//(r*v)
        brute=sum(q*(N-r*v*q)%d==0 for q in range(lo,hi+1))
        got=0
        for b in bs:
            c=d//(a*b)
            # q=c*x; x residue N/a times inverse(c*r*w) mod b
            res=(N//a*pow(c*r*w,-1,b))%b if b>1 else 0
            den=2*d*r*w
            assert den==2*b*c*r*v
            got+=(2*N-1-2*c*r*v*res)//den-(2*(N-P)-1-2*c*r*v*res)//den
        assert got==brute,(N,P,r,v,d,brute,got)
        tests+=1
    print('density tables:',11*24,'switched floor CRT tests:',tests)

def singular_mean():
    # S(vN), conditional on gcd(v,N)=1; truncate universal twin product
    # at 200009 only for numerical illustration (not a certificate).
    V=200000; ps=primes(2*V+20)
    C2=prod(1-1/(p-1)**2 for p in ps if 2<p<=200009)
    weight=[1.]*(2*V+1)
    for p in ps:
        if p<=2 or p>2*V:continue
        for v in range(p,2*V+1,p):weight[v]*=(p-1)/(p-2)
    for N in [2,30,210,30030,9699690,223092870,2*100003]:
        A=2*C2*prod((p-1)/(p-2) for p in p_factors(N) if p>2)
        got=A*sum(weight[v]/v for v in range(V+1,2*V+1) if gcd(v,N)==1)/log(2)
        print('singular factor harmonic mean',N,got)
if __name__=='__main__':
    cert();density_checks();singular_mean()
