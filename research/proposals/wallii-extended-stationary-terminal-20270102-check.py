"""Exact rational audit of widened terminal domain, sector-adapted level,
density and residual quadrature. Finite diagnostics are not an asymptotic proof."""
from fractions import Fraction as F
from math import ceil, factorial
from random import Random

K0=F(5,3); KS=F(10003,6000); K1=F(42,25)
ranges=[
    (K0,KS,F('.1189'),F('.119'),F('.239'),F('.797'),F('.042')),
    (KS,K1,F('.117'),F('.1171'),F('.236'),F('.731'),F('.041'))
]
delta=F('.1')
for a,b,s,h,u,t,D in ranges:
    marginFB=a-s-F(3,2)
    marginR=2*(1-delta)-b-h
    # T²>N; q>D_sieve; sieve exponent < 1.
    assert marginFB>0 and marginR>0 and 2*(1-delta)>b and 1-delta>s
    E=[
        1+s-h,
        s+(b+h)/2+(1-delta)*(2*u-F(1,2)),
        2*s+F(3,2)-a/2,
        (b+h)/2+s*(1+t)/2,
        F(7,8)+s*(5-t)/4,
        1-u/2+s,
        F(5,4)-a/4+5*s/4,
        F(3,4)+5*s/4,
        F(1,2)+s
    ]
    assert 0<t<1 and 2*u<F(1,2) and F(0)<D<=delta
    assert max(E)<1
    print("range",a,b, "parameters",s,h,u,t,
          "FB/R",marginFB,marginR,"exponents", E,"maximum",float(max(E)))
assert 2*(1-delta)-K1-F('.1162')==F('.0038')

def integral_log_upper(D):
    return sum(D**(k+1)/F(k*(k+1)) for k in range(1,5))+D**6/(30*(1-D))
def A(K,D,s):
    return 1-(F(1,2)+2*integral_log_upper(D)/s)/(K-1+D)
ell=F('.6932')
assert sum(ell**k/factorial(k) for k in range(11))>2
amin=min(A(a,D,s) for a,b,s,h,u,t,D in ranges)
assert amin==F(10337974958617121,37838215812500000)>F('.27321')
assert 4*amin**3/ell**2>F('.16976')
print("minimum density",amin,float(amin),"normalized weight",float(4*amin**3/ell**2))

def log_upper(r):
    z=(r-1)/(r+1)
    assert 0<z<1
    return 2*sum(z**(2*k+1)/F(2*k+1) for k in range(16))+2*z**33/(33*(1-z*z))
def quad(beta,K,n=128):
    step=beta/n; tot=F(0); a=F(1,2)
    for j in range(n):
        c=1-(j+1)*step
        b=(K-j*step)/2
        assert a<b<c
        ratio=b*(c-a)/(a*(c-b))
        G=log_upper(ratio)/c**2+(1/(c-b)-1/(c-a))/c
        tot+=F(ceil(G*10**12),10**12)
    return tot*8*step
for beta,center,coef in [(F('.00595'),F('.0016'),F(3,10**8)),
                         (F('.00598'),F('.00015'),F(2,10**11))]:
    for a,b,s,h,u,t,D in ranges:
        for K in [a,b]:
            upper=quad(beta,K)
            assert A(K,D,s)-upper>center
            print("beta/K/s",beta,K,s,"Bupper",upper,"margin",float(A(K,D,s)-upper))
    assert 4*center**3/ell**2>coef

# Layercake endpoints, neighbouring rational points and random samples for both wider cutoffs.
# Test finite-grid lower/upper approximation links, including the right endpoint.
rng=Random(1302); checks=0
for a,b,s,h,u,t,D in ranges:
    J=257
    args=[F(0),F(1)]+[1-D*j/J+v for j in range(J+1) for v in [-F(1,10**9),F(0),F(1,10**9)]]
    args += [F(rng.randrange(100001),100000) for _ in range(4000)]
    for ai in args:
        if 0<=ai<=1:
            exact=min(D,1-ai)
            approx=D-D/J*sum(ai>1-D*j/J for j in range(1,J+1))
            assert exact-D/J<=approx<=exact
            checks+=1
    # Ascending integration upper bound and vanishing difference.
    # f(t)=-log(1-t); upper sum <= integral + D/J*f(D).
    raw = D/J*sum(F(ceil(log_upper(1/(1-D*j/J))*10**12),10**12) for j in range(1,J+1))
    assert raw<=integral_log_upper(D)+D/J*log_upper(1/(1-D))
print("finite rational layercake checks",checks)
