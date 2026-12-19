"""Exact endpoint tests for the grouped dual polynomial bound.

Uses a simplified version of the upper sums in short_hybrid_20261219.py.
Every asserted inequality uses integers or rational numbers.
"""
from fractions import Fraction as Q
from functools import lru_cache

G=60000
S=10**16
y=Q('.499')
K0=Q(5,3)
profiles={
    'ordinary': (Q('.929'),12,6,1,3),
    'signed': (Q('.925'),36,18,4,7),
    'local': (Q('.946'),16,5,1,2),
}

def index(x):
    assert (G*x).denominator==1
    return int(G*x)

def up(a,b):
    assert a>=0 and b>0
    return (a+b-1)//b

def loglow(a,b):
    # Lower bound for S*log(a/b).
    assert b<=a<=2*b
    x=S*(a-b)//(a+b)
    xx=x*x//S
    tot=0
    for j in range(21):
        tot+=2*x//(2*j+1)
        x=x*xx//S
    return tot

@lru_cache(None)
def first(K,profile):
    a,n,t,h,j=profiles[profile]
    k,z,A=index(K),index(K-y),index(a)
    assert z%2==0 and 3*z<4*A and k<2*G
    # Exponents of the square of the normalized large-sieve error
    # other than 2s+K-2. Use 2u+v <= 3z/2 and v <= z-1/2.
    assert (2*G-k)+3*z < 4*G
    assert 2*z<3*G and 2*z<G+k
    # Right-endpoint sum of the increasing tail integrand.
    tail=Q(sum(up(S*n*(i-A),i*(t*G-h*k-j*i))
               for i in range(A+1,G+1)),S)
    pair=0
    for i in range(G//2,z//2):
        # Widen the v integration using the left endpoint for u.
        # The logarithm has a negative coefficient.
        numer=3*S*(z-2*i)-(2*A-3*(i+1))*loglow(z-i,i)
        pair+=up(2*numer,3*i*(2*G-k))
    loss=Q('.000045') if profile=='local' else Q('.000135')
    return K-Q(1,2)-a-tail-Q(pair,S)-loss

def score(K,profile,g):
    R=K-profiles[profile][0]
    if profile=='local':
        D=(R**3-(R-y)**3)/3
        J=R*y-y**2/2
        pen=g*g*D/16+g*J/16+y/64
    else:
        assert 0<g*R<20
        pen=sum(max(g*R-i,0)**2-max(g*(R-y)-i,0)**2
                for i in range(20))/(16*g)
    return g*first(K,profile)-pen

def p0(g):
    J=(K0-profiles['local'][0])*y-y**2/2
    return g*J/16+y/64

# The local column includes a guaranteed coefficient of (1 - 1/C_N).
rows=[
    ('1.67', ('8.15','.5322'), ('8.15','.5445'), ('8','.4822','.125')),
    ('1.675',('7.95','.5170'), ('8','.5287'), ('7.8','.4688','.122')),
    ('1.68', ('7.70','.50009'), ('7.75','.51114'), ('7.60','.4535','.119')),
    ('1.69', ('7.25','.4610'), ('7.25','.4708'), ('7.15','.4178','.112')),
    ('1.70', ('6.80','.4154'), ('6.80','.4241'), ('6.70','.3755','.106')),
]

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    for end,*tests in rows:
        for profile,test in zip(profiles,tests):
            g,target,*extra=map(Q,test)
            value=min(score(K,profile,g) for K in (K0,Q(end)))
            print(end,profile,float(value),'>',float(target))
            assert value>target
            if profile=='local':
                assert p0(g)>extra[0]
