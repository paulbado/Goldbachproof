"""Exact upper sums and endpoint certificates for the truncated A4 statistic.
Only the decimal output uses floating point.
"""
from fractions import Fraction as Q
from functools import lru_cache

grid = 60000
scale = 10**16
y = Q('.499')
a = Q('.925')
K0 = Q(5,3)
loss = Q('.000135')

def index(x):
    v = grid*x
    assert v.denominator==1
    return int(v)

def up(a,b):
    assert a>=0 and b>0
    return (a+b-1)//b

def loglow(a,b):
    # Returns a lower bound for scale*log(a/b).
    assert b<=a<=2*b
    x=scale*(a-b)//(a+b)
    xx=x*x//scale
    tot=0
    for j in range(21):
        tot+=2*x//(2*j+1)
        x=x*xx//scale
    return tot

@lru_cache(None)
def tail(K,signed):
    # Right endpoint sum of the single-factor correction.
    k,A=index(K),index(a)
    if signed:
        n,u,v,w=36,18,4,7
    else:
        n,u,v,w=12,6,1,3
    return Q(sum(up(scale*n*(i-A),i*(u*grid-v*k-w*i))
                 for i in range(A+1,grid+1)),scale)

@lru_cache(None)
def pair(K,six,alpha=a):
    k,z,A=index(K),index(K-y),index(alpha)
    assert z%2==0 and 3*z<4*A
    total=0
    # Mesh cell [i/G,(i+1)/G]. Use the longer v interval at left.
    for i in range(grid//2,z//2):
        # Integral of 1+(u-2a/3)/v. Evaluated at right endpoint
        # in u, but on the v interval at left. Log has negative sign.
        numer=3*scale*(z-2*i)-(2*A-3*(i+1))*loglow(z-i,i)
        if six:
            # 1/lambda = max(1/l1,1/l2), use 1/l1 plus correction.
            r=5*grid-2*k-2*(i+1)
            total+=up(4*numer,3*i*r)
            # l2>=l2((i+1)/G,(z-i)/G) and
            # l1-l2 = 3(v-v0)/5. Integrate positive part,
            # replacing 1+(u-2a/3)/v by 1.
            s=7*grid-k-5*(i+1)-3*(z-i)
            t=max(0,12*(z-i)-(3*grid+6*k-10*(i+1)))
            total+=up(scale*t*t,24*i*r*s)
        else:
            r=3*grid-k-2*(i+1)
            total+=up(2*numer,3*i*r)
    return Q(total,scale)

def score(K,six,signed,g):
    R=K-a
    first=K-Q(1,2)-a-tail(K,signed)-pair(K,six)-loss
    assert 0<g*R<20
    cost=sum(max(g*R-j,0)**2-max(g*(R-y)-j,0)**2
             for j in range(20))/(16*g)
    return g*first-cost

rows=[
    # end, original level, sixth moment, sixth moment + signed
    ('1.67', ('7','.40'), ('7.6','.47'), ('7.7','.488')),
    ('1.675',('6.75','.37'), ('7.4','.45'), ('7.45','.466')),
    ('1.68', ('6.35','.342'), ('7.1','.432'), ('7.2','.443')),
    ('1.69', ('5.6','.27'), ('6.6','.375'), ('6.7','.389')),
    ('1.70', ('4.6','.19'), ('5.9','.315'), ('6','.325')),
]
if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    for end,*tests in rows:
        for data,(six,signed) in zip(tests,[(False,False),(True,False),(True,True)]):
            g,target=map(Q,data)
            value=min(score(K,six,signed,g) for K in (K0,Q(end)))
            print(end,'sixth' if six else 'ordinary','signed' if signed else 'F',float(value),'>',float(target))
            assert value>target
