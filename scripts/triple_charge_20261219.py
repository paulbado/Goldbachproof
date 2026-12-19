"""Rational upper sums for the triple charge and endpoint tests.

Uses the integer mesh method in grouped_dual_20261219.py.
Only decimal display uses floating point.
"""
from fractions import Fraction as Q
from functools import lru_cache

G=120000
S=10**16
y=Q('.499')
K0=Q(5,3)
profiles={
    'ordinary': (Q('.955'),12,6,1,3),
    'signed': (Q('.952'),36,18,4,7),
    'local': (Q('.966'),16,5,1,2),
    'weil': (Q('.954'),12,5,1,2),
}

def index(x):
    assert (G*x).denominator==1
    return int(G*x)

def up(a,b):
    assert a>=0 and b>0
    return (a+b-1)//b

@lru_cache(None)
def log_bound(a,b,high=False):
    # Enclosures for S*log(a/b) from 21 terms of the odd series.
    assert b<=a<=2*b
    if high:
        assert 18*S < 8*43*3**43
        x=up(S*(a-b),a+b)
        xx=up(x*x,S)
        tot=1 # omitted positive tail below one unit
        for j in range(21):
            tot+=up(2*x,2*j+1)
            x=up(x*xx,S)
    else:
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
    assert z%2==0 and k%2==0 and A%3==0
    b=4*A//3
    assert z<b and k<2*G
    tail=Q(sum(up(S*n*(i-A),i*(t*G-h*k-j*i))
               for i in range(A+1,G+1)),S)
    pair=0
    for i in range(G//2,z//2):
        # Cell [i/G,(i+1)/G]. Enlarge the v interval at the left.
        # Baseline numerator evaluated on the right.
        assert i+1<A
        numer=i*(S*(z-2*i)+(i+1-A)*log_bound(z-i,i))
        # Upper value for G*C(u), then cap v at C.
        c=k-G+max(0,2*i+2+k//2-2*G)
        w=min(z-i,c)
        if w>i:
            numer+=i*S*(w-i)+c*(b-i)*log_bound(w,i,True)
            numer-=b*(i+c)*log_bound(i+w,2*i)
        pair+=up(4*numer,i*i*(2*G-k))
    return K-Q(1,2)-a-tail-Q(pair,S)

def score(K,profile,g,local):
    R=K-profiles[profile][0]
    if local:
        D=(R**3-(R-y)**3)/3
        J=R*y-y**2/2
        pen=g*g*D/16+g*J/16+y/64
        loss=Q('.000045')
    else:
        assert 0<g*R<20
        pen=sum(max(g*R-i,0)**2-max(g*(R-y)-i,0)**2
                for i in range(20))/(16*g)
        loss=Q('.000135')
    return g*(first(K,profile)-loss)-pen

def p0(profile,g):
    J=(K0-profiles[profile][0])*y-y**2/2
    return g*J/16+y/64

columns=[('ordinary',False),('signed',False),
         ('local',True),('weil',True),('ordinary',True),('signed',True)]
rows=[
    ('1.67', ('9.65','.6790'),('9.65','.6862'),
     ('9.65','.6511','.143'),('9.60','.6767','.146'),
     ('9.60','.6774','.146'),('9.60','.6847','.147')),
    ('1.675', ('9.45','.6692'),('9.45','.6758'),
     ('9.50','.6435','.141'),('9.45','.6668','.144'),
     ('9.45','.6676','.144'),('9.45','.6742','.144')),
    ('1.68', ('9.25','.6569'),('9.25','.6629'),
     ('9.30','.6333','.138'),('9.25','.6543','.141'),
     ('9.30','.6553','.141'),('9.25','.6613','.141')),
    ('1.69', ('8.85','.6249'),('8.85','.6295'),
     ('8.95','.6053','.133'),('8.85','.6219','.135'),
     ('8.90','.6232','.136'),('8.85','.6279','.136')),
    ('1.70', ('8.40','.5830'),('8.35','.5864'),
     ('8.50','.5673','.127'),('8.40','.5796','.129'),
     ('8.40','.5811','.128'),('8.40','.5845','.129')),
]

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    for end,*tests in rows:
        assert len(tests)==len(columns)
        for (profile,local),test in zip(columns,tests):
            g,target,*extra=map(Q,test)
            value=min(score(K,profile,g,local) for K in (K0,Q(end)))
            print(end,profile,'A/C_N' if local else 'A(C)',float(value),'>',float(target))
            assert value>target
            if local:
                assert p0(profile,g)>extra[0]
