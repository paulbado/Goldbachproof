"""Exact certificate: shared short-cofactor upper envelope and all-row angular/top-tail costs."""
from fractions import Fraction as Q
from math import log, prod, ceil

def logbd(x,n=12):
    assert x>0
    if x<1:
        lo,hi=logbd(1/x,n);return -hi,-lo
    t=(x-1)/(x+1)
    lo=2*sum((t**(2*j+1)/(2*j+1) for j in range(n)),Q(0))
    return lo,lo+2*t**(2*n+1)/((2*n+1)*(1-t*t))

def upper_log(c,x):
    lo,hi=logbd(x);return c*(hi if c>=0 else lo)

def Uhi(b):
    return 2*(upper_log(b,2*b)+upper_log(1-b,2*(1-b)))

def Hhi(K,z):
    C=5-K
    return 12*(upper_log(z/C,z)+upper_log((1-2*z/C)/2,(C-2*z)/(C-2)))

def cap(K,b,z,mu,beta,kind):
    # Max of zero, triple debit remainder, exact-short-double remainder.
    a1,d1=(1+beta)*K-z-3*beta*b,1+beta
    if kind=='count':a2,d2=K-z-mu,Q(1)
    elif kind=='mass':a2,d2=(1-mu)*K-z,1-mu
    else:raise ValueError
    assert d1>d2>0
    w=max(Q(0),a1/d1,a2/d2)
    assert w<Q('.08') # all positive price supported strictly below 1/2
    pts=sorted({v for v in (Q(0),w,a1/d1,a2/d2,(a1-a2)/(d1-d2)) if 0<=v<=w})
    res=Q(0)
    for x,y in zip(pts,pts[1:]):
        a,d=max(((Q(0),Q(0)),(a1,d1),(a2,d2)), key=lambda ad:ad[0]-ad[1]*(x+y)/2)
        assert a-d*x>=0 and a-d*y>=0
        # integral 2*(a-d*w)/(1/2-w)
        res+=2*(d*(y-x)+upper_log(a-d/2,(Q(1,2)-x)/(Q(1,2)-y)))
    return res

def bound(lo,hi,kappa,b,z,mu,kind):
    s0=hi-Q(1,2)+kappa
    assert Q('.5')<b<z<1 and Q('.8')<=z and s0>z
    assert 2*b>s0 and 3*b>hi and 0<mu<1
    beta=(s0-z)/(2*b-s0)
    return (lo-Q(1,2)-z-beta*Uhi(b)-Hhi(hi,z)-cap(hi,b,z,mu,beta,kind))/mu

# kappa, endpoint parameters b,z,mu at 5/3 then at 1.67, weaker strict certified claim
data={
'count':[
('.001','.628075','.939891','.674411','.631062','.941025','.676743','.0321'),
('.005','.632519','.941752','.674954','.635528','.942893','.677329','.0266'),
('.010','.638158','.944069','.675766','.641192','.945222','.678195','.0192'),
('.015','.643885','.946383','.676734','.646942','.947546','.679219','.0113'),
('.020','.649692','.948695','.677858','.652769','.949870','.680402','.0028'),
('.021','.650862','.949158','.678102','.653942','.950334','.680658','.0010'),
('.0215','.651448','.949389','.678226','.654530','.950567','.680789','.00015')],
'mass':[
('.001','.627780','.939699','.417822','.630785','.940843','.418365','.0521'),
('.005','.632257','.941579','.417530','.635287','.942735','.418086','.0432'),
('.010','.637949','.943929','.417216','.641009','.945099','.417787','.0313'),
('.015','.643742','.946286','.416957','.646828','.947470','.417545','.0184'),
('.020','.649627','.948651','.416754','.652738','.949849','.417360','.0046'),
('.021','.650815','.949126','.416721','.653931','.950326','.417329','.0017'),
('.0215','.651410','.949363','.416705','.654528','.950565','.417315','.00025')]
}
K0,K1=Q(5,3),Q('1.67')
for kind,rows in data.items():
    for row in rows:
        kap,b0,z0,m0,b1,z1,m1,claim=map(Q,row)
        n=500
        worst=None
        for i in range(n):
            lo=K0+(K1-K0)*i/n; hi=K0+(K1-K0)*(i+1)/n
            b,z,mu=[x+(y-x)*Q(i+1,n) for x,y in zip((b0,z0,m0),(b1,z1,m1))]
            v=bound(lo,hi,kap,b,z,mu,kind)
            worst=v if worst is None else min(worst,v)
        print(kind,'kappa',float(kap),'lower',float(worst),'claim',float(claim),flush=True)
        assert worst>claim

# A deeper strip near the exact base height, fixed parameters and one explicit cell.
for kind,b,z,mu,claim in [
    ('count','.653211','.950083','.678610','.0007'), 
    ('mass','.653200','.950076','.416661','.0012')]:
    ans=bound(K0,K0+Q('.00005'),Q('.023'),Q(b),Q(z),Q(mu),kind)
    print(kind,'kappa .023 (K<=5/3+.00005)',float(ans),'claim',claim,flush=True)
    assert ans>Q(claim)

# Pointwise identities on finite occupied prime rows, not an analytic asymptotic test.
def primes(n):
    s=bytearray(b'\1')*(n+1);s[:2]=b'\0\0'
    for p in range(2,int(n**.5)+1):
        if s[p]:s[p*p:n+1:p]=b'\0'*((n-p*p)//p+1)
    return [p for p in range(2,n+1) if s[p]]
checks=0
for P in (101,503,1009,2003):
    ps=primes(P);hh=[q for q in ps if q*q>P]
    start=2*ceil(P**(5/3)/2)
    for N in range(start,start+80,2):
        K=log(N,P)
        if K>1.67:continue
        for ell in ps[1:]:
            qs=[q for q in hh if (N-ell)%q==0]; ts=[log(q,P) for q in qs]
            s=sum(ts); v=(N-ell)//prod(qs); w=log(v,P)
            assert len(qs)<=3 and s<=K-w+1e-12
            for kind,rows in data.items():
                for row in rows:
                    kap,b,z,mu=map(float,row[:4])
                    s0=K-.5+kap
                    beta=(s0-z)/(2*b-s0)
                    a=sum(max(0,b-t) for t in ts)
                    h=sum(max(0,t-z) for t in ts)
                    x=(1 if kind=='count' else s)*int(len(qs)==2 and s>s0)
                    g=max(0,(1+beta)*(K-w)-z-3*beta*b,
                          (K-w-z-mu) if kind=='count' else (1-mu)*(K-w)-z) if len(qs)>=2 else 0
                    assert s<=z+beta*a+h+mu*x+g+1e-11
                    checks+=1
print('finite row-price inequality checks',checks)
