"""Exact Iwaniec angular cap + shared cofactor upper envelope."""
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
    assert Q(1,2)<b<Q(2,3)
    return 8*(upper_log(b/6,2*b)+upper_log(Q(1,7)-b/6,(6-7*b)/Q(5,2)))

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


data={
'count':[
('.001','.6266976','.9372096','.6743913','.6296417','.9383421','.6766892','.0754'),
('.005','.6311707','.9390055','.6748809','.6341331','.9401536','.6772191','.0705'),
('.010','.6368409','.9412626','.6756222','.6398224','.9424307','.6780151','.0638'),
('.015','.6425886','.9435356','.6765148','.6455856','.9447224','.6789684','.0566'),
('.020','.6484016','.9458312','.6775648','.6514094','.94704','.6800745','.0488'),
('.025','.654269','.9481494','.6787793','.6572838','.9493773','.6813536','.0404'),
('.030','.6601785','.9504943','.6801641','.6631958','.9517419','.6828048','.0315'),
('.035','.6661183','.9528671','.6817269','.6666','.9564434','.6848826','.0219'),
('.040','.6666','.960271','.6844791','.6666','.9644016','.6878808','.0100')],
'mass':[
('.001','.6260464','.9368154','.41856','.6289945','.9379466','.4190932','.1224'),
('.005','.6305294','.9386121','.4182674','.633499','.9397596','.4188112','.1145'),
('.010','.6362233','.9408738','.417946','.6392163','.9420447','.4185028','.1039'),
('.015','.6420072','.9431617','.4176742','.6450201','.9443559','.4182444','.0922'),
('.020','.6478707','.9454804','.4174516','.650899','.9466983','.4180374','.0796'),
('.025','.6538022','.9478337','.417281','.6568421','.949076','.4178822','.0661'),
('.030','.6597905','.9502248','.4171641','.6628377','.9514909','.4177818','.0516'),
('.035','.6658237','.9526567','.4171018','.6666','.95603','.4173514','.0360'),
('.040','.6666','.9599925','.4162119','.6666','.9642111','.4163569','.0165')]
}
K0,K1=Q(5,3),Q('1.67')
for kind,rows in data.items():
    for row in rows:
        kap,b0,z0,m0,b1,z1,m1,claim=map(Q,row)
        n=300
        worst=None
        for i in range(n):
            lo=K0+(K1-K0)*i/n; hi=K0+(K1-K0)*(i+1)/n
            b,z,mu=[x+(y-x)*Q(i+1,n) for x,y in zip((b0,z0,m0),(b1,z1,m1))]
            v=bound(lo,hi,kap,b,z,mu,kind)
            worst=v if worst is None else min(worst,v)
        print(kind,'kappa',float(kap),'lower',float(worst),'claim',float(claim),flush=True)
        assert worst>claim
# Triple upper bound and narrow b <= .31 branch
from math import factorial
b,c=Q('.59413'),Q('.213')
assert 3*b>K1
elo=sum((-c/2)**j/factorial(j) for j in range(14))
Glo=c/2-1+elo
assert (3*b-K1)*c+Glo>Uhi(b)
# Cofactor removal and total shared deficit from 85f8ebc
d=Q('.001853')
lower=Q('.306')-c-2*logbd(Q('.5')/Q('.4996'))[1]-d/Q('.0509')
print('triple cap <.213, deep actual doubles >',float(lower))
assert lower>Q('.0549')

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
    for N in range(start,start+30,2):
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
