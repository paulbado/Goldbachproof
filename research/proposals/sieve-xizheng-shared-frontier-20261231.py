"""Exact Xi–Zheng angular cap + shared cofactor upper envelope."""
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

eps=Q(1,100000)
bands=[
(Q(1,2),Q(34,67)-eps,240,184,217),
(Q(34,67)-eps,Q(12,23),8,5,5),
(Q(12,23),Q(32,61)-eps,32,32,43),
(Q(32,61)+eps,Q(8,15),24,16,17),
(Q(8,15),Q(7,13)-eps,48,40,49),
(Q(7,13)+eps,Q(6,11),16,11,12),
(Q(6,11),Q(4,7)-eps,32,28,35)]
def uprim(a,l,h,c,A,B,upper=True):
    coeffs=(Q(a,A),Q(1,B)-Q(a,A))
    args=(h/l,(A-B*h)/(A-B*l))
    def val(coef,arg):
        lo,hi=logbd(arg)
        return coef*((hi if coef>=0 else lo) if upper else (lo if coef>=0 else hi))
    return c*sum(val(k,arg) for k,arg in zip(coeffs,args))
for l,h,c,A,B in bands:
    assert l<h and A-B*h>0
    for t in (l,h):assert c*(6-7*t)<=8*(A-B*t)
for a,b in zip(bands,bands[1:]):assert a[1]<=b[0]
def Uhi(a):
    assert Q(1,2)<a<Q(2,3)
    ans=uprim(a,Q(1,2),a,8,6,7)
    for l,h,c,A,B in bands:
        if l<a:
            h=min(a,h)
            ans+=uprim(a,l,h,c,A,B)-uprim(a,l,h,8,6,7,False)
    return ans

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


data={'count': [('0.001', '0.6265536', '0.9371646', '0.6743888', '0.6294941', '0.9382981', '0.6766874', '0.0774'), ('0.005', '0.6310257', '0.9389596', '0.674877', '0.6339845', '0.9401084', '0.6772171', '0.0726'), ('0.01', '0.6366951', '0.9412141', '0.6756182', '0.6396732', '0.9423826', '0.6780126', '0.0659'), ('0.015', '0.6424419', '0.9434856', '0.6765103', '0.6454355', '0.9446741', '0.6789615', '0.0587'), ('0.02', '0.6482548', '0.9457782', '0.6775594', '0.6512597', '0.9469869', '0.6800704', '0.0509'), ('0.025', '0.654122', '0.948095', '0.6787722', '0.6571339', '0.9493236', '0.6813456', '0.0425'), ('0.03', '0.6600317', '0.950438', '0.6801554', '0.6630464', '0.9516863', '0.6827943', '0.0336'), ('0.035', '0.6666', '0.9522431', '0.6816101', '0.6666', '0.9562471', '0.6848456', '0.024'), ('0.04', '0.6666', '0.9600715', '0.6844417', '0.6666', '0.9641951', '0.6878419', '0.0122'), ('0.042', '0.6666', '0.9632587', '0.6856783', '0.6666', '0.9674365', '0.6891463', '0.0067'), ('0.043', '0.6666', '0.9648655', '0.6863193', '0.6666', '0.969072', '0.6898215', '0.0038'), ('0.044', '0.6666', '0.9664816', '0.6869754', '0.6666', '0.9707177', '0.6905122', '0.0007')], 'mass': [('0.001', '0.6258856', '0.9367605', '0.4185741', '0.6288295', '0.9378924', '0.4191066', '0.1259'), ('0.005', '0.6303667', '0.9385542', '0.4182818', '0.6333321', '0.9397033', '0.4188247', '0.1181'), ('0.01', '0.6360583', '0.9408137', '0.4179604', '0.6390473', '0.9419852', '0.4185167', '0.1074'), ('0.015', '0.6418404', '0.9430985', '0.4176881', '0.6448493', '0.9442931', '0.4182585', '0.0958'), ('0.02', '0.6477022', '0.945414', '0.417466', '0.650727', '0.9466322', '0.4180513', '0.0832'), ('0.025', '0.6536325', '0.9477643', '0.4172954', '0.656669', '0.9490061', '0.4178965', '0.0697'), ('0.03', '0.6596198', '0.9501524', '0.4171781', '0.6626638', '0.951418', '0.4177959', '0.0553'), ('0.035', '0.6666', '0.9517232', '0.4172771', '0.6666', '0.9557925', '0.4173956', '0.0397'), ('0.04', '0.6666', '0.9597513', '0.4162565', '0.6666', '0.9639622', '0.4164029', '0.0203'), ('0.042', '0.6666', '0.9630322', '0.4158723', '0.6666', '0.9673066', '0.4160286', '0.0112'), ('0.043', '0.6666', '0.9646889', '0.4156852', '0.6666', '0.9689967', '0.4158461', '0.0064'), ('0.044', '0.6666', '0.966357', '0.4155012', '0.6666', '0.9706992', '0.4156666', '0.0014')]}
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
b,c=Q('.59413'),Q('.211')
assert 3*b>K1
elo=sum((-c/2)**j/factorial(j) for j in range(14))
Glo=c/2-1+elo
assert (3*b-K1)*c+Glo>Uhi(b)
# Cofactor removal and total shared deficit from 85f8ebc
d=Q('.001853')
lower=Q('.306')-c-2*logbd(Q('.5')/Q('.4996'))[1]-d/Q('.0509')
print('triple cap <.211, deep actual doubles >',float(lower))
assert lower>Q('.0569')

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
