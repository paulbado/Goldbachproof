from fractions import Fraction as Q
from math import factorial
from random import Random

def logb(x,n=70):
    assert x>0
    if x<1:
        l,h=logb(1/x,n); return -h,-l
    if x>2:
        l,h=logb(x/2,n); a,b=logb(Q(2),n); return l+a,h+b
    z=(x-1)/(x+1)
    p=2*sum((z**(2*j+1)/Q(2*j+1) for j in range(n)),Q(0))
    return p,p+2*z**(2*n+1)/(Q(2*n+1)*(1-z*z))

K0=Q(5,3);K1=Q('1.6687'); z=Q('.92');u=Q('.072');W=Q('.147');w0=Q('.0004');delta=Q('.001333');bb=Q('.31');C=Q('.2062');cSlope=Q('.209')/(3*Q('.5923')-K1); A=(3-K1)/24
H0=2*logb((Q('.5')-w0)/(Q('.5')-W))[1]
PD=1-Q('.025')*sum((logb(Q(40))[0]**j/factorial(j) for j in range(12)),Q(0))
Dbase=bb-C-2*logb(Q('.5')/(Q('.5')-w0))[1]-H0*PD-Q('.00001138688')-H0*Q(8192,10**9)

def F(a,b):
    A0=6-K0
    return 12/A0*logb((b/a)*(A0-3*a)/(A0-3*b))[0]

def dual(lam,Terms):
    return (delta+sum((max(Q(0),lam-h)**2/(4*c) for h,c in Terms),Q(0)))/lam

def means(a,T,n=1000):
    # The D integrand is decreasing, S increasing on relevant ranges.
    d0,d1=K0-W,K0-w0
    ds=(d1-d0)/n;dt=(T-a)/n
    dm=ds*sum(logb(T/(d0+i*ds-T),12)[1]/(d0+i*ds) for i in range(n))
    sm=dt*sum((1-logb(2*(K0-a-i*dt),12)[0])/(a+i*dt) for i in range(1,n+1))
    return dm,sm

# Integrals sum exact huge fractions if not rounded cellwise, so safe rational fixed-point enclosure.
def ceilq(x): return -((-x.numerator)//x.denominator)
def means2(a,T,n=1000):
    scale=10**13
    d0,d1=K0-W,K0-w0;ds=(d1-d0)/n;dt=(T-a)/n
    d=ds/Q(scale)*sum(ceilq(scale*logb(T/(d0+i*ds-T),12)[1]/(d0+i*ds)) for i in range(n))
    s=dt/Q(scale)*sum(ceilq(scale*(1-logb(2*(K0-a-i*dt),12)[0])/(a+i*dt)) for i in range(1,n+1))
    return d,s

for a,T,lam,goal,mean in [('.921','.996','.01723','.6006','.09860'),('.96','.995','.04354','.37677','.07453')]:
    a,T,lam,goal,mean=map(Q,(a,T,lam,goal,mean));g=min(W-u,T-z);h=a-z
    assert z<=a<T and K1-a<Q('.75') and K0-T>Q('.5')
    assert 0<lam<g and K0-u-z>lam and Q('.665')/lam>cSlope
    assert T+Q('.003675')<1 and K0-W>T+Q('.5') and K0-w0<2*T
    lower=Dbase+F(a,T)-dual(lam,[(h,A)])
    dm,sm=means2(a,T)
    print('joint grids',float(a),float(T),'base',float(Dbase),'ref singleton',float(F(a,T)),'loss',float(dual(lam,[(h,A)])),'lower',float(lower),'ordinary means',float(dm),float(sm),float(dm+sm),'ratio',float(lower/(dm+sm)))
    assert lower>goal and dm+sm<mean

# EXACT windows of b75b595c: D_T=.995, S=[.96,.999].
TD=Q('.995');a=Q('.96');TS=Q('.999');lam=Q('.03847');g=min(W-u,TD-z);h1=a-z;h2=TD-z
assert 0<lam<=min(g,h1) and 2*lam>h2 and K0-u-z>lam and Q('.665')/lam>cSlope
loss=(delta+(2*lam-h2)**2/(4*A))/lam
lower=Dbase+F(a,TS)-loss
print('EXACT old grid windows',float(lower),'loss',float(loss))
assert lower>Q('.4094')

for a,T,lam,goal,mean in [('.38035','.932','.02015','.0898','.01927'),('.375','.9213','.01622','.1239','.02360')]:
    a,T,lam,goal,mean=map(Q,(a,T,lam,goal,mean));h=T-z;g=z-K1+2*a;B=9*a/8
    assert 0<=h and 0<=g<=a and 4*a>K1-Q('.5')
    assert 2*T>K1 and T+2*a>K1 and K1-T-a<a
    assert lam<=min(a-u,z*a/K1) and K0-u-z>lam
    loss=dual(lam,[(h,A),(g,B)])
    lower=logb(Q('.5')/a)[0]-1+bb+F(T,Q(1))-loss
    ub=logb(1/T)[1]*logb(Q('.5')/a)[1]
    print('marked',float(a),float(T),'loss',float(loss),'lower',float(lower),'mean',float(ub),'ratio',float(lower/ub))
    assert lower>goal and ub<mean

# Exact finite extremal moment diagnostic: piecewise-constant density <=C on bins.
# No appeal to actual-prime measure for these tests: simply validate the deterministic bound.
rng=Random(20261231); nchecks=0
for _ in range(1000):
    cc=Q(rng.randint(1,30),rng.randint(1,30));N=rng.randint(1,60); h=Q(rng.randrange(10),100);step=Q(1,100)
    masses=[cc*step*Q(rng.randrange(101),100) for j in range(N)]
    m=sum(masses);mom=sum(v*(h+step*(j+Q(1,2))) for j,v in enumerate(masses))
    assert mom>=h*m+m*m/(2*cc)
    nchecks+=1
# Verify deterministic duplicate mark identity on random rational feasible rows.
a=Q('.375');g=z-K1+2*a; nrows=0
for _ in range(10000):
    K=K0+Q(rng.randrange(21),10000);t=Q(rng.randrange(5001,10001),10000);k=rng.randrange(1,5)
    marks=[Q(rng.randrange(3751,5001),10000) for __ in range(k)]
    if t+sum(marks)>K:continue
    assert k<=3
    if k>=2:
        assert z-t>=g*(k-1)+sum(r-a for r in marks)
        assert k>=Q(3,2)*(k-1)
    nrows+=1
print('diagnostics: moment densities',nchecks,'feasible mark rows',nrows)

# Actual prime-label regressions for overlap and uniqueness; small P cannot
# validate the limiting constants, and the 12-mark cut may be empty.
from math import isqrt

def primes(n):
    p=bytearray(b'\x01')*(n+1);p[:2]=b'\x00\x00'
    for j in range(2,isqrt(n)+1):
        if p[j]:p[j*j::j]=b'\x00'*((n-j*j)//j+1)
    return [i for i in range(2,n+1) if p[i]]
def fac(n,ps):
    ans=[]
    for p in ps:
        if p*p>n:break
        if n%p==0:
            ans.append(p)
            while n%p==0:n//=p
    if n>1:ans.append(n)
    return ans
def exponent_gt(x,p,e):return x**e.denominator>p**e.numerator
checks=overlap=uniq=0
for P in (1009,3001,10007):
    ps=primes(P); N0=int(P**(5/3))+1;N0+=N0%2
    while N0**3<P**5:N0+=2
    N1=int(P**1.6687);N1-=N1%2
    while N1**10000>P**16687:N1-=2
    for i in range(13):
        N=N0+2*((N1-N0)*i//26)
        xover=multiI=0
        for ell in ps[1:]:
            n=N-ell; factors=fac(n,ps)
            high=[q for q in factors if q*q>P and q<=P]
            marks=[q for q in factors if exponent_gt(q,P,Q('.375')) and q*q<=P]
            if len(high)>=2:
                multiI+=sum(exponent_gt(q,P,Q('.995')) and not exponent_gt(q,P,Q('.999')) for q in high)
            if len(high)==2 and exponent_gt(high[-1],P,Q('.995')) and not exponent_gt(high[-1],P,Q('.999')):
                xover+=1
                assert not exponent_gt(high[0],P,Q('.92'))
            if len(high)==1 and exponent_gt(high[0],P,Q('.9213')) and marks:
                assert len(marks)==1
                q=high[0];r=marks[0];d=n//(q*r)
                assert q*r*d==n and d<r and q*q>n
                uniq+=1
            checks+=1
        assert xover<=multiI
        overlap+=xover
print('actual prime rows',checks,'precut overlap rows',overlap,'unique marked rows',uniq)
