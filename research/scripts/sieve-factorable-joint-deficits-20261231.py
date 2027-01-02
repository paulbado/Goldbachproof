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


K0,K1,KM=Q(5,3),Q('1.6687'),Q('1.68')
u,z,small=Q('.072'),Q('.92'),Q('.0004')
b0,b1=Q('.308'),Q('.31')
D=Q('.001333')
def Mhi(u):
    return 2*u-2*(Q('0.5')-u)*logbd(Q('0.5')/(Q('0.5')-u))[0]
def Ghi(K,z):
    A=6-K
    return 12*(upper_log(z/A,z)+upper_log((1-3*z/A)/3,(A-3*z)/(A-3)))
def Delta(K,b):
    return z*(1-b)+(K-u)*b+Mhi(u)+Ghi(K,z)-(K-Q('0.5'))
print('Delta_0:',float(Delta(K0,b1)), 'Delta_b_min:',float(Delta(K0,b0)), 'Delta_Kmax:',float(Delta(K1,b1)))
assert Delta(K0,b1)<D
assert Delta(K0,b0)<0 and Delta(K1,b1)<0
# derivative upper bound for G_K, monotonic in b and K
assert K0-u-z>0
assert 12*(1-z)**2/(2*z*(3-KM)**2)<Q('.025')
assert b1-1+Q('.025')==Q('-.665')
# uniform Xi angular triple cap at endpoints with fixed a
from math import factorial
a,c0,c1=Q('.5923'),Q('.2062'),Q('.2090')
def exp_low(x):
    return sum((-x)**j/factorial(j) for j in range(14))
for K,c in [(K0,c0),(K1,c1)]:
    margin=(3*a-K)*c+c/2-1+exp_low(c/2)-Uhi(a)
    print('triple cap endpoint margin',float(margin))
    assert margin>0
slope=c1/(3*a-K1)
# joint lower exact double: minimize b-c(K)-Delta(K,b)/g at (K0,b1)
W,T=Q('.125'),Q('.975')
g=min(W-u,T-z)
assert 1-(K0-u-z)/g<0
assert Q('.665')/g-slope>0
lower=b1-c0-2*logbd(Q('.5')/(Q('.5')-small))[1]-D/g
print('new complementary exact doubles',float(lower))
assert lower>Q('.0770')
# reference dominant mark p>sqrt(v)
marked=2*logbd(Q('.499')/Q('.46'))[0]*logbd(Q(2))[0]-D/min(u-Q('.04'),Q('.96')-z)
print('dominant-mark multi',float(marked))
assert marked>Q('.0711')
# additional cohort constraints from same Delta; cannot sum separately.
def incidence_lower(K,l,h):
    A=6-K
    return 12/A*(logbd(h/l)[0]+logbd((A-3*l)/(A-3*h))[0])
for l,h,claim in map(lambda t:tuple(map(Q,t)),[
    ('.94','1','.4553'),('.95','1','.3928'),('.96','1','.3183'),
    ('.97','1','.2385'),('.98','1','.1556'),('.94','.98','.2775')]):
    val=incidence_lower(K0,l,h)-D/(l-z)
    print('singleton lower on',float(l),float(h),float(val))
    assert val>claim
assert D/z<Q('.001449')
assert D/(z-Q('.9'))==Q('.06665')
# Finite exact restatement of common budget identity. Use integer/rational
# exponents in random synthetically valid rows to avoid floating errors,
# with variable high counts including empty rows and repeated residual powers.
from random import Random
rng=Random(1753)
for _ in range(10000):
    j=rng.randrange(4)
    ts=[Q(rng.randrange(5001,10001),10000) for _ in range(j)]
    s=sum(ts,Q(0))
    if s>KM:continue
    K=KM
    w=K-s
    base=z*(j<=1)+(K-u)*(j>=2)
    alltop=sum(max(0,t-z) for t in ts)
    unused=max(0,u-w)*(j>=2)
    multi_top=alltop*(j>=2)
    single_below=(z-ts[0])*(j==1 and ts[0]<z) if j==1 else 0
    tail=max(0,w-u)*(j>=2)
    zero=z*(j==0)
    assert s==base+alltop+unused-multi_top-single_below-tail-zero
print('finite exact identity on synthetic admissible rows passed')
from math import isqrt
ncheck=0
for P in (101,503,1009,10007,100003):
    R=isqrt(P)
    for v in range(2,int(P**.729)+1):
        if v**1000>P**729:continue
        x=v;p=2;f=[]
        while p*p<=x:
            while x%p==0:f.append(p);x//=p
            p+=1
        if x>1:f.append(x)
        if max(f)>R:continue
        d=next(d for d in range(1,R+1) if v%d==0 and v//d<=R)
        assert v%d==0 and d*d<=P and (v//d)**2<=P
        ncheck+=1
print('finite smooth-cofactor split checks',ncheck)
