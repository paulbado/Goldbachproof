from fractions import Fraction as F
from itertools import product
assert __debug__
K0,K1=F(5,3),F(168,100)
X=F(1,10**6)
mid_lo,theta,end=F(82,100),F(9045,10000),F(98,100)
def middle(t):return F(1,1000)+F(28,1000)*(t-mid_lo)
def pure(K,t):return F(8,1000)+F(3,100)*(K1-K)-F(375,1000)*(1-t)
def base(K,t):return 1-K/6-t/2
def top(t):return F(34,10000)+(t-F(91,100))/20
def old(K,t):return (5-K-2*t)/6
def log(x,n=31):
    y=x-1
    assert 0<=y<1 and n%2==1
    return sum((-1)**(i+1)*y**i/i for i in range(1,n+1))
for r in [2,3]:
    vals=[]
    for K,t,eps in product((K0,K1), (end,F(1)) if r==2 else (mid_lo,theta), (0,10*X)):
        xi=eps/10
        d=pure(K,t) if r==2 else middle(t)
        L=base(K,t)+d
        s=0 if r==2 else 1-t-eps
        loss=1-t-s
        rho=L-s
        u=rho+L+t-1+xi
        j=K+u-2*t
        G=6*d+30*X+(2*loss if r==2 else 0)
        vals += [K-2*rho-s-t-F(1,5),j-G,
                 u-rho-2**r*G,(r+1)*u-K+t-(4*2**r-2)*G,
                 K-t-(r-1)*u-2*G]
        if r==3:vals.append(u-s-2*G)
        assert L+xi+3*t/4+(j-G+loss)/4<=1-5*X/4
    print('shift count, min slack',r,float(min(vals)))
    assert min(vals)>F(5,1000)
for K in [K0,K1]:
    q=lambda t:base(K,t)+pure(K,t)
    cost=6*log(old(K,F(91,100))/old(K,end))+16*log(q(end)/q(1))
    print('Selberg path net',float(K-F(91,100)-cost))
    assert K-F(91,100)-cost>F(17,10000)
fac=2*log(F(9,8))+4*log(base(K0,F(5,9))/base(K0,F(68,100)))
for l,u,d in [(680,700,3650),(700,720,3200),(720,740,2750),(740,760,2300),(760,780,1850),(780,800,1380),(800,820,1150)]:
    fac+=4*log((base(K0,F(l,1000))+d*X)/(base(K0,F(u,1000))+d*X))
fac+=F(250,59)*log((base(K0,mid_lo)+middle(mid_lo))/(base(K0,theta)+middle(theta)))
fac+=F(40,9)*log((base(K0,theta)+top(theta))/(base(K0,1)+top(1)))
print('combined upper',float(fac))
assert fac<F(298092,100000)
def fa(t):return (14-K0-10*t)/14
c=F(20,27)-F(14,3)*2750*X
assert F(72,100)<c<F(74,100) and fa(c)==base(K0,c)+2750*X
def partial(t):
    total=F(14,5)*log(fa(F(1,2))/fa(c),61)
    for lo,hi,d in [(c,F(74,100),2750),(F(74,100),F(76,100),2300),(F(76,100),F(78,100),1850),(F(78,100),F(8,10),1380),(F(8,10),mid_lo,1150)]:
        if t<=lo:break
        total+=4*log((base(K0,lo)+d*X)/(base(K0,min(t,hi))+d*X))
    return total
full=partial(mid_lo)+F(250,59)*log((base(K0,mid_lo)+middle(mid_lo))/(base(K0,theta)+middle(theta)))+F(40,9)*log((base(K0,theta)+top(theta))/(base(K0,1)+top(1)))
print('combined with FA',float(full))
for t in [F(75,100),F(75001,100000),F(75002,100000),F(75003,100000)]:print(float(t),float(F(7,6)-partial(t)))
v=F(75002,100000)
assert full<F(292763,100000)
assert F(7,6)-partial(v)>21*X
assert base(K1,v)>F(34,100)
assert (v-F(1,2))*2/(6*F(34,100)**2)<F(73,100)
for K in (K1,F(2)):
    gap=K-F(1,2)-F(14,5)*log((9-K)/(14-K-10*v),61)
    print('FA endpoint gap',float(gap))
    assert gap>F(9,1000)
# Lower bound on the cost of the earlier FA+F envelope at 3/4.
def lowlog(x):
    return log(x,61)-(x-1)**62/62
t0=F(20,27)
excess=F(14,5)*lowlog(fa(F(1,2))/fa(t0))+4*lowlog(base(K0,t0)/base(K0,F(3,4)))-F(7,6)
assert excess>484*X
print('old envelope excess',float(excess))
assert 21*X-2*(X/10)/F(39,1000)-10*X*(1-v)>2*6*X

# Optional search over actual rows. All membership decisions use integers.
def rows():
    from math import log as ln
    from bisect import bisect_right
    n=1024**2
    lpf=[0]*(n+1)
    primes=[]
    for i in range(2,n+1):
        if not lpf[i]:
            if i%2: primes.append(i)
            for j in range(i,n+1,i): lpf[j]=i
    tested=bad=zero=0
    least=(2,)
    for P in primes[:bisect_right(primes,1024)]:
        labels=primes[:bisect_right(primes,P)]
        cut=round(P**.75002)
        threshold=P**37501
        while (cut-1)**50000>threshold: cut-=1
        while cut**50000<=threshold: cut+=1
        lo=round(P**(5/3))-2
        hi=round(P**1.68)+2
        a,b=P**5,P**42
        assert lo**3<a and hi**25>b and hi<=n
        for N in range(lo+(lo%2),hi+1,2):
            if N**3<a or N**25>b: continue
            tested+=1
            factors=[lpf[N-ell] for ell in labels]
            z=sum(f>=cut for f in factors)
            zero+=int(z==0)
            bad+=int(max(factors)<=P)
            least=min(least,(z*ln(P)/P,P,N,z))
    print('tested, zero, bad, smallest normalized count',tested,zero,bad,least)
    assert (tested,zero,bad)==(273316,0,0)
    assert least[1:]==(11,56,3)

if __name__=='__main__':
    import sys
    if '--rows' in sys.argv: rows()
