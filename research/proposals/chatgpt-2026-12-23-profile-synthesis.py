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
