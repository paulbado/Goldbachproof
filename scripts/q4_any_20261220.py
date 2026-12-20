"""Directed estimates for fixed b and for exactly three or four factors."""
from contextlib import redirect_stdout
from io import StringIO

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

with redirect_stdout(StringIO()):
    from full_range_transfer_20261220 import (
        Q, K0, L, PL, prefix, C, up, fmt, pieces, high
    )
    from residual_band_20261220 import logpair, counts

high=high.copy()
high[80]=counts([Q("12.5")])[Q("12.5"),True]

g=18000
n=14*g


def tables():
    old=[0]*g+[C]*(n+1-g)
    acc=[0]*(n+1)
    for j in range(2,14):
        new=[0]*(n+1)
        for i in range(j*g+1,n+1):
            r=i-g
            new[i]=new[i-1]+up(old[r],r-1)
            if j>=4:
                acc[i]+=new[i]
        old=new
    return acc


tails=tables()


def coarse(k,z,mark=Q(0),start=Q(1,2),end=Q(1),improved=False):
    score=width=Q(0)
    for left,right,alpha,slope in pieces(k,improved):
        left,right=max(start,left),min(end,right)
        if right<=left:
            continue
        width+=right-left
        a,b=(alpha-slope*left-mark)/z,(alpha-slope*right-mark)/z
        assert 1<b<a<=10
        if improved:
            assert not mark and b>3
        if mark:
            assert mark<=Q('.10') and mark*2<alpha-slope*right
        elif not improved:
            assert b>2
        score+=(prefix(L,PL,a)-prefix(L,PL,b))/slope
    assert width==end-start
    return score


def marked(k,z,m):
    steps=200
    assert z<m
    total=Q(0)
    worst=Q(10)
    for i in range(steps):
        l,r=z+(m-z)*i/steps,z+(m-z)*(i+1)/steps
        y=(1-l)/z
        G=coarse(k,z,r)-(k-Q(1,2))*(1+Q(tails[up(g*y.numerator,y.denominator)],C))/(1-r)
        worst=min(worst,G)
        total+=G*(r-l)/(r if G>=0 else l)
    cube=(k-Q(1,2))*logpair(m/z)[1]**3/6/(1-3*m)
    return worst,(total-cube)/2


for k,b,a,single,actual in [
    (K0,74,96,5250,2709),
    (K0,74,90,15300,2521),
    (Q('1.68'),74,92,3560,1799),
    (Q('1.70'),74,86,1000,742),
    (Q('1.72'),74,79,28,122),
    (K0,80,88,580,320),
    (K0,80,85,5300,278),
    (Q('1.68'),80,84,None,55)
]:
    z,m=Q(b,1000),Q(a,1000)
    worst,mass=marked(k,z,m)
    if single is not None:
        assert worst>Q(single,100000)
    assert mass>Q(actual,100000)
    D34=sum(high[b][3:5])/2-mass
    print("mark",k,z,m,"single",fmt(worst,False) if worst>0 else "N/A",
          "X34",fmt(mass,False),"D34",fmt(D34))
    if k==K0 and a in (96,88):
        assert D34<Q("1.804851" if b==74 else "1.636894")


for k,b,full,short in [
    (K0,74,999223,1173661),
    (K0,80,976660,1138191),
    (Q('1.68'),74,1023469,1197897),
    (Q('1.68'),80,1008275,1169778),
    (Q('1.8'),74,1273065,1447376),
    (Q('1.8'),80,1269026,1430243),
    (Q(2),74,1797909,1972147),
    (Q(2),80,1836970,1998053)
]:
    z=Q(b,1000)
    for start,end,cap in [(Q(1,2),Q(1),full),(Q(5,8),Q(1)-Q(1,10**5),short)]:
        ref=(end-start)*sum(high[b][2:5])
        I=coarse(k,z,start=start,end=end,improved=k==K0 or (k<=Q('1.68') and b==74))
        cost=(k-Q(1,2))*(1+sum(high[b][5:]))
        assert ref-I+cost<Q(cap,10**6)
        print("D4",k,b,start,fmt(ref-I+cost),"actual",fmt(I-cost,False))
