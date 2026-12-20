"""Directed checks for two small changes to the translated divisor model."""
from collections import Counter

from conditional_marginals_20261219 import (
    F, n, S, area, digits, hist, tangent, used, up,
)

if not __debug__:
    raise RuntimeError("Enable assertions")

# For each t cell the existing level is D/90. On the first tenth
# of cells 7 and 13 replace the record by a new one at (D+1)/90.
# Entries are x, y, l, mass times 10^8. No optimization package is used.
replacement = {
    7: """
    1 33 1 2391914  2 32 1 2424109  3 30 2 2459842
    3 31 2 2424088  3 32 2 2391895  3 33 2 2363024
    4 29 2 2499439  5 29 1 2543233  5 30 1 2499468
    5 31 1 2459867  6 27 2 2591498  6 28 1 2591537
    6 28 2 2543199  7 26 2 2644767  7 27 1 2644813
    8 25 2 2703513  8 26 1 2703566  9 24 2 2768325
    9 25 1 2768387  10 23 2 2839894  10 24 1 2839968
    11 22 2 2919038  11 23 1 2919126  12 21 2 3006722
    12 22 1 3006828  13 20 2 3104105  13 21 1 3104232
    14 19 2 3212574  14 20 1 3212729  15 18 2 3333814
    15 19 1 3334005  16 17 2 3469886  16 18 1 3470124
    17 17 1 1811819
    """,
    13: """
    1 24 1 2839968  2 23 1 2919126  3 21 2 3006722
    3 22 2 2919038  3 23 2 2839894  3 24 2 2768325
    4 20 2 3104105  4 21 1 3104232  4 22 1 3006828
    5 19 2 3212574  5 20 1 3212729  6 18 2 3333814
    6 19 1 3334005  7 17 2 3469886  7 18 1 3470124
    8 16 2 3623339  8 17 1 3623638  9 15 2 3797355
    9 16 1 3797736  10 14 2 3995967  10 15 1 3996461
    11 13 2 4224353  11 14 1 4225005  12 12 2 2244639
    12 13 1 4490155
    """,
}

K=F(5,3)
Dlist=[]
for j in range(15):
    t=F(15+j,30)
    f=(6-K-3*t)/6
    old=max(1-t,f,f+(2*t-K)/18,f+(15*t-7*K)/246,f+(8*K-15*t)/246,
            f+min((K-2*t)/18,(t-K/3)/4),
            f+min((K-2*t)/18,(2*K/3-t)/22,(K-1)/24))
    Dlist.append(up(n*old.numerator,old.denominator))

assert Dlist==[45,44,42,41,39,37,35,33,32,30,28,27,26,24,23]
cuts=[F(1,3), F(5,13), F(25,52), F(1,2), F(27,52), F(3,5)]
gains=[(2,-3,66),(20,-39,390),(8,-15,246),(-7,15,246),(-19,39,390)]


def required(t):
    base=(6-K-3*t)/6
    if t<F(2,3):
        return base
    for right,(a,b,c) in zip(cuts[1:],gains):
        if t<=right*K:
            return base+(a*K+b*t)/c
    raise AssertionError


for j in range(15):
    t=F(15+j,30)
    assert required(t)<=F(Dlist[j]+int(j in replacement),n)
    if j in replacement:
        assert required(t+F(1,300))<=F(Dlist[j],n)

extra=Counter()
for j,record in replacement.items():
    D=Dlist[j]+1
    capacity=digits(n-D,D)
    for x in range(D,n//3+1):
        for y in range(x,(n-x)//2+1):
            for l in (1,2):
                z=n-x-y-l
                if z>=y:
                    capacity+=area(x,y,z)
    proj=Counter()
    nums=list(map(int,record.split()))
    assert len(nums)%4==0
    for i in range(0,len(nums),4):
        x,y,l,m=nums[i:i+4]
        z=n-x-y-l
        assert 1<=x<=y<=z and y<D and l in (1,2) and x+y+l-1>=D and m>0
        mass=F(m,10**8)
        extra[x,y,z]+=mass/10
        for b in (x,y,z):
            if b<D:
                proj[b,l]+=2*n*mass
        capacity+=(2 if z<D else 1)*mass
    for b in range(1,D):
        for l in (1,2):
            assert proj[b,l]<=tangent(b,l)
    margin=1+capacity-F(hist[j][1],S)
    print("Cell",j,"strict lower capacity surplus",float(margin))
    assert margin>F(1,100)
for xyz,mass in extra.items():
    assert mass+used[xyz]<=20*area(*xyz)

bound=sum(F(hist[j][0]-S,30*S) for j in range(5,15))-F(hist[14][0]-S,10**5*S)
assert bound>F("0.50666")
print("Prime excess lower bound",bound)
