from fractions import Fraction as F
from math import prod
from itertools import product
def J(u,n=16):
    return sum(u**k/k for k in range(1,n+1))+u**(n+1)/((n+1)*(1-u))
h=F(63,100); beta=F(1,500); sigma=F(1,500); gamma=F(45,10**6); kap=F(2,10**6); eta=F(1,100)
M=F(197,300)+F(51,50)*(h-F(1,2))-2*J(2*h-1)-F(500,29)*J(beta)-F(84,25)*J(2*(beta+sigma))-F(42,25)*(gamma/sigma+kap/(2*gamma)+eta)
assert M>F(33,1000);assert M/(2*h/(1-h))>F(9,1000);assert F(2,3)*eta*F(51,50)>F(6,1000)
assert F(3,1000)*kap/(4*420)>F(3,10**12)
print('exact margin',float(M),'q-floor',float(M/(2*h/(1-h))),'peel loss',float(kap/(2*gamma)))
checks=0
for T in range(2,16):
    for pool in product([3,5,7,11,13,17],repeat=4):
        factors=sorted(pool,reverse=True);d=1;count=0
        for r in factors:
            d*=r;count+=1
            if d>T:break
        if d<=T:continue
        assert d<=T*T or count==1
        checks+=1
print('canonical crossing diagnostics',checks)
