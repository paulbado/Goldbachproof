from fractions import Fraction as F
from itertools import product
from random import Random
def pos(x): return max(0,x)
def cost(D,u,t,z,i,j,k): return pos(D-i*u-j*t-k*z)
def mixed(D,u,t,z): return (pos(D-t)+pos(D-u-z))/2
def check(D,u,t,z):
    assert 0<=z<=t and 0<=u<=t and D>=0
    assert mixed(D,u,t,z)==max(0,(D-t)/2,(D-u-z)/2,D-(u+t+z)/2)
    for i,j,k in product(range(5),repeat=3):
        c=cost(D,u,t,z,i,j,k)
        assert c>=D-i*u-j*t-k*z
        assert c>=D*(1-j)-i*u-k*z
        if t<=D<=2*t:assert c>=(D-t)*(2-i-j-k)
        if z<=u<=t<=D<=u+z:
            assert c>=2*(D-u)-(D-u)*(i+k)+(2*u-t-D)*j
    if z<=u<=t<=D<=u+z:
        for gamma in [F(0),F(1,7),F(3,5),F(1)]:
            L=2*(D-u)-(D-u)*(1-gamma/2)+(2*u-t-D)/2
            U=(cost(D,u,t,z,0,1,0)+(1-gamma)*cost(D,u,t,z,1,0,1)+gamma*cost(D,u,t,z,1,0,0))/2
            assert L==U==(D-t)/2+gamma*(D-u)/2
rng=Random(314)
for _ in range(350):
    t=F(rng.randint(1,100),100)
    u=t*rng.randint(0,100)/100;z=t*rng.randint(0,100)/100;D=t*rng.randint(0,350)/100
    check(D,u,t,z)
for K,u,t,a in product([F(5,3),F('1.68')],[F('.641'),F('.645')],[F('.651'),F('.655')],[F('.10'),F('.14')]):
    h=K-1;s=u+t;z=K-s;D=h+2*a
    assert F('1.291')<=s<=F('1.414')
    assert z<=u<=t<=D<=u+z
    assert (h-t)/2>=F(7,1200)
    need=h-s/2+a
    assert need>=F(7,60)
    g1=(3*z-h-a)/6; g_high=(z-a)/4
    assert g1<=F('.065') and g_high<=F('.072') and z-a-h/2<0
    g=max(F(0),g1,g_high)
    assert g<need and (h-t)/2<=need-g
    check(D,u,t,z)
print("350 rational parameter samples; 16 rectangle corners: monomial dual and attainment verified")
print("Gap >=",F(7,1200),"; C sup requires g >",F(7,60))
