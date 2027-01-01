from fractions import Fraction as F
from math import ceil
K0,K1=F(5,3),F(42,25)
e=F(1,10**6); H=K1-1+e
# (r, vmin, rho, low cutoff, cofactor saving)
for r,v,rho,tau,beta,kappa,delta0 in [
    (80,F(1,100),F(1,1000),F(1,2000),F(2,10**29),F(1,10**36),F(1,10**30)),
    (8192,F(1,6000),F(1,10000),F(1,20000),
     F(1,20000)/(2*8192*2**8190),
     F(1,20000)/(2*8192*2**8190*10**8),
     F(1,20000)/(20*8192*2**8190))
]:
    alpha=F(1,2**(r-2))
    assert tau<rho<v and H/r<v-kappa
    assert alpha*(v-kappa-H/r)>beta
    assert tau*alpha/r>beta
    # Near zero count, far L2 expense including conductor and source epsilon
    near=F(12,5)*H*delta0+2*kappa+H*kappa
    far=(2*F(8165,10000)-F(12,5)*H)*delta0-2*kappa-H*kappa
    assert near+2*kappa<beta
    assert far/2>3*kappa
    assert (1-F(99998,100000)-e)/2>kappa
    # balanced u<H,t<.8165, all nonnegative D <= kappa
    assert H+4*F(8165,10000)-4+4*e+4*kappa+3*beta/10 < -F(53,1000)
    assert 2*H-3*F(1,2)+3*beta/10 < -F(53,1000)
    print('r',r,'exact margins checked')

