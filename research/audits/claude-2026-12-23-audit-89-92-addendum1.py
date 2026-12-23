from fractions import Fraction as F
from math import log
def log_hi(x):
    y=(x-1)/(x+1)
    return 2*sum(y**j/j for j in range(1,26,2))+2*y**27/(27*(1-y*y))
m=F(725,1000);K=F(5,3);a=(1+m)/2-F(1,10000)
assert 2*a<1+m and K<2*a
cuts=[0,501,535,547,557,580,725];ds=[None,3,3,4,4,5]
worst=0
for i,(r0,R0) in enumerate(zip(cuts,cuts[1:])):
    r,R=F(r0,1000),F(R0,1000);c=m-r;d=ds[i]
    if d is None: v,z=a,F(1,2)
    else:
        e=max(c/(2*d),((d+1)*c-(K-1))/(2*d))+F(1,10000)
        f=m-e;z=F(1,6)+f/2-F(1,2000);v=F(5,12)+3*f/4-F(1,2000);u=(5-K-2*v)/6-F(1,5000)
        assert e>c/(2*d) and 2*d*e>(d+1)*c-(K-1) and e>c+z+v-K and 0<e<c
        assert z+v<K and u+a>1 and 0<u<z<a<=v<1 and 6*u<5-K-2*v and 2*u+v<K
        assert v-u<f and K-1<f and v+z<1+f and K+2*z<2+f
        print(i,'d',d,'dc',float(d*c),'e',float(e),'c/2d',float(c/(2*d)))
    lam=lambda t:2+m-R-2*t-F(1,5000)
    w=max(v,min(F(1),F(3,5)*(lam(0)-F(5,9))))
    for t in (v,w): assert 0<lam(t)<F(1,2) and 2*t+2*lam(t)-m<2 and 2*t+lam(t)+R-m<2
    C=a+2*(v-a)/z+log_hi(lam(v)/lam(w))+6*log_hi(1+F(3,2)*(1-w))
    worst=max(worst,C);print(i,float(C))
print('worst',float(worst),'1-C/K',float(1-worst/K))
# path lemma: check cutoff logic symbolically on random params
import random
rng=random.Random(1)
for _ in range(100000):
    d=rng.randint(2,9);c=rng.random()*.3;e=max(c/(2*d),((d+1)*c-2/3)/(2*d))+1e-9
    if not e<c: continue
    for J in [rng.random()*(c-e)]:
        assert max(c/2, c+d*J-2/3) <= d*e+1e-12
print('path lemma ok')
