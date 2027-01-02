from fractions import Fraction as F
import math, random
def J(x,n=16): return sum(x**k/k for k in range(1,n+1))+x**(n+1)/((n+1)*(1-x))
def I(z,c,n=16): return sum(c**k*z**(k+1)/(k*(k+1)) for k in range(1,n+1))+c**(n+1)*z**(n+2)/((n+1)*(n+2)*(1-c*z))
def U(t):
    x=2*t-1
    # log(1+x) bounded above by odd partial alternating series;
    # log(1-x) bounded above by negative partial positive series.
    return 2*(t*sum((-1)**(k-1)*x**k/k for k in range(1,18))-(1-t)*sum(x**k/k for k in range(1,17)))
D=F('.04');u=F('.0668');bands=[(F(5,3),F('1.6673'),F('.1189')),(F('1.6673'),F('1.67'),F('.1184')),(F('1.67'),F('1.68'),F('.117'))]
mindiff=F(1);count=0
for a,b,sig in bands:
    for j in range(150):
        lo=a+(b-a)*j/150; hi=a+(b-a)*(j+1)/150
        t=F('.591')+F('.54')*(hi-F(5,3))
        z=F('.0577')+F('.34')*(hi-F(5,3))
        assert 3*t-hi>0 and z<F(1,2)
        bl=(lo-1+D-2/sig*I(D,1)-2*I(u,2)-F(1,2))/(lo-1+D-u)
        cu=(U(t)+2*I(z,2))/(3*t-hi+z)
        mindiff=min(mindiff,bl-cu);count+=1
        assert bl-cu>F('.03585'), (float(lo),float(bl-cu))
print('exact rational finite K cover',count,'minimum gap',float(mindiff))
for beta,frac,coef in [(F('.006'),F('.0117'),F('.000012')),(F('.0088'),F('.0003'),F('2e-10'))]:
    assert F('.03585')-2*J(2*beta)>frac
    assert 4*frac**3/F('.6932')**2>coef
    print('residual',float(beta),'fraction margin',float(F('.03585')-2*J(2*beta)), 'wedge lower coefficient',float(4*frac**3/F('.6932')**2))
# Synthetic finite hinge / log bounds, exact rational enumerations
rng=random.Random(20270102); tests=0
for _ in range(300):
    ts=[F(rng.randint(5001,6800),10000) for _ in range(3)]
    K=sum(ts)+F(rng.randint(0,500),10000)
    w=K-sum(ts)
    t=F('.595');z=F('.06')
    assert sum(max(F(0),t-x) for x in ts)>=3*t-K+w
    assert w>= z-max(F(0),z-w)
    tests+=1
print('finite hinge regressions',tests)
