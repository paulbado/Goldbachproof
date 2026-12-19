"""Rational margins for cofactor selection. Only printing uses floats.

The exponent checks are algebraic. They do not verify the input theorems.
"""
from fractions import Fraction as F
from functools import lru_cache
import triple_charge_20261219 as triple

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

K0,K1,a,y = F(5,3),F('1.68'),F('.954'),F('.499')
assert F('2.401')*F('.681') < 2*F('.82')-F('.004')
assert F('.82')+(K1-1)/4 <= F('.99')
assert 1-13*K1/24-y/8 > F('.027')
assert 1-13*K0/24-(2-K0)/8 < F('.056')
assert 1-K0/2-F(1,16) < F('.105')
assert 2-K1-2*F('.105') >= F('.11')
assert F('.681')+2*F('.105') < 1

# Single block contributions (mass power, inverse value, length power).
def powers(hux,ms):
    return (hux+ms, 6*hux+2*ms, 2*hux+ms)
p = powers(F(1,24),F(3,8))
b = powers(F(1,6),0)
assert 2*p[0]+b[0]==1 and p[1:]==(1,F(11,24)) and b[1:]==(1,F(1,3))
q,r = powers(0,F(1,2)),powers(F(1,8),F(1,8))
assert q[0]+r[0]+F(1,4)==1 and q[1:]==(1,F(1,2)) and r[1:]==(1,F(3,8))
s = powers(F(1,4),F(1,4))
assert s==(F(1,2),2,F(3,4))

# The two endpoint lower bounds use precisely the unmodified signed
# first moment on C plus the remainder F0 from medium_charge_20261219.
triple.profiles['selection']=(a,36,18,4,7)
# Lower Riemann sum for F0, copied here to avoid running unrelated tests.
n,S=6000,triple.S
assert n*(K0-y)==7006 and n*(K0-1)==4000
total=sum(S*(j-i-1)**2*(4000-j)//(i*j*n**3)
          for i in range(3001,3504)
          for j in range(i+2,min(4000,7006-i)+1))
gain=F('1.32')*F(total,S)/(1-K0/2)
def lower(k,sigma):
    J=(k-a)*y-y*y/2
    return triple.first(k,'selection')-F('.000135')+gain-J/sigma
bounds={s:[lower(K0,s),lower(K1,s)] for s in [8,36]}
assert min(bounds[36])>F('.151')
assert min(bounds[8])>F('.1285')

T=60000
def idx(q):
    assert (q*T).denominator==1
    return int(q*T)
k0,k1,A,Y=map(idx,(K0,K1,a,y))
@lru_cache(None)
def gup(s):
    # Return an upper bound in units 1/S for g(s/T).
    u,v = (T,s-T) if 2*s>=3*T else (2*s-T,T)
    return triple.up(T*triple.log_bound(u,v,True),s)

def chord_min(k,h,sigma):
    b0,b1=bounds[sigma]
    return min(b0+(j-k0)*(b1-b0)/(k1-k0) for j in (k,k+h))

# Small x. Extend the upper integrals to zero. Enlarge K in the
# reciprocal level but decrease K in g, since K-x>1.5 here.
t=idx(F('.0671'))
step=6
assert t%step==0 and k0-t>3*T//2 and k1<2*A
hh=5
assert (k1-k0)%hh==0
tails=[]
matches={8:[],36:[]}
for k in range(k0,k1,hh):
    lim=F(4*T,2*T-k-hh)
    # s-a is bounded above at the right K and left x.
    raw=sum((k+hh-j-A)*gup(k-j-step) for j in range(0,t,step))
    upper=lim*F(raw*step,T*T*S)
    # Saving from the cap at the larger prime. For v>=a,
    # 1/[v(s-v)] >= 1/(s-a).
    credit=F(4*T,2*T-k)*(F(t,T)-F('.00001'))*(1-a)**2/(2*F(k+hh-A,T))
    saved_span=(F(k-A,T)*F(t,T)-F(t*t,2*T*T))/36
    tails.append(chord_min(k,hh,36)+saved_span-upper+credit)
    for sigma,cut in [(8,idx(F('.057'))),(36,idx(F('.066')))]:
        assert cut%step==0
        u=sum((cut-j)*gup(k-j-step) for j in range(0,cut,step))
        penalty=lim*F(step*u,T*T*S)
        matches[sigma].append((chord_min(k,hh,sigma)-penalty)/(2*F(k+hh-A-cut,T)))
print('minimum remaining G36 on large cofactors',float(min(tails)))
for sigma in (8,36):
    print('matching',sigma,float(min(matches[sigma])))
assert min(tails)>F('.00035')
assert min(matches[36])>F('.1099') and min(matches[8])>F('.0925')

# For x>=2-K the part with v<=K-1 has reciprocal mass
# log((K-1)/(1-x))/(K-x).  Bound its positive excess by interval sums.
# This estimates a selectable set of any shape, even at large x.
def cap_integral():
    maxv=F(0)
    err=F(0)
    for j in range(0,Y,step):
        l,r=F(j,T),F(j+step,T)
        lo,hi=K0-r,K1-l
        # For all x below .32 the entire box has the long-prime level.
        # The product (s-a)g(s) is maximized at s=1.5.
        base=F(2,1)/(1-K1/2)
        if r<=2-K1:
            v=base*(F(3,2)-a)*F(gup(3*T//2),S)
        else:
            assert hi<F(3,2)
            level=max(1-13*K1/24-r/8,min(1-K1/2-hi/16,F(3,2)-K1/2-r-hi/8))
            assert 0<level<1-K1/2
            # (s-a)/s increases. Both logarithms increase with K.
            v=(hi-a)/hi*(base*F(triple.log_bound(2*(k1-j)-T,T,True),S)
                +(2/level-base)*F(triple.log_bound(k1-T,T-j-step,True),S))
        maxv=max(maxv,v)
        err+=F(step,T)*max(0,v-F('3.45'))
    return maxv,err
constant,loss=cap_integral()
print('maximum density',float(constant),'excess over 3.45',float(loss))
print('mass lower at 36',float((F('.151')-loss)/F('3.45')))
assert constant<F('4.262') and loss<F('.01214')
assert (F('.151')-loss)/F('3.45')>F('.04024')

# Multiplicity and greedy deletion margins for the common shift.
assert F('.067')<F('.0671')
assert F('.067')+F('.432')+F('.5')<1-F('.0005')
assert F('.00035')/(2*F('.726'))>F('.00024')
assert F('.00024')/9>F('.000026')

assert (F('.151')-F('.01214'))/F('3.45')>F('.04024')
assert (F('.00035')-F('.0001')*F('.499'))/F('4.262') > F('.00007')
assert F('.00007')/9 > F('.000007')
