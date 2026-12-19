"""Exact margins for the planted-part model, without external libraries."""
from fractions import Fraction as Q
if not __debug__:
    raise RuntimeError("Run with assertions enabled")

a = Q(2671,2000)
b = Q(3,4)
m = 1-a/2
k = Q(5,3)
K = Q('1.68')
lo,hi = k-2*b,K-2*b
delta = Q('.001')
assert a*b > 1 and b < K-b < 1
assert k/lo == 10 and (k-b)/lo == Q('5.5')
f = (6-k-3*b)/6
D = max(1-b, f+max(0,(k-2*b)/18,(8*k-15*b)/246,
                   (15*b-7*k)/246,(2*b-k)/18))
assert D*Q('5.5') < 2
assert 2/(1-k/2)>10
def loglo(x):
    r = (x-1)/(x+1)
    return 2*sum(r**j/j for j in range(1,101,2))
pool = sum(loglo(Q(40,i))**i / [1,1,2,6][i] for i in (1,2,3))
assert pool>11
print('composite pool lower',float(pool),'largest density',float(k/lo))
# Medium and upper vertices in the full interval.
assert 1-a*(K/2-Q(1,2))-delta/lo-a*delta > Q('.53')
assert m*(1+(b-delta)/hi)>Q('1.7')
assert (m-a*delta)*(1+(b-delta)/hi)>Q("1.69")
assert (1+a/2)/lo+Q("5.5")*a+76*a<10**6
assert b/hi*loglo(2*(b-delta))/3 > Q('.55')
assert 1/lo*Q('1e-11')<Q('1e-5')
# Narrow interval, before the pair boundary.
w = (lo-delta)/2
h = loglo(1+w/b)
minweight = 1-a*hi
ratio = 2*b/hi
deg = h*ratio*minweight
half = (1-delta/lo)/2
gap = hi-2*b*w/(2*b+w)
massrate = half*(1-a*gap)
assert h>Q('.1') and minweight>Q('.75')
assert ratio>8 and deg>Q('.63') and massrate>Q('.428')
assert (massrate-Q('.42'))*h>Q('.00022')
assert (ratio-Q('2.28001'))*h*minweight/2>Q('.00008')+Q('.00006')/h
print('narrow harmonic mass, degree, T/h lower',float(h),float(deg),float(massrate))
kappa = Q("2.28001")
r = Q(1,5)
upper_log = 2*sum(r**j/j for j in range(1,18,2))+2*r**19/(19*(1-r*r))
excess = m*(1-kappa*hi/b)-kappa*(1-a*lo)*upper_log**2/2
print('excess on the full selector',float(excess))
assert excess > Q('.004')
