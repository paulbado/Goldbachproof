from fractions import Fraction as F
def log_bounds(x):
    r=(x-1)/(x+1)
    l=2*sum((r**(2*j+1)/(2*j+1) for j in range(16)), F(0))
    return l,l+2*r**33/(33*(1-r*r))
K,a,b,c=F(1667,1000),F(667,1000),F(95,100),F(5,6)
wt=6*log_bounds((5-K-2*a)/(5-K-2*b))[0]
step=F(1,128); s=F(0)
for i in range(1,33):
    w=5+i*step; y,x=w-c,w-1
    s+=step*(log_bounds(y-1)[0]/y-log_bounds(x-1)[1]/x)
print(float(wt*s), wt*s>F(687,1000000))
import math
# sanity of log bounds
for x in [F(3),F(41,12),F(2)]:
    l,u=log_bounds(x); print(float(l)<=math.log(x)<=float(u))
print(float(F(3085441725,10**9)-F(687,10**6)), float(F(3024188521,10**9)-F(687,10**6)))
