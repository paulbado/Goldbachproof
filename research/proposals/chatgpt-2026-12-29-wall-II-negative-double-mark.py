"""Exact rational lower certificate for the signed high-band refund.
Only Fraction arithmetic in certified inequalities; display floats are informational.
"""
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict
from math import gcd
S=10**12
K=F(1667,1000);c=F(5,6)
tbase=F(667,1000);t1=(25+K)/28
def A(t):return (5-K-2*t)/6
def r(t):return (1-t)/A(t)
def down(x):return x.numerator*S//x.denominator
def up(x):return -down(-x)
@lru_cache(maxsize=100000)
def logs(x):
    assert x>0
    if x<1:
        a,b=logs(1/x);return -b,-a
    if x==1:return F(0),F(0)
    if x>2:
        a,b=logs(x/2);d,e=logs(F(2))
        return F(down(a+d),S),F(up(b+e),S)
    y=(x-1)/(x+1);p=y;v=F(0)
    for j in range(14):
        v+=2*p/(2*j+1);p*=y*y
    error=2*p/(29*(1-y*y))
    return F(down(v),S),F(up(v+error),S)
def refund_log_lower(x):
    # x>=1, positive atanh series truncated after 3 terms.
    assert x>=1
    y=(x-1)/(x+1)
    return F(down(2*(y+y**3/3+y**5/5)),S)
def refund(d,l,h):
    if h<=l:return F(0)
    assert 0<l<h<d
    x=(d-c*h)*(d-l)/((d-h)*(d-c*l))
    return refund_log_lower(x)/d
def cap_refund(dlo,dhi,l,h,n=8):
    # On y>=d/4 the integrand 1/(y(d-y))-1/(3y^2)
    # is >=0. Use fixed d_hi and elementary monotone rectangles.
    if h<=l:return F(0)
    assert l>=dhi/4 and h<=6*dlo/23 and h<dhi
    step=(h-l)/n
    value=F(0)
    for i in range(n):
        a=l+i*step;b=a+step
        # numerator 4y-d increasing, denominator 3y^2(d-y)
        # <=3b^2(d_hi-a). Both positive.
        value+=step*(4*a-dhi)/(3*b*b*(dhi-a))
    return value
def neg(d,u):
    if d>=2*u:return F(0)
    assert d>u
    return logs(d/u-1)[0]/d
def certify(dt=F(1,2000),du=F(1,2000)):
    T=F(964,1000);U=F(44,100)
    total=defaultdict(int);counts=defaultdict(int)
    # Split *exactly* at prior t1 so extension cannot be counted
    # from the formerly covered strip.
    ta=[tbase]
    while ta[-1]<T:
        a=ta[-1];ta.append(min(T,a+dt,t1) if a<t1 else min(T,a+dt))
    for a,b in zip(ta,ta[1:]):
        ra,rb=r(a),r(b)
        assert ra>=rb>0
        for j in range(int((U-F(1,5))/du)):
            u=F(1,5)+j*du;v=u+du
            # Choose one disjoint case. On boundaries ignore the cell.
            if v<rb:
                mode="product"
                d_hi=1-c*u;d_lo=1-c*v
                h=min(u,rb-v)
                # v+x<r(t) sufficient for product fixed mark
            elif u>ra:
                mode="swap"
                d_hi=1-u;d_lo=1-v
                h=min(u,rb) # r-mark eligible; p-mark not eligible
            else:continue
            if d_lo<=v:continue
            l=6*d_hi/23
            # Full bound for the refund integral on [l,h] via (d_hi).
            R=refund(d_hi,l,h)
            # Also cap region: restrict to y>=d_hi/4,
            # y<=6*d_lo/23, and to the same eligibility.
            C=cap_refund(d_lo,d_hi,d_hi/4,min(h,6*d_lo/23))
            if R+C<=0:continue
            payment=neg(d_lo,v)
            gain=max(F(0),R+C+payment)
            # d_lo,u_hi monotonic checks ensure negative term lower.
            if gain<=0:continue
            add=down(2*(b-a)*(v-u)*gain/(A(a)*v))
            total[mode]+=add
            chunks= "extension" if a>=t1 else "old-strip"
            total[chunks]+=add
            if payment<0:total["negative-endpoint-debit"]+=add
            if d_hi<=2*u:total["strict-zero-direct"]+=add
            counts[mode]+=1
            if a>=t1:counts["extension"]+=1
            if payment<0:counts["negative-endpoint-debit"]+=1
            if d_hi<=2*u:counts["strict-zero-direct"]+=1
    print("lower units 1e-12:",dict(total),flush=True)
    print("positive cells:",dict(counts),flush=True)
    assert total["product"]+total["swap"]==total["extension"]+total["old-strip"]
    return total
def finite_test():
    # Exact Buchstab and product-mark substitution, including repeats.
    primes=(3,5,7,11,13,17,19,23)
    count=0;repeats=0
    for q in (29,31,37):
      for N in range(402,612,2):
       for p in (5,7,11,13):
        for lo in (3,5,7):
         if lo>=p:continue
         left=[m for m in range(1,400//p+1,2) if (p*m-N)%q==0 and all(m%r for r in primes if r<lo)]
         target=[m for m in left if all(m%r for r in primes if r<p)]
         removed=[]
         for r0 in primes:
          if lo<=r0<p:
           for k in range(1,400//(p*r0)+1,2):
            if (p*r0*k-N)%q==0 and all(k%r for r in primes if r<r0):
             removed.append(r0*k)
             if k%r0==0:repeats+=1
         assert sorted(target+removed)==left
         count+=1
    print("Buchstab/product-mark exact identities:",count,"with repeated inner prime:",repeats,flush=True)
if __name__=='__main__':
    finite_test()
    total=certify()
    gain=total["product"]+total["swap"]
    assert gain==35_498_866_161
    assert total["extension"]==63_624_543
    assert total["negative-endpoint-debit"]==2_851_851_974
    assert total["strict-zero-direct"]>2_000_000_000
    # Concrete local example beyond the parent eligibility end t1.
    t=F(956,1000);u=F(8,25);v=A(t)*u;D=A(t)-v
    assert t>t1 and v>1-t and D>2*v
    assert 2*refund(D,6*D/23,min(v,1-t))>F(448,10000)
    print("gain",gain/S,flush=True)
    # parent conservative combined bounds; subtract this independent extra gain
    tc=(1+K)/4
    base=2*logs(F(1,2)/(1-tc))[1]+6*logs((5-K-2*tc)/(3-K))[1]
    hi=F(83124956682,S)
    lo=F(40155380104,S);lomr=F(101408584348,S)
    a=base-hi-lo-F(gain,S);b=base-hi-lomr-F(gain,S)
    assert a<F(30855,10000) and b<F(30242,10000)
    print("new budgets A,B:",float(a),float(b))
