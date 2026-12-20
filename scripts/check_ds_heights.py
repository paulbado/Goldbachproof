"""Rational checks for the individual dilation estimates.

The full scan for uniqueness of the crossing uses check_crt_prefix.cpp.
Run this script normally, with assertions enabled. No external dependencies.
"""
from fractions import Fraction as F
from math import isqrt
from itertools import combinations_with_replacement, product
from math import lcm
import ds_certificate
import ds_initial

if not __debug__:
    raise RuntimeError("Assertions required")


def margins():
    q = F(".00009")
    w = F(".0004")
    assert F(".00050") - F("1.01") * w > q
    assert F(".00097") - F("1.034") * F("1.01") * w > q
    assert F(4, 9) * (1-w)**2 < F(".4441") < F(4, 9)
    assert F(9, 16) < (1-w)**2 < F(".9993")
    assert F(".9993") < (1-F(3,2)*F(".00023"))**2
    assert (F(".6685")-(F(".00562")-q)/F("1.034"))**2 < F(".44")
    assert F(1,4) < F(".44") < F(4,9)
    for b, kmax, e in ((ds_certificate.B, F(2), F(".813")),
                       (ds_initial.B, F("1.667"), F(".776"))):
        assert 2*b-1 == e and 1+e < 2
        for t, k in product([b, F(1)], [F(5, 3), kmax]):
            level = (5-k-2*t)/6
            assert level+t > 1 and 0 < level < t
            assert k-t-2*level >= F(2, 9)
            assert 2*(level+t-1)+(k-1)/2+level-t == 0
    print("Thresholds and terminal exponents verified")


def log_interval(n):
    # Use log((1+x)/(1-x)), with the geometric tail past degree 39.
    def series(x):
        assert 0 <= x <= F(1, 3)
        lo = 2*sum(x**j/j for j in range(1, 40, 2))
        return lo, lo + 2*x**41/(41*(1-x*x))
    e = n.bit_length()-1
    u = 2**e
    a, b = series(F(1, 3))
    c, d = series(F(n-u, n+u))
    return e*a+c, e*b+d


def finite():
    p, n, t = 4001, 2084940, 3251
    primes = [q for q in range(3,p+1,2)
              if all(q%r for r in range(3,isqrt(q)+1,2))]
    m = len(primes)
    cols = [q for q in primes if q>t]
    assert (m,len(cols)) == (550,93)
    assert n%2==0 and p**5<=n**3 and n<=p**2
    assert t in primes and t**250<=p**249
    assert all(n%q and len({x%q for x in primes})==m for q in cols)
    ll, lu = log_interval(p)
    assert F("8.294") < ll < lu < F("8.295")
    a = F(p,t)
    hl, hu = a*a/lu**12, a*a/ll**12
    assert 0 < hl < hu < 1 and a/ll**8 < 1
    # Recompute the prefix at this N and outward-round each term.
    scale = 10**18
    acc_lo = acc_hi = cl = cu = mass = 0
    for q in primes:
        if q*q<=p:
            continue
        l,u = log_interval(q)
        count = sum((n-r)%q==0 for r in primes)
        v = F(count*q-m,p*q)
        lo, hi = sorted([l*v*scale, u*v*scale])
        x, y = lo//1, -((-hi)//1)
        if q<=t:
            acc_lo += x
            acc_hi += y
            if q<t:
                assert acc_hi*lu < scale
            else:
                assert acc_lo*ll >= scale
                acc_lo = acc_hi = 0
            continue
        products = [i*j for i,j in product([x,y],[acc_lo,acc_hi])]
        cl += 2*min(products)
        cu += 2*max(products)
        acc_lo += x
        acc_hi += y
        mass += F(9*(isqrt(q*m)+1),p)
    cl,cu = F(cl,scale**2),F(cu,scale**2)
    assert F(74074,10**9) <= cl <= cu <= F(74076,10**9)
    err = hu**2*mass**2/2
    low, high = hl*cl-err, hu*cu+err
    print("P=4001 decimal display", float(hl), float(cl), float(low), float(high))
    assert F(104,10**17) < low <= high < F(108,10**17)


def independent_slabs(module):
    # Enumerate integral corners and all edges crossing a sum face of each
    # unit box, including the unit interval for total small mass.
    D, H = module.D, module.H
    def verify(lo,hi,params):
        lam,mu,wb,c=module.decode(params)
        M=lcm((lo*D).denominator,(hi*D).denominator)
        z0,z1=int(lo*D*M),int(hi*D*M)
        cnt=0
        opt=10**35
        for size in range(int(hi*D/H)+1):
            for cells in combinations_with_replacement(wb,size):
                t=sum(cells)*M
                if t>z1:
                    continue
                v0=4*sum(c.get((i,j),0) for k,i in enumerate(cells) for j in cells[k+1:])
                v0+=mu+sum(abs(wb[i][2]-wb[i][3]) for i in cells)
                for slab in range(max(0,(z0-t)//M-size-1),1+(z1-t)//M):
                    total=slab*M+t
                    def score(y):
                        s=y[0]+slab*M
                        ans=4*s*(lam*M+mu*s)-M*M*v0
                        for i,x in zip(cells,y[1:]):
                            w0,w1,b0,b1=wb[i]
                            ans+=4*M*((M-x)*w0+x*w1)-4*s*((M-x)*b0+x*b1)
                        return ans
                    for bits in product((0,M),repeat=size+1):
                        z=total+sum(bits)
                        if z0<=z<=z1:
                            opt=min(opt,score(bits))
                            cnt+=1
                        for edge in [z0,z1]:
                            if z<edge<z+M:
                                for i,x in enumerate(bits):
                                    if not x:
                                        opt=min(opt,score(bits[:i]+(edge-z,)+bits[i+1:]))
                                        cnt+=1
        lb=F(opt,4*M*M*module.SCALE)
        assert lb==module.cover(lo,hi,*module.decode(params))[1]
        return cnt
    ct=0
    for a,b,v in zip(module.EDGES,module.EDGES[1:],module.TABLES):
        ct+=verify(a,b,v)+verify(F(0),b-1,v)
    print(module.__name__,ct,"slab vertices checked with repetitions")


def reciprocal_exponents():
    # Affine checks. Write nu=1-kappa+sigma+x, 0<=x<=kappa-sigma,
    # 0<=mu<=kappa. The break in rho=max(0,kappa-x-mu)
    # is at mu=kappa-x. The endpoints listed below include all vertices.
    a = F(".082")
    assert 2*a+F(".001") < F(".166")
    assert -F(".168")+2*a <= -F(".004")
    assert a-F(1,3) <= -F(".004")
    assert -F(1,4)+3*a+F(".0005") <= -F(".001")
    assert a-F(1,12)-F(".0005") <= -F(".001")
    assert 6*a < F(1,2) and 4*a < F(1,3)
    for k in (F(0), F(1,12)):
        for sig in (F(0), k):
            for x in (F(0), k-sig):
                v = 1-k+sig+x
                for mu in (F(0),k-x,k):
                    rho = max(F(0), 1+sig-mu-v)
                    assert k+mu+rho <= 2*k <= F(1,6)
                    powers = [
                        3*sig+F(8,3)-3*v-2*rho,
                        sig+v-F(5,3),
                        sig-k-mu-2*rho,
                        5*sig/2-mu+k/2+1-5*v/4-2*rho,
                        3*sig/2-mu-k/2+3*v/4-F(5,6)-rho,
                    ]
                    assert max(powers) <= -k
    assert 2*(1-F(23,24)) == 1-F(11,12)
    print("Pointwise and local exponents verified")


if __name__=="__main__":
    reciprocal_exponents()
    margins()
    finite()
    independent_slabs(ds_certificate)
    independent_slabs(ds_initial)
