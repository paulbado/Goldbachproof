"""Reproducible exact rational constants for the polynomial local-majority transfer.
No finite arithmetic test is used as proof of the asymptotic statement.
"""
from fractions import Fraction as F

K = F(42,25)
s0 = F(597,400)
delta = F(1,3000)
u0 = F(9,16)
rho = F(9991,10000)     # interval length exponent
tau = F(39283,50000)    # .78566
theta = F(99909,100000) # .99909
eps = F(1,1000000)      # GM slack
mesh = F(1,1000000)
a,b,c = s0/2,(K-delta)/2,s0-u0
C = F(20000,1599)

gm_margin = rho-K+(F(13,15)-eps)*(tau-mesh)
denominator_margin = 2*(u0-mesh)-(K-(tau-mesh))
shorter_than_height_margin = rho-theta-mesh
assert gm_margin > 0 and denominator_margin > 0 and shorter_than_height_margin > 0
assert 2*mesh < delta/2
assert 2*tau < F(5,3)-delta
assert a<tau<b<c<theta<1

# For x>=1, log x = 2 sum_{j>=0} z^{2j+1}/(2j+1), z=(x-1)/(x+1).
# Omitted tail <=2 z^{2n+1}/((2n+1)(1-z^2)) for n retained terms.
def log_bracket(x,n=8):
    assert x>=1
    z = (x-1)/(x+1)
    w = z
    lo = F(0)
    for j in range(n):
        lo += 2*w/(2*j+1)
        w *= z*z
    return lo,lo+2*w/((2*n+1)*(1-z*z))

ROUND=10**15
def floorq(v): return (v.numerator*ROUND)//v.denominator
def ceilq(v): return -floorq(-v)

# Exactly monotonic ratio U(t)/L(t) on these three segments.
ratio1=lambda t:t/(s0-t)              # increasing
ratio2=lambda t:(K-delta-t)/(s0-t)    # increasing
ratio3=lambda t:(K-delta-t)/u0        # decreasing

def harmonic(lo,hi,ri,increasing,n=4000):
    step=(hi-lo)/n
    low=high=0
    for j in range(n):
        l=lo+j*step
        r=l+step
        xlo,xhi=(ri(l),ri(r)) if increasing else (ri(r),ri(l))
        loglo,_=log_bracket(xlo)
        _,loghi=log_bracket(xhi)
        # positivity allows separate interval bounds on 1/t
        low += floorq(step*loglo/r)
        high += ceilq(step*loghi/l)
    return F(low,ROUND),F(high,ROUND)

lo=harmonic(a,tau,ratio1,True)
mid1=harmonic(tau,b,ratio1,True)
mid2=harmonic(b,c,ratio2,True)
mid3=harmonic(c,theta,ratio3,False)
hi=harmonic(theta,F(1),ratio3,False)
mid=(sum(x[0] for x in [mid1,mid2,mid3]),sum(x[1] for x in [mid1,mid2,mid3]))
edge=C*(lo[1]+hi[1])
threshold=F(149,1000)-edge
good=1-mid[1]/threshold
assert threshold>0
assert good>F(5006,10000)
for name,value in [('GM margin',gm_margin),('qv uniqueness exponent margin',denominator_margin),('R/Y exponent margin',shorter_than_height_margin),('low lower',lo[0]),('low upper',lo[1]),('middle lower',mid[0]),('middle upper',mid[1]),('top lower',hi[0]),('top upper',hi[1]),('pointwise edge cap',edge),('middle threshold',threshold),('good fraction',good)]:
    print(f'{name}: {value} = {float(value):.12g}')

# Optional finite diagnostics on actual reflected arithmetic rows. They cannot
# establish the asymptotic, which has no finite effective cutoff here.
if __name__=='__main__':
    import math,bisect
    def primes(n):
        a=bytearray(b'\x01')*(n+1); a[:2]=b'\0\0'
        for p in range(2,math.isqrt(n)+1):
            if a[p]:a[p*p:n+1:p]=b'\0'*((n-p*p)//p+1)
        return [p for p in range(2,n+1) if a[p]]
    for P in [1009,3001,10007]:
        pp=primes(P); assert pp[-1]==P
        ellpr=pp[1:]; m=len(ellpr)
        Q=[q for q in pp if q**16>P**9]
        H=math.ceil(P**float(rho))
        nmin=math.ceil(P**(5/3)); nmax=math.floor(P**float(K))
        assert nmax-nmin>=H
        pairs=[]
        for j,q in enumerate(Q):
            for r in Q[j+1:]:
                d=q*r
                if d**400<=P**597 or d>nmax: continue
                t=math.log(r)/math.log(P)
                cat=0 if t<=float(tau) else 2 if t>float(theta) else 1
                pairs.append((d,cat))
        for X in [nmin,(nmin+nmax-H)//2,nmax-H+1]:
            end=X+H
            cnt=[[0,0,0] for _ in range(H)]
            for d,cat in pairs:
                for n in range(((X-P+d-1)//d)*d,end-3,d):
                    if n%2==0:continue
                    for ell in ellpr[bisect.bisect_left(ellpr,X-n):bisect.bisect_left(ellpr,end-n)]:
                        N=n+ell; lerr=math.log(N)-math.log(d)-math.log(P)/3000
                        if abs(lerr)<1e-11:
                            allowed=d**3000*P<=N**3000
                        else: allowed=lerr>0
                        if allowed:cnt[N-X][cat]+=1
            rows=[cnt[N-X] for N in range(X,end) if N%2==0]
            # High-pair uniqueness implies at most m incidences per row.
            assert all(sum(row)<=m for row in rows)
            g=sum(1000*sum(row)<149*m for row in rows)
            print(f'finite P={P} window={X}:{end} good={g}/{len(rows)} max={max(sum(row) for row in rows)}/{m} edge_max={max(row[0]+row[2] for row in rows)}/{m}')
