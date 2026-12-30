"""PR 139: cross-pair score. Run with Python 3 beside the two previous certificates."""
if not __debug__:
    raise RuntimeError("assertions required")
from math import comb
from fractions import Fraction as Q
from chatgpt_dhr_joint_band_certificate import S,fl,Fh,up
from chatgpt_semiprime_switch_certificate import G,cap,threshold,extra,C,pop
tau=threshold
assert cap==Q(4,19) and tau==Q(52,19)
kmax=Q(17,100)
pen=Q(41,10000)
assert 3*kmax<=cap+Q(6,19)
assert 3*cap/2<=cap+Q(5,19)
assert 4*kmax<=cap+Q(10,19)
assert 2*kmax<=cap+Q(5,19)
assert 4*kmax<=Q(13,19)
assert 4*kmax<=1
assert kmax<Q(5,19) and cap<Q(5,19)
assert 3*kmax<Q(15,19) and 4*kmax<Q(17,19)
# For n>=5 use a convex combination of the two bounds on the kernel.
for n in range(5,37):
    for i in range(1,n//2+1):
        j=n-i
        a=Q(2,j)
        assert 0<=a<=1
        bound=min(8-n+i*j*kmax, tau-Q(13*n,19)+i*j*((1-a)*kmax+a*cap/4)+Q(j-i,19))
        assert bound-pen*comb(n,3)<=cap
# t is in (i/T,(i+1)/T]. Lower and upper logarithmic bin masses
# are enclosed by 1/(i+1) and 1/i respectively.
T=4500
a,b=T//18,T*14//100
assert a*18==T and 100*b==14*T
D=38*T
# delta=.49999. 18*delta*10000 has floor 89998.
def level(k):
    return 89998-40*k
assert level(3*b)>10000
pair=0
# Kernel denominator 2D, d_i=(.12-(i+1)/T)/.38.
for i in range(a,b):
    d=12*T-100*(i+1)
    for j in range(a,b):
        e=12*T-100*(j+1)
        num=min(2*D*17//100,8*T+2*d,8*T+2*e,4*T+d+e)
        assert num>=0
        pair+=num*fl[level(i+j+2)]//(2*D*(i+1)*(j+1))
# Triple upper bound via integer convolution of upward-rounded bin masses.
weights=[up(S,i) for i in range(a,b)]
def convolve(f,g):
    out=[0]*(len(f)+len(g)-1)
    for i,x in enumerate(f):
        for j,y in enumerate(g):
            out[i+j]+=x*y
    return out
cube=convolve(convolve(weights,weights),weights)
triple=Q(8,6*S**4)*sum(w*Fh[level(3*a+3+j)] for j,w in enumerate(cube))
net=G+Q(pair,S)-pen*triple-cap*pop-2*C*extra
print("pair lower, triple upper, excess, net, count ratio",float(Q(pair,S)),float(triple),float(2*C*extra),float(net),float(net/(tau-cap)))
assert net>(tau-cap)*Q(103,10000)
assert Q(pair,S)>Q(84259,10**6) and triple<Q(2106,1000)
assert net>Q(2618,100000)
assert net>(1-cap)*Q(33,1000)
# If the triple correction is deleted, this limiting profile violates
# the deterministic majorization even with distinct exponents.
def K(t,u):
    d=(Q(12,100)-t)/Q(38,100)
    e=(Q(12,100)-u)/Q(38,100)
    return min(kmax,cap/2+d,cap/2+e,cap/4+(d+e)/2)
left=[Q(1,17)+Q(i,100000) for i in range(-8,9)]
# Distinct, nonzero offsets summing to zero.
right=[Q(1,17)+Q(i,2000000) for i in [*range(-10,-2),*range(1,9),16]]
assert len(left)==len(right)==17 and sum(left)==sum(right)==1
assert len(set(left+right))==34 and min(left+right)>Q(1,18)
uncorrected=8-34+sum(K(t,u) for t in left for u in right)
assert uncorrected==Q(2313,100) and uncorrected-pen*comb(34,3)<cap

# Independent rational test on synthetic pairs of exponent lists. The
# integer points have denominator 1800 and exact side sum 1.
from random import Random
rng=Random(1820)
def profile(k):
    cuts=sorted(rng.sample(range(1,1800-99*k),k-1))
    return [b-a+99 for a,b in zip([0]+cuts,cuts+[1800-99*k])]
def test_profiles():
    for k in range(1,18):
        for l in range(1,18):
            for _ in range(80):
                f,g=profile(k),profile(l)
                assert sum(f)==sum(g)==1800 and min(f+g)>=100
                small_f=[v for v in f if v<=252]
                small_g=[v for v in g if v<=252]
                n=len(small_f)+len(small_g)
                # Scale K and the score by 34200 = 50*684.
                score0=50*(1872-sum(max(0,684-t) for t in f+g))
                pair0=sum(min(5814,3600+50*(216-t),3600+50*(216-u),
                              1800+25*(432-t-u)) for t in small_f for u in small_g)
                total=Q(score0+pair0,34200)-pen*comb(n,3)
                bound=cap
                if k+l<=6:bound=tau
                elif sorted((k,l))==[3,4]:bound=1
                elif sorted((k,l))==[2,5]:
                    t=min(f if k==2 else g)
                    bound=max(cap,min(Q(7,19),Q(t-432,684)))
                assert total<=bound,(f,g,total,bound)
    print("synthetic checks",17*17*80)

from math import isqrt,log
from collections import Counter
from bisect import bisect_right
from chatgpt_dhr_joint_band_certificate import log_bounds
def finite():
    primes=[]
    for p in range(2,32001):
        if all(p%v for v in range(2,isqrt(p)+1)):primes.append(p)
    def factors(n):
        assert 1<n<32000**2
        out=[]
        for p in primes:
            if p*p>n:break
            while n%p==0:
                out.append(p)
                n//=p
        if n>1:out.append(n)
        return out
    stats=Counter()
    for N in [*range(11_000_002,24_000_001,40000),200_000_002,200_000_008,200_000_014]:
        H=int(N/log(N)**3)
        e=N.bit_length()-1
        lo,hi=(e*x+y for x,y in zip(log_bounds(Q(2)),log_bounds(Q(N,2**e))))
        assert H<=N/hi**3 and N/lo**3<H+1 and H<32000
        for m in (3,7):
            if N%m==0:continue
            for ell in primes[bisect_right(primes,H//2):bisect_right(primes,H)]:
                if (N-ell)%m:continue
                q=(N-ell)//m
                r=N-q
                f,g=factors(q),factors(r)
                fs=f+g
                if len(set([ell]+fs))!=1+len(fs) or any(p**18<2*N for p in fs):continue
                stats["E18"]+=1
                a=[p for p in f if p**100<=N**14]
                b=[p for p in g if p**100<=N**14]
                stats["pair marks"]+=len(a)*len(b)
                stats["triple marks"]+=comb(len(a)+len(b),3)
                if a and b:stats["joint"]+=1
                for p in a:assert (N-ell)%p==0
                for p in b:assert ((1-m)*N-ell)%p==0
                # Independent numerical diagnostic only (X=N implies both
                # sides <X). Rational proof above is not inferred from this.
                t={p:log(p)/log(N) for p in fs}
                def d(p):return (.12-t[p])/.38
                R=52/19-sum(max(0,1-t[p]/.38) for p in fs)
                R+=sum(min(.17,2/19+d(p),2/19+d(v),1/19+(d(p)+d(v))/2)
                       for p in a for v in b)
                R-=.0041*comb(len(a)+len(b),3)
                bound=4/19
                if len(fs)<=6:
                    stats["at most six"]+=1
                    bound=52/19
                elif sorted((len(f),len(g)))==[3,4]:
                    stats["3+4"]+=1
                    bound=1
                elif sorted((len(f),len(g)))==[2,5]:
                    stats["2+5"]+=1
                    bound=max(bound,min(7/19,(t[min(f if len(f)==2 else g)]-.24)/.38))
                assert R<=bound+1e-10
    print(dict(stats))

if __name__=="__main__":
    test_profiles()
    finite()
