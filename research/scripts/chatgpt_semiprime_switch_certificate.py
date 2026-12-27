"""Switched semiprime score, PR 139. Python 3, run next to the DHR certificate."""
if not __debug__:
    raise RuntimeError("assertions required")
from fractions import Fraction as Q
from math import isqrt,log
from bisect import bisect_right
from collections import Counter
from chatgpt_dhr_joint_band_certificate import Fh,S,score,log_bounds,exp_hi,ghi

P,U,tau,gap=score(18,38000)
assert Q(gap,S)>Q(26175,100000)
G=Q(26175,100000)
x=Q(38,100)
h=1-2*x
top=3-1/x
threshold=8-2/x
assert top==Q(7,19) and threshold==Q(52,19)
assert exp_hi(ghi)<Q(1782,1000)
def odds(a,end):
    return log_bounds((1-a)/a)[end]
I=((1-h)*log_bounds((1-h)/(1-x))[1]-h*log_bounds(x/h)[0])/x+top*odds(x,1)
C=Q(1782,1000)/(18*Q(24999,100000)-1)
assert 2*C*I<Q(30278,100000)
print("I upper, C upper, total loss upper",float(I),float(C),float(2*C*I))
# Each removal can subtract only from the upper envelope inside the integral.
cases=[
    (44,50,7,2,15),
    (47,50,14,2,14),
    (44,47,14,2,14),
    (44,50,14,1,15),
    (38,50,4,2,41),
]
for a,b,e,k,coef in cases:
    J=odds(Q(a,100),0)-odds(Q(b,100),1)
    assert 38<=a<b<=50 and 0<e<=14 and k in (1,2)
    gain=G-C*(2*I-k*Q(e,38)*J)
    assert gain>threshold*Q(coef,10000)
    print(a,b,e,k,"lower bounds: net, count, count if only (2,5)",
          float(gain),float(gain/threshold),float(gain/top))
# Capacity of score-positive (2,5) rows. Clip their score at 4/19.
l=Q(32,100)
cap=(l-h)/x
extra=((1-l)*log_bounds((1-l)/(1-x))[1]-l*log_bounds(x/l)[0])/x+(top-cap)*odds(x,1)
target=G-threshold/1000
required=(target-2*C*extra)/cap
one=(target-C*I)/top
pop=Q(Fh[18*49999//10],S)
print("population upper, required total and per direction",float(pop),float(required),float(one))
assert required>Q(75685,100000) and one>Q(29,100) and pop<Q(100470,100000)
# Conditional stronger switched level, retaining slack for the square.
C2=Q(1782,1000)/(18*Q(28099,100000)-1)
assert G-2*C2*I>threshold*Q(1,5000)
print("conditional count",float((G-2*C2*I)/threshold))

def local():
    count=0
    for p in range(2,102):
        if any(p%d==0 for d in range(2,isqrt(p)+1)):continue
        for m in [3,5,7,11,13,17,19]:
            for n in range(p):
                if p==m and n==0:continue
                if p==m:
                    g=Q(2,m)
                else:
                    g=Q(len({n,(1-m)*n%p}-{0}),p-1)
                for co in [0,1]:
                    hits=0
                    for s in range(1,p):
                        q=n-s if co else s
                        hits+=int((n-m*q)%p==0 or (n-s)%p==0)
                    gp=Q(hits,p-1)
                    assert 1-gp==((Q(m,m-1) if p==m else 1)*(1-g))
                    count+=1
    print("local identities",count)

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
                if min(f)**100<=N**24 and min(g)**100<=N**24:stats["both low"]+=1
                if len(fs)<=6 or sorted([len(f),len(g)])==[3,4]:stats["A"]+=1
                # 38 times the score is log_N(num/den).
                num,den=N**104,1
                for p in fs:
                    if p**100<N**38:
                        num*=p**100
                        den*=N**38
                if len(fs)>=8:assert num<=den
                if sorted([len(f),len(g)])!=[2,5]:continue
                stats["2+5"]+=1
                p=min(f if len(f)==2 else g)
                other=g if len(f)==2 else f
                # 38 times the untruncated semiprime bound, plus exact size correction.
                excess=1
                scale=1
                for d in other:
                    if d**100>N**38:
                        excess*=d**100
                        scale*=N**38
                assert num*excess*N**124<=den*min(N**38,p**100)*scale*(r if len(f)==2 else q)**100
                if num>den:stats["positive 2+5"]+=1
                if p**100>=N**44 and excess<=scale*N**7:stats["restricted 2+5"]+=1
    print(dict(stats))

if __name__=="__main__":
    local()
    finite()
