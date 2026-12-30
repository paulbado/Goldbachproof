"""Dimension two DHR certificate, rational bounds. Run without -O."""
if not __debug__:
    raise RuntimeError("assertions required")
N = 10000
S = 10**14
M = 10*N
def up(a,b):
    return -(-a//b)
# L,U bound S*A*sigma(t)/t^2, where A = 8 exp(2 gamma).
L = [S]*(2*N+1)
U = [S]*(2*N+1)
for i in range(2*N,M):
    j=i+1
    # kernel 2(t-2)^2/t^3 is monotone on each grid interval
    x,y = (i,j) if j<=6*N else (j,i)
    L.append(L[i]-up(2*(y-2*N)**2*U[j-2*N],y**3))
    U.append(U[i]-2*(x-2*N)**2*L[i-2*N]//x**3)
assert min(L)>0
from fractions import Fraction as Q
from math import factorial
def log_bounds(x,n=32):
    assert 1<=x<=Q(7,2)
    v=(x-1)/(x+1)
    base=2*sum((v**(2*j+1)/Q(2*j+1) for j in range(n)),Q(0))
    return base,base+2*v**(2*n+1)/((2*n+1)*(1-v*v))
def exp_lo(x,n=20):
    return sum((x**j/Q(factorial(j)) for j in range(n+1)),Q(0))
def exp_hi(x,n=20):
    return exp_lo(x,n)+x**(n+1)/Q(factorial(n+1))/(1-x/Q(n+2))
harm=sum((Q(1,k) for k in range(1,101)),Q(0))
glo=harm-(6*log_bounds(Q(2))[1]+log_bounds(Q(25,16))[1])-Q(1,200)
ghi=harm-(6*log_bounds(Q(2))[0]+log_bounds(Q(25,16))[0])-Q(1,200)+Q(1,120000)
assert 8*exp_lo(2*glo)>Q(25377,1000)
assert 8*exp_hi(2*ghi)<Q(25379,1000)

Rlo=[25377*S*S//(1000*u) for u in U]
Rhi=[up(25379*S*S,1000*l) for l in L]
def bounds(a,b):
    # f,F arrays scaled by S at t=i/N. Accumulators r,h,g,k scale t^2 f or t^2 F by S*N^2.
    fl,fh,Fl,Fh = [0],[0],[0],[0]
    r,h,g,k=0,0,0,0
    for j in range(1,M+1):
        i=j-1
        d=2*j-1
        if i>=42670:r+=d*Fl[j-N]
        if i>=42650:h+=d*Fh[i-N]
        fl.append(r//(j*j))
        fh.append(up(h,j*j))
        if j<=a:
            g,k=N*N*Rlo[j],N*N*Rhi[j]
        elif i>=b:
            g+=d*fl[i-N]
            k+=d*fh[j-N]
        else:
            g=min(g+d*fl[i-N],N*N*Rlo[i])
            k=max(k+d*fh[j-N],N*N*Rhi[j]+d*fh[j-N])
        Fl.append(g//(j*j))
        Fh.append(up(k,j*j))
    return fl,fh,Fl,Fh
for a,b in [(42650,53200),(54000,M),(53200,54000)]:
    fl,fh,Fl,Fh=bounds(a,b)
    if b==53200: assert Fh[M]*10000<9973*S
    if a==54000: assert fl[M]*10000>10028*S
    print(a,b,'lower f(10)',fl[M]/S,'upper F(10)',Fh[M]/S,'lower f(7)',fl[70000]/S)
def score(v,Y,delta=49999):
    T=100000
    lower=fl[v*delta*N//T]
    cost=0
    for i in range(T//v,Y):
        s=v*(delta-i-1)*N//T
        assert s>N
        cost+=up(2*(Y-i)*Fh[s],Y*i)
    tau=S*(8*Y-2*T)//Y
    gap=tau*lower//S-cost
    print(v,Y,lower/S,cost/S,gap/S,gap/tau)
    return lower,cost,tau,gap

for v,y,coef in [(14,39350,8),(15,40400,63),(17,42000,113),(19,43200,123)]:
    lower,cost,tau,gap=score(v,y)
    assert 1000*gap>coef*tau
    if v==17:
        P,W=Q(lower,S),Q(cost,S)
        assert P>Q(9961,10000) and W<Q(28574,10000)

bands=[(8,15),(9,14),(10,12)]
pair_cost=Q(0)
for i,j in bands:
    level=(49999-(i+j+2)*1000)*17*N//100000
    pair_cost+=2*log_bounds(Q(i+1,i))[1]*log_bounds(Q(j+1,j))[1]*Q(Fh[level],S)
assert pair_cost<Q(748,10000)
xi=Q(42,100)
cut=7-2/xi+(Q(75,100)/xi-1)
loss=cut-(2-Q(25,100)/xi)
restricted=cut*P-W-loss*pair_cost
print("three pairs",float(pair_cost),"threshold",cut,"loss",loss,"restricted",float(restricted/cut))
assert restricted>cut*Q(1,100)

# Optional arithmetic diagnostic. H uses a floating log, checked independently
# against the same rational log series. No inference from finite ratios.
def diagnostic():
    from math import isqrt, log
    from bisect import bisect_right
    from collections import Counter
    limit=202_000_000
    bound=32000
    primes=[]
    for p in range(2,bound+1):
        if all(p%v for v in range(2,isqrt(p)+1)):
            primes.append(p)
    def factors(n):
        assert 1<n<=limit and isqrt(n)<=bound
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
        assert H<=N/hi**3 and N/lo**3<H+1 and H<bound
        for m in (3,7):
            if N%m==0:continue
            for ell in primes[bisect_right(primes,H//2):bisect_right(primes,H)]:
                if (N-ell)%m:continue
                q=(N-ell)//m
                r=N-q
                f,g=factors(q),factors(r)
                if len(set([ell]+f+g))!=1+len(f)+len(g):continue

                fs=f+g
                if any(p**17<2*N for p in fs):continue
                stats['E17']+=1
                if all(p**14>=2*N for p in fs):
                    stats['E14']+=1
                    if len(fs)<=7:stats['E14, <=7']+=1
                bad=False
                for side,a in ((f,N),(g,(1-m)*N)):
                    bins={p:next((i for i in range(8,16) if N**i<p**100<=N**(i+1)),None) for p in side}
                    for i,j in bands:
                        for p in side:
                            for v in side:
                                if bins[p]==i and bins[v]==j:
                                    assert (ell-a)%(p*v)==0 and (p*v)**100<=N**25
                                    stats[str((i,j))]+=1
                                    bad=True
                # W=log_N(num/den)/42. Compare 42*cut=127 exactly.
                num=den=1
                for p in fs:
                    if p**100<N**42:
                        num*=N**42
                        den*=p**100
                if bad: assert num>=den*N**59
                ok=len(fs)<7 or (len(fs)==7 and max(fs)**4<=N**3)
                if not ok:assert num>=den*N**127
                if ok and not bad:stats['restricted']+=1
    print(dict(stats))
    assert all(stats[str(pair)] for pair in bands)

if __name__=="__main__":
    diagnostic()
