"""Directed integer calculations for the fixed-height T2 estimates.

Standard library only. No floating point is used for any decision.
"""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Enable assertions")

def up(a, b):
    return -(-a//b)

# Lower and upper bounds for log(j/H). The upper C table uses s <= 5.
A, B, T, H, S = 1200, 3000, 60000, 30000, 10**13
assert T % A == T % B == A % 3 == 0
lo = [0]*(10*H+1)
hi = lo[:]
for j in range(H+1, len(lo)):
    lo[j] = lo[j-1]+S//j
    hi[j] = hi[j-1]+up(S,j-1)
C = [2*S]*(5*H+1)
for j in range(3*H+1, len(C)):
    C[j] = C[j-1]+up(2*hi[j-2*H], j-H-1)

# For v = b / 1000, sum positive increments of 2v(1-v).
# Each cost uses the same level, so pre-aggregate the sieve costs by level.
def tabulate(last):
    assert 100 <= last <= 200
    mass = 0
    prev = 0
    terms = []
    for b in range(100, last+1, 2):
        h = 2*b*(1000-b)
        terms.append((b,h-prev))
        mass += (h-prev)*(S+lo[H*(1000-b)//b])
        prev = h
    costs = [0]*(T//2+1)
    for d in range(T//6,T//2+1):
        costs[d] = sum(w*up(C[up(H*d*1000,T*b)]*T,d) for b,w in terms)
    return prev, mass, costs

def level(k,t):
    # combined-levels, equation (3). k,t are in units of 1/T.
    f = (6*T-k-3*t)//6
    gain = min((k-2*t)//18,(2*k-3*t)//66,(k-T)//24)
    return max(T-t,f+max(0,gain,(2*t-k)//18,(15*t-7*k)//246,(8*k-15*t)//246))

def envelopes(last, combined):
    weight,mass,costs = tabulate(last)
    rows = []
    for k in range(5*A//3+1,2*A+1):
        K = k*(T//A)
        total = 0
        for t in range(T//2+T//B,T+1,T//B):
            d = level(K,t) if combined else max(T-t,(5*T-K-2*t)//6)
            assert T//6 <= d <= T//2
            total += costs[d]
        rows.append(((2*k-2-A)*mass//(2*A)-up(total,B))//10**6)
    return weight,rows

for last,combined,slope in [(142,False,300),(184,True,400)]:
    weight,rows = envelopes(last,combined)
    lower = min(r-up(S*slope*(i+1),1000*A) for i,r in enumerate(rows))
    intercept = 142 if combined else 71
    assert 1000*lower > S*intercept
    assert weight == (300288 if combined else 243672)
    print("combined" if combined else "absolute", "weight x 10^6",weight,
          "minimum intercept x 10^13",lower)


def log_bounds(x,n=28):
    assert x >= 1
    z = (x-1)/(x+1)
    a = 2*sum(z**j/j for j in range(1,2*n,2))
    return a,a+2*z**(2*n+1)/((2*n+1)*(1-z*z))

# The .57 comparison uses log(1/.57)<.57, and log(2)>.57.
assert log_bounds(1/F(".57"))[1] < F(".57") < log_bounds(F(2))[0]
assert log_bounds(F(9))[1] < F("2.2")
s3 = F(1,3)+2*log_bounds(F(6,5))[1]
assert F(".57")/2*(F(5,2)+F(23,24)+s3) < F("1.185")

def lower_log(x):
    k=0
    while x>2:
        x/=2
        k+=1
    return k*log_bounds(F(2))[0]+log_bounds(x)[0]

# All comparisons are affine in K. Check both endpoints.
tau = F(1,100000)
for K in (F(5,3),F(2)):
    assert 7*(K-1-11*tau-F(".12")) > F("2.2")*K
    assert K-F(3,2)-10*tau-F(".1665") > F("2.2")*K/60000
    assert K-F(3,2)-10*tau-F(".12") > F("2.2")*K/80
    for de,b,c,low in [
        (".018",".12",25000,".12014"), (".04",".06",400,".06854"),
        (".0625",".015",600,".02057"), (".07",".004",2100,".00555")]:
        de=F(de)
        x=1-de
        loss = F("1.185")*de-de**2*(lower_log(x/de)+F(3,2))
        assert 0 < loss < x*x
        value = (K-F(1,2)-12*tau)*x*x-(1-2*tau)*x-(K-F(1,2))*loss
        assert value>F(low)
        assert value-F(b) > K*x*x*F("2.2")/c

def d1(k):
    return (11-4*k)/18

def d2(k):
    return (46-16*k)/82

def d0(k,t):
    return (5-k-2*t)/6

assert d1(F(5,3)) == F(13,54)
assert d1(F("1.85")) == d2(F("1.85")) == F(1,5)
assert d2(F(2)) == F(7,41)
for K in (F(5,3),F("1.85")):
    assert d0(K,F(".94"))-d1(K) > F(".001")
    assert F(".94") > K/2
    assert (15-4*K-4*(1-tau))/18-d1(K) >= 2*tau/9
for K in (F("1.85"),F(2)):
    assert d0(K,F(".97"))-d2(K) > F(".001")
    assert (7*K+10)/25 < F(".97") and (20*K-30)/7 >= 1
    assert (65-16*K-19*(1-tau))/82-d2(K) >= 2*tau/9
print("All margin, integration and exponent tests passed.")


# Test the identities using completely additive integer surrogates for log.
limit=18000
mu=[1]*(limit+1)
ell=[0]*(limit+1)
lam=[0]*(limit+1)
fac=[[] for i in range(limit+1)]
div=[[] for i in range(limit+1)]
for p in range(2,limit+1):
    if ell[p]:
        continue
    weight = p.bit_length()
    for i in range(p,limit+1,p):
        mu[i]*=-1
        fac[i].append(p)
    for i in range(p*p,limit+1,p*p):
        mu[i]=0
    q=p
    while q<=limit:
        lam[q]=weight
        for i in range(q,limit+1,q):
            ell[i]+=weight
        q*=p
for d in range(1,limit+1):
    for i in range(d,limit+1,d):
        div[i].append(d)

def evaluate(i,f):
    return sum(mu[i//m]*f(ell[m]) for m in div[i])

for y in (3,6,10,16):
    def f(x):
        return max(y-x,0)**2
    for i in range(1,limit+1):
        g2=evaluate(i,lambda x:x*x)
        r=evaluate(i,f)
        h=evaluate(i,lambda x:max(x-y,0)**2)
        assert h == g2-2*y*lam[i]+y*y*(i==1)-r
        if len(fac[i])==2 and mu[i]:
            assert r>=0 and h>=0
        small=[p for p in fac[i] if ell[p] <= y][:3]
        residual,offset=i,0
        shifts=[(0,1)]
        for p in small:
            residual//=p
            while residual%p==0:
                residual//=p
                offset+=ell[p]
            shifts += [(u+ell[p],-sign) for u,sign in shifts]
        def diff(x):
            return sum(sign*f(x+offset+u) for u,sign in shifts)
        transformed=0
        for m in div[residual]:
            value=diff(ell[m])
            assert value>=0
            if len(small)==3:
                assert value<=2*ell[small[0]]*ell[small[1]]
            transformed+=mu[residual//m]*value
        assert r==(-1)**len(small)*transformed
print("Shifted quadratic and reflected differences passed on",4*limit,"cases.")


G=[evaluate(i,lambda x:x*x) for i in range(limit+1)]
conv=[sum(mu[i//m]*G[m] for m in div[i]) for i in range(limit+1)]
for threshold in (4,10,18,32,50,90):
    assert threshold*threshold<limit
    for i in range(2,limit+1):
        if fac[i][-1]*threshold<=limit:
            continue
        c=sum(mu[d] for d in div[i] if d<=threshold)
        c2=sum(mu[d]*ell[i//d]**2-conv[d] for d in div[i] if d<=threshold)
        assert c==int(len(fac[i])==1 and i==fac[i][0])
        assert c2==G[i]
print("Large prime factor cancellation passed at six cutoffs.")

