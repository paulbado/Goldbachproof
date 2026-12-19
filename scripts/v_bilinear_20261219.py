"""Power margins, upper integrals, and exact finite identities for V.

Only rational numbers and integers enter the tests.
"""
from fractions import Fraction as F
from itertools import product
from math import gcd

if not __debug__:
    raise RuntimeError("Run without -O")


def logbounds(x):
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    lo = 2*sum(z**i / i for i in range(1, 32, 2))
    return lo, lo + 2*z**33/(33*(1-z*z))


def integral(a,b,c,d,e):
    """Upper and lower integrals of c/(d-et) on [a,b]."""
    a,b,c,d,e = map(F,(a,b,c,d,e))
    assert a <= b and d > b*e > 0
    return [c*w/e for w in logbounds((d-e*a)/(d-e*b))]


base = integral(".5",".6",8,6,7)[1]
ranges = [
    (".5",".521",8,5,5,F(1,2),F(12,23)),
    (".522",".524",32,32,43,F(12,23),F(32,61)),
    (".525",".533",24,16,17,F(32,61),F(8,15)),
    (".534",".538",48,40,49,F(8,15),F(7,13)),
    (".539",".545",16,11,12,F(7,13),F(6,11)),
    (".546",".571",32,28,35,F(6,11),F(4,7)),
]
prev = F(".5")
for a,b,c,d,e,left,right in ranges:
    assert prev <= F(a) < F(b) < right and left <= F(a)
    prev = F(b)
    base += integral(a,b,c,d,e)[1] - integral(a,b,8,6,7)[0]

z = F(25,39)
K0 = F(5,3)
tau = F(1,100000)


def cost(k,b):
    r = min(5*k/13,b)
    assert z<=r<=b
    return (base+integral(".6",z,28,14-k,10)[1]
            +integral(z,r,44,22-3*k,12)[1]
            +integral(r,b,36,18-2*k,11)[1])


for k in (K0,F(2)):
    assert 9*k+36*z>33
    b = F(".758")+F(".112")*(k-K0)
    assert cost(k,F(".7"))-F(".2") < F(".65150")+F(".51")*(k-K0)
    assert cost(k,F(".7"))-F(".2") < (F(".651497") if k==K0 else F(".697366"))
    assert b < 17*k/37
    margin = k-F(".5")-cost(k,b)
    assert margin > F(".000833")
    assert margin > F(".0004")*k
    print("K",k,"large-factor exponent",b,"margin x 10^12 rounded down",
          int(margin*10**12))
    for a,lower,goal,mult in [(F(2,3),".1495",".12",125),(F(".7"),".015",".01",750)]:
        c = cost(k,a)
        v = k-1-11*tau-c+a-F(".5")
        assert v > F(lower)+F(".49")*(k-K0)
        assert (F(lower)+F(".49")*(k-K0)-F(goal))*mult > k*F("2.2")
        print("K",k,"cut",a,"tail margin x 10^12 rounded down",int(v*10**12))
assert 2*logbounds(F(3,2))[1]+2*logbounds(F(2))[1] < F("2.2")


# r is the log_Q exponent of the long variable in the prime sum.
xi = F(".00001")
eta = F(".00005")
rows = [
    ("1.68",".001",".00125",3,".115"),
    ("2",".0003",".00050",4,".08"),
]
for cap,width,short,k,j in rows:
    cap,width,short,j = map(F,(cap,width,short,j))
    assert F(".49")+eta+F(".5")+width < 1
    assert 2*short+j < F(".5")
    def amplitude(r):
        return 2*(cap-1)+F(".001")+k*(j+2*short-r)
    assert amplitude(F(".75")) < 0
    assert F(".25") > j
    for r in (F(".5"),F(".75")):
        # Both affine tests are necessary, since the loss is a positive part.
        assert (1-r)/2>j
        assert (1-r-amplitude(r))/2 > j
    power = j / 2**(k+2)
    freq = short+2*width+2*xi
    assert 4*xi<F(".001")
    assert power-freq>F(".00012")
    assert (power-freq)/2>xi and eta/2>xi
    assert short+freq<F(".5")
    assert short>eta
    print("height cap",cap,"saving in P",power,"frequency exponent",freq,
          "difference",power-freq)


# Two CRT inverses against the three separated phases.
def inv(x,p):
    return pow(x,-1,p) if p>1 else 0

count = 0
for p,q in product((101,103,107,109,113),repeat=2):
    if p==q:
        continue
    for s,t in product(range(1,31),repeat=2):
        if s==t:
            continue
        a = (inv(t,p)-inv(s,p))%p
        assert a
        lhs = F(inv(s*p,q),q)+F(inv(t*q,p),p)
        rhs = F(1,s*p*q)-F(inv(p*q,s),s)+F(a*inv(q,p),p)
        assert (lhs-rhs).denominator==1
        count+=1
print("CRT phases checked",count)


# u -> iterated forward difference of its reciprocal over F_p.
# Every non-pole fiber has size at most 2^k.
for p in (101,233):
    for k in (3,4):
        for shifts in product((1,2,3,7),repeat=k):
            terms={0:1}
            for h in shifts:
                nxt={}
                for r,a in terms.items():
                    nxt[r+h]=nxt.get(r+h,0)+a
                    nxt[r]=nxt.get(r,0)-a
                terms=nxt
            assert terms[0] in (1,-1)
            fibers=[0]*p
            for u in range(p):
                if any((u+r)%p==0 for r in terms):
                    continue
                y=sum(a*inv(u+r,p) for r,a in terms.items())%p
                fibers[y]+=1
            assert max(fibers)<=2**k
for v,w in product(range(1,101),repeat=2):
    if v==w:
        continue
    z=F(1,v)-F(1,w)
    a,b=z.numerator,z.denominator
    assert (a*v-b)*(a*w+b)==-b*b
print("Rational fibers and reciprocal energy identity passed.")


# Exact Vaughan identity and truncated inclusion-exclusion with repetitions.
limit = 12000
fac=[[] for i in range(limit+1)]
mu=[1]*(limit+1)
div=[[] for i in range(limit+1)]
log=[0]*(limit+1)
lam=[0]*(limit+1)
for p in range(2,limit+1):
    if fac[p]:
        continue
    for n in range(p,limit+1,p):
        fac[n].append(p)
        mu[n]*=-1
    for n in range(p*p,limit+1,p*p):
        mu[n]=0
    pp=p
    while pp<=limit:
        lam[pp]=p
        for n in range(pp,limit+1,pp):
            log[n]+=p
        pp*=p
for d in range(1,limit+1):
    for n in range(d,limit+1,d):
        div[n].append(d)


def conv(x,y):
    return [sum(x[d]*y[n//d] for d in div[n]) for n in range(limit+1)]


for T in (3,7,16):
    small=[a*(n<=T) for n,a in enumerate(mu)]
    shortlam=[a*(n<=T) for n,a in enumerate(lam)]
    longlam=[a*(n>T) for n,a in enumerate(lam)]
    first=conv(small,log)
    mid=conv(small,[1]*(limit+1))
    second=conv(mid,shortlam)
    third=conv([int(n==1)-a for n,a in enumerate(mid)],longlam)
    for n in range(1,limit+1):
        assert lam[n]==shortlam[n]+first[n]-second[n]+third[n]

def least(n):
    return fac[n][0] if fac[n] else limit+1

def greatest(n):
    return fac[n][-1] if fac[n] else 1

for T,z in [(2,5),(9,7),(12,13),(20,5)]:
    for n in range(1,limit+1):
        a=sum(mu[d] for d in div[n] if d<=T and greatest(d)<=z)
        b=sum(mu[d] for d in div[n] if d>T and greatest(d)<=z
              and d//least(d)<=T and least(n//d)>=least(d))
        assert int(least(n)>z)==a+b
print("Vaughan and crossing identities passed through",limit)

