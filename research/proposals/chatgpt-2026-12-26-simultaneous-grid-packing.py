"""Exact scalar and finite-configuration checks; not a proof of the asymptotic estimate."""
from fractions import Fraction as F
from math import gcd, prod, isqrt

def log_bounds(x):
    assert x>=1
    t=(x-1)/(x+1)
    # 48 terms of the positive atanh series and an upper tail.
    s=2*sum(t**j/j for j in range(1,96,2))
    u=s+2*t**97/(97*(1-t*t))
    return s,u

assert F(".999")*log_bounds(F(2))[0]>F(".69")
eta,c,beta=map(F,(".099","1.315",".055"))
assert eta<F(".135")
params=[
    (".999999",".9999991",".033",".0436",".0000008"),
    (".9995",".9996",".033",".0436",".0003"),
    (".9975",".9976",".030",".0396",".0023")]
for h0,h,alpha,a,g in (tuple(map(F,t)) for t in params):
    assert h0<h<1 and c*alpha<a and g<1-h
    assert beta+g+a<eta
    print("margin: star",float(a-c*alpha),"small",float(1-h-g),
          "large",float(eta-beta-g-a))

assert eta**5/prod(F(".666")-i*eta for i in range(5))<F(".000541")
for h,threshold in ((F(".9995"),F(".36222")),(F(".9975"),F(".20613"))):
    B=F("1.667")
    r,v=2*h-B,B-h
    T=8/h*(1/(1+h-B)-1/(2-B))
    U=log_bounds(F(".5")/r)[1]+2*log_bounds(v/(1-v))[1]
    bound=1-T-U/3-F(".000541")
    assert bound>threshold
    print("rational direct eligible lower bound",float(bound),">",float(threshold))

# Deterministic primality of all integer labels below 10^12 and axis factors.
def prime(n):
    if n<2:return False
    if n%2==0:return n==2
    if n%3==0:return n==3
    for v in range(5,isqrt(n)+1,6):
        if n%v==0 or n%(v+2)==0:return False
    return True

def factors(x):
    fs={}
    p=2
    while p*p<=x:
        if x%p==0:
            e=0
            while x%p==0:x//=p;e+=1
            fs[p]=e
        p=3 if p==2 else p+2
    if x>1:fs[x]=1
    return fs

P,N,l=1000000000039,100128797861668087786,602538330241
assert prime(P) and N%2==0 and P**5<=N**3 and N**1000<=P**1667
orig=(9973000995,10039986691)
moved=(3324333665,30119960073)
assert orig[0]==3*moved[0] and moved[1]==3*orig[1]
assert prod(orig)==prod(moved)==N-l and prime(l)
assert all(not prime(x) for x in (*orig,*moved))
def large(x):
    return {p for p in factors(x) if p**1000>P**99}

support=large(orig[0])|large(orig[1])
assert large(orig[0])==large(moved[0]) and large(orig[1])==large(moved[1])
assert large(orig[0]).isdisjoint(large(orig[1]))
labels={l};seen=set();row_splits={}
grids=[
    (*orig,9973001049,10039986653),
    (*orig,9973001009,10039986705),
    (*moved,3324333661,30119960253),
    (*moved,3324333671,30119960125)]
for a,b,c,d in grids:
    assert all(x**100 < P**99 for x in (a,b,c,d))
    for x in (c,d):
        L=large(x)
        assert L and not L&(seen|support)
        seen|=L
    cells={N-x*y for x in (a,c) for y in (b,d)}
    assert len(cells)==4 and cells&labels=={l}
    assert all(3<=q<=P and q%2 and prime(q) for q in cells)
    row_splits.update({N-x*y:(x,y) for x in (a,c) for y in (b,d)})
    labels|=cells
assert len(labels)==13
full=labels|{7,911}
assert all(prime(q) for q in full)
for q in labels:
    x,y=row_splits[q]
    fs=factors(x)
    for p,e in factors(y).items():fs[p]=fs.get(p,0)+e
    assert prod(p**e for p,e in fs.items())==N-q
    for p,e in fs.items():
        assert any(r!=q and (N-r)%p**e==0 for r in full), (q,p,e)

# Lucas/Pocklington full order certificate for the additional prime witness.
W=N-83
fac=(2,138424967,361671741853)
assert prime(83) and W>P and prod(fac)==W-1 and all(prime(q) for q in fac)
assert pow(5,W-1,W)==1 and all(gcd(pow(5,(W-1)//q,W)-1,W)==1 for q in fac)
# The order of 5 modulo every prime divisor of W must be W-1, so W is prime.
print("13 distinct prime labels in 4 grids through 2 different allocations.")
print("Every selected prime power is shared in 15 prime labels; prime witness",W)
print("All checks passed.")
