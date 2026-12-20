"""Rational enclosures for the first three coefficients for exact triples."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Run without -O")

row = [125,117,112,108,105,105,100,95,91,86,82,79,75,72,69]
terms = 72


def log_bounds(x):
    assert x >= 1
    z = (x-1)/(x+1)
    if z > Q(1,3):
        a,b = log_bounds(x/2)
        c,d = log_bounds(Q(2))
        return a+c,b+d
    lo = sum(2*z**(2*k+1)/(2*k+1) for k in range(terms))
    return lo,lo+2*z**(2*terms+1)/((2*terms+1)*(1-z*z))


def li_bounds(z):
    assert 0 < z <= Q(1,2)
    lo = sum(z**k/(k*k) for k in range(1,terms+1))
    return lo,lo+z**(terms+1)/((terms+1)**2*(1-z))


def triple(y):
    assert y>=3
    a,b = log_bounds(y-1)
    c,d = log_bounds(Q(2))
    e,f = li_bounds(1/(y-1))
    g,h = li_bounds(Q(1,2))
    return (a*a-d*d)/2+e-h,(b*b-c*c)/2+f-g


def cell(y):
    a,b = triple(y)
    c,d = log_bounds(y-2)
    t = y/(y-1)
    first = (t*c-b,t*d-a)
    second = (2*first[0]+t*t*(c-(y-1)/(y-2)),
              2*first[1]+t*t*(d-(y-1)/(y-2)))
    assert first[0] > Q(".073") and second[0] > 0
    return (a,b),first,second


def show(x,upper):
    s = 10**16
    k = -((-s*x)//1) if upper else (s*x)//1
    return f"{k//s}.{k%s:016d}"


cells = [cell(Q(1000,b)) for b in row]
for j,name in enumerate(("R","A","B")):
    lo = sum(x[j][0] for x in cells)/30
    hi = sum(x[j][1] for x in cells)/30
    assert 0 < hi-lo < Q(1,10**19)
    print(name,show(lo,False),show(hi,True))
    left = (9440501394851939,2480447391122527,11279933628484072)[j]
    assert Q(left,10**16)<lo<=hi<Q(left+1,10**16)

assert cells[-1][0][1]<Q("2.638667")
assert Q(".0265")*Q("2.638667")<Q(".06993")


def direct_peak():
    # Independent computation. Enumerate sorted triples, then factor N-n
    # by trial division over the relevant primes. No modular polynomial sums.
    from math import isqrt
    P, N = 23563, 246032820
    assert P**5 <= N**3 and N < P*P
    primes = [x for x in range(2,P+1)
              if all(x%v for v in range(2,isqrt(x)+1))]
    assert primes[-1]==P
    triples = []
    for i,p in enumerate(primes):
        if p**3>P:
            break
        for j in range(i,len(primes)):
            r=primes[j]
            if p*r*r>P:
                break
            for k in range(j,len(primes)):
                n=p*r*primes[k]
                if n>P:
                    break
                triples.append((n,p))
    assert len(set(n for n,p in triples))==len(triples)
    layers = {}
    low=high=0
    unit=10**26
    hits=0
    for q in primes:
        if q*q<=P:
            continue
        cell=next(k for k in range(15) if q**30<=P**(16+k))
        b=row[cell]
        if b not in layers:
            cutoff=P**b
            # Integer comparison of the profile with the possible least primes.
            allowed={p for _,p in triples if p**1000>cutoff}
            layers[b]=[n for n,p in triples if p in allowed]
        ns=layers[b]
        actual=sum((N-n)%q==0 for n in ns)
        hits+=actual
        # Directed log via the 72-term rational series, rounded before summation.
        l,h=log_bounds(Q(q))
        coeff=Q(len(ns),q)-actual
        x,y=sorted([coeff*l,coeff*h])
        low+=int((unit*x)//1)
        high+=int(-((-unit*y)//1))
    lo,hi=Q(low,P*unit),Q(high,P*unit)
    assert Q(".06749370093")<lo<=hi<Q(".06749370094")
    print("Peak",P,N,"incidences",hits,"bounds",show(lo,False),show(hi,True))


if __name__=="__main__":
    direct_peak()
