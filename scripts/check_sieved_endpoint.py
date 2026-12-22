"""Exact certificate and finite stress tests for the enlarged Li--Liu test.
Standard library only. No computation of spectral zeros or of the operator.
"""
from fractions import Fraction as Q
from math import factorial, gcd, isqrt, log, prod, sqrt


def dot(f, g):
    return sum(x*y/(i+j+1) for i,x in f.items() for j,y in g.items())


g = {Q(1): Q(89,21), Q(5,2): Q(-124,15), Q(3): Q(6),
     Q(9,2): Q(-4,7), Q(5): Q(1,5)}
gp = {i-1: i*u for i,u in g.items()}
y = {i: u/(i+Q(3,2)) for i,u in g.items()}
a, v, r = sum(y.values()), sum(g.values()), Q(67,64)
b = r*r
D = a/(r**3-1)
C = a+D
A0, B = dot(y,y), dot(gp,gp)
A = A0+C*C*(1-r**-4)/2-4*C*D*(1-1/r)+D*D*(b-1)
T = C*(1-r**-4)/2-2*D*(1-1/r)
U = 2*C*(1-1/r)-D*(b-1)
V = Q(2,3)*v*(U-T)
I = A0+a*T


def exact():
    assert B == Q(617333,139230) and a == Q(35,39) and v == Q(8,5)
    assert C == D*r**3 and 0 < V < Q(2,1000)
    assert I-7*V > 16*V > 0
    # Machin, then the exponential with a geometric majorant of the tail.
    def atan(x):
        base = sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(16))
        return base, base+x**33/33
    l,u = atan(Q(1,5))
    j,k = atan(Q(1,239))
    plo,phi = 16*l-4*k,16*u-4*j
    x = Q(8,5)
    elo = sum(x**i/factorial(i) for i in range(24))
    ehi = elo+x**24/factorial(24)/(1-x/25)
    mass = I-Q(17,3)*V
    c2 = A*B/(32*mass**2)
    assert Q(8985866,10**7)**2 < c2*(elo/phi)**2
    assert c2*(ehi/plo)**2 < Q(8985867,10**7)**2
    assert 2*Q(8985867,10**7) < Q(1797174,10**6)
    assert Q(5562,10000)*Q(1797174,10**6)+Q(1,40000) < Q(540,1000)*Q(1851153,10**6)
    assert Q(540,1000)*Q(1851153,10**6)+Q(1,3000)+Q(1,25000) < 1
    assert 2*Q(5562,10000)*Q(899,1000) > 1
    print("A B I V:", *(round(float(x),12) for x in (A,B,I,V)))
    print("coefficient in (0.8985866, 0.8985867)")


def profiles(t):
    if t <= 1:
        f = sqrt(t)*(float(T)+sum(float(c/(i-Q(1,2)))*(1-t**float(i-Q(1,2)))
                                  for i,c in y.items()))
        G = sum(float(c)*t**float(i) for i,c in g.items())
    else:
        f = sqrt(t)*(float(C)/2*(t**-2-float(r**-4))
                     -2*float(D)*(1/sqrt(t)-1/float(r)))
        G = float(v)
    assert f >= -1e-12 and 0 <= G <= 1.600000000001
    return f, (float(v)+G)/2, (float(v)-G)/2


def stress():
    # The common singular-series product is truncated from above. Thus
    # exceeding the finite cap with this enlarged S is a conservative test.
    from check_li_liu_wall import tables
    ranks = (17,23,31,47,71,101,151,211,307)
    limit = ranks[-1]**2+2*ranks[-1]
    prime, lam = tables(limit)
    singular = [1.]*(limit+1)
    for p in range(3,limit+1):
        if prime[p]:
            for m in range(p,limit+1,p):
                singular[m] *= (p-1)/(p-2)
    common = 2*prod(1-1/(p-1)**2 for p in range(3,limit+1) if prime[p])
    worst = (0,0,0)
    cases = exceed = empty = 0
    for p in ranks:
        base = [(n,*profiles(n/p)) for n in range(3,int(b*p)+1) if lam[n]]
        low = 2*p
        while low**3 < p**5:
            low += 2
        for N in range(low,p*p+1,2):
            assert 5*b*p < N
            K = log(N)/log(p)
            cap = 4*K*common*singular[N]*p*float(V)
            main = common*singular[N]*p*(float(I)-(4*K-1)*float(V))
            tail = minus = plus = 0.
            count = 0
            for n,f,m,h in base:
                if gcd(N,n)>1:
                    continue
                w = f*lam[n]
                if n<=p:
                    minus += w*m*lam[N-n]
                    count += prime[n]*prime[N-n]
                else:
                    assert h == 0
                    tail += w*m*lam[N-n]
                plus += w*h*lam[N+n]
            R = plus-(minus+tail)+main+cap
            assert abs((R+tail-cap)-(plus-minus+main)) < 1e-8
            cases += 1
            empty += not count
            exceed += tail > cap+main/40000
            worst = max(worst,(tail/cap,p,N))
    print("cases, no small prime pair, exceedances of finite tail budget:", cases, empty, exceed)
    print("largest finite tail/cap, rank, height:", worst)


if __name__ == "__main__":
    exact()
    stress()
