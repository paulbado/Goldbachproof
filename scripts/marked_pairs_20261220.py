"""Remove the exact fourth layer. Directed budgets for marked semiprimes."""
from contextlib import redirect_stdout
from io import StringIO
from math import isqrt

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

with redirect_stdout(StringIO()):
    from residual_band_20261220 import Q, K0, U, PU, prefix, C, up, fmt, level, cuts, gains

row = [125,117,112,108,105,105,100,95,91,86,82,79,75,72,69]
g = 18000


def layers(above):
    n = 15*g
    old = [0]*g+[C]*(n+1-g)
    out = {}
    for j in range(2,5):
        new = [0]*(n+1)
        for i in range(j*g+1,n+1):
            r = i-g
            inc = up(old[r],r-1) if above else old[r-1]//r
            new[i] = new[i-1]+inc
        old = out[j] = new
    return out


low, high = layers(False), layers(True)
rl, rh = {}, {}
for j in range(2,5):
    rl[j] = Q(sum(low[j][1000*g//b] for b in row),30*C)
    rh[j] = Q(sum(high[j][up(1000*g,b)] for b in row),30*C)
    print("exact layer",j,fmt(rl[j],False),fmt(rh[j]))


def signed_integral(k):
    # Start the first gain at t=3K/10. The value there matches 1-t.
    edges = [Q(3,10)]+cuts[1:]
    pieces = [(Q(1,2),3*k/10,Q(1),Q(1))]
    assert level(k,3*k/10,gains[0]) == 1-3*k/10
    for left,right,line in zip(edges,edges[1:],gains):
        l,r = k*left,min(Q(1),k*right)
        if r>l:
            pieces.append((l,r,level(k,Q(0),line),Q(1,2)-Q(line[1],line[2])))
    area = width = Q(0)
    for left,right,a,slope in pieces:
        for i in range(int(30*left),min(30,int(30*right)+1)):
            l,r = max(left,Q(i,30)),min(right,Q(i+1,30))
            if l>=r:
                continue
            y = Q(1000,row[i-15])
            hi,lo = y*(a-slope*l),y*(a-slope*r)
            assert 2<lo<hi<=10
            area += (prefix(U,PU,hi)-prefix(U,PU,lo))/slope
            width += r-l
    assert width == Q(1,2)
    return area


def absolute(k,t):
    a = min((k+1-3*t)/18,(2*k+2-5*t)/66,(k-1)/24,(5*k-1-8*t)/66)
    return max(1-t,(5-k-2*t)/6+max(Q(0),a,(2*t-k)/18))


def trim(k,cap,sigma):
    # Upper bound on discarded triple and edge reference. The two edge strips
    # are charged in full, even where already covered by the first sum.
    n = 1200
    total = 0
    for i in range(n//2+1,n+1):
        u = min(cap,absolute(k,Q(i,n))-sigma)
        assert u>Q(max(row),1000)>sigma
        total += high[3][up(g*u.denominator,u.numerator)]
    ends = sum(high[j][up(1000*g,b)] for b in (row[0],row[-1]) for j in (2,3))
    return Q(total,C*n)+Q(ends,10000*C)


A = 3000
losses = {j:signed_integral(Q(j,A))-Q(j-1,A)+Q(1,2)
          for j in range(5*A//3+1,2*A+1)}
margin = rl[2]+rl[3]-max(losses.values())
print("max loss",fmt(max(losses.values())),"through 4",fmt(margin+rl[4],False),
      "through 3",fmt(margin,False))
assert margin>Q('.07023')
assert margin+rl[4]>Q('.45250')
assert rh[4]<Q('.38231')
print("K=5/3 loss",fmt(signed_integral(K0)-K0+Q(1,2)))
for top,cap,sigma in [(Q('1.8'),Q('.28'),Q('.03')),
                      (Q('1.9'),Q('.29'),Q('.02')),
                      (Q(2),Q('.30'),Q('.005'))]:
    values = []
    for block in range(101,int(60*top)+1):
        k = Q(block,60)
        net = rl[2]+rl[3]-max(losses[j] for j in range(50*(block-1)+1,50*block+1))
        cost = trim(k,cap,sigma)
        values.append((net-cost,k,cost))
    value,k,cost = min(values)
    assert value > {Q("1.8"):Q(".00596"),Q("1.9"):Q(".01379"),Q(2):Q(".00314")}[top]
    print("K <=",top,"cap",cap,"level",sigma,"net",fmt(value,False),
          "worst cell ending at",k,"cost there",fmt(cost))


def check_identity():
    # Small examples include repeated primes. Use a low artificial lower
    # cutoff and large cap so that even very small examples exercise the map.
    for P in (120,270,511):
        prime = [n for n in range(2,P+1) if all(n%a for a in range(2,isqrt(n)+1))]
        triples = [(p,r,s) for p in prime for r in prime if p<=r and p*r*r<=P
                   for s in prime if r<=s and p*r*s<=P]
        assert len(set(p*r*s for p,r,s in triples))==len(triples)>0
        for N in (P*P-1,P*P-2,P*P-6):
            for q in prime:
                if q*q<=P:
                    continue
                for p,r,s in triples:
                    assert p<q
                    assert ((N-p*r*s)%q==0)==((N*pow(p,-1,q)-r*s)%q==0)
    print("finite marked identities passed")


check_identity()

def check_projection():
    """Test the Ramanujan projection with exact inner products."""
    def mobius(n):
        out = 1
        for p in range(2,n+1):
            if n%p == 0:
                n //= p
                if n%p == 0:
                    return 0
                out *= -1
        return out

    from math import gcd, lcm
    for D in (5,12,19,33):
        moduli = [j for j in range(1,D+1) if mobius(j)]
        phi = {d:sum(gcd(a,d)==1 for a in range(1,d+1)) for d in moduli}
        lam = {a:sum(Q(mobius(d)*a*mobius(d//a),phi[d])
                     for d in moduli if d%a==0) for a in moduli}
        # Exact uniform expectation on a common multiple of the moduli.
        for l in moduli:
            assert sum(v/lcm(a,l) for a,v in lam.items()) == int(l==1)
        assert sum(x*y/lcm(a,b) for a,x in lam.items() for b,y in lam.items()) == lam[1]
        assert lam[1] == sum(Q(1,phi[d]) for d in moduli)
        assert lam[1] >= sum(Q(1,n) for n in range(1,D+1))
    print("divisor projection identities passed")


check_projection()
