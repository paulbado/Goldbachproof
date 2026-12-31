"""Claude audit of ChatGPT comment 8261190776 on #170: brute-force check of the sharpened
mixed Selberg coefficient |Q_r| <= G^-1 prod g_p(3-g_p) <= G^-1 prod 6/p, the one-prime
formula, and tau^11 <= d_2048 on prime powers.  Exact rationals; Q_r computed from its
DEFINITION sum_{a,b<=z, r|[a,b]} lambda_a lambda_b alpha([a,b]), lambda from the Selberg
optimum (orthogonal basis), independently of the tensor formula."""
from fractions import Fraction as F
from itertools import combinations
from math import comb, lcm, prod
def sqf_divs(ps,z):
    out=[1]
    for p in ps:
        out+= [d*p for d in out if d*p<=z]
    return sorted(out)
def run(ps,v,z):
    al={p:(F(1,p) if v%p==0 else F(1,p-1)) for p in ps}
    g={p:al[p]/(1-al[p]) for p in ps}
    D=sqf_divs(ps,z)
    gd=lambda d: prod((g[p] for p in ps if d%p==0),start=F(1))
    G=sum(gd(d) for d in D)
    # lambda_a: L = G^-1 sum_d Y_d, Y_d = prod (al-X)/(1-al); expand in X_a
    lam={a:F(0) for a in D}
    for d in D:
        pd=[p for p in ps if d%p==0]
        for k in range(len(pd)+1):
            for S in combinations(pd,k):
                a=prod(S,start=1)
                c=prod((al[p]/(1-al[p]) for p in pd if p not in S),start=F(1))*prod((F(-1)/(1-al[p]) for p in S),start=F(1))
                lam[a]+=c/G
    assert lam[1]==1
    alpha=lambda k: prod((al[p] for p in ps if k%p==0),start=F(1))
    worst=F(0); n=0
    for k in range(1,len(ps)+1):
        for R in combinations(ps,k):
            r=prod(R)
            Q=sum(lam[a]*lam[b]*alpha(lcm(a,b)) for a in D for b in D if lcm(a,b)%r==0)
            b1=prod((g[p]*(3-g[p]) for p in R),start=F(1))/G
            b2=prod((F(6,p) for p in R),start=F(1))/G
            assert abs(Q)<=b1<=b2, (ps,v,z,R,Q,b1,b2)
            if k==1:
                p=R[0]; Gex=sum(gd(d) for d in D if d%p and d*p<=z)
                assert Q==-g[p]*(1+g[p])*Gex/G**2
            if b2: worst=max(worst,abs(Q)/b2)
            n+=1
    return n,worst
tot=0; W=F(0)
for ps in [[3,5,7],[3,5,7,11],[5,7,11,13],[3,7,11,13],[3,5,7,11,13]]:
    for v in [1,15,105,7,11]:
        for z in [1,3,8,20,40,100,300,1000,5000]:
            n,w=run(ps,v,z); tot+=n; W=max(W,w)
print('cases',tot,'worst |Q|/(G^-1 prod 6/p)',float(W))
for a in range(1,60): assert (a+1)**11<=comb(a+2047,2047)
print('tau^11<=d_2048 on p^a, a<60: ok')
