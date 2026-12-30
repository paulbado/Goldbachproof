# Checks for audit of f948a53 (ChatGPT, Wall II sprint AM, determinant-shell packing).
from fractions import Fraction as F
from itertools import product
from sympy import isprime, prevprime, primerange, factorint
import math

# 1. |cross-product| < 2NP for positions in [3,P], N > P (multilinear -> check vertices)
def maxcross(N,P):
    best=0
    for a,b,c,d in product([3,P],repeat=4):
        best=max(best,abs(N*(a+b-c-d)+c*d-a*b))
    return best
for P,K in [(10**4,5/3),(10**6,1.68),(101,1.67)]:
    N=int(P**K); assert maxcross(N,P) < 2*N*P, (P,K)
print("cross-product < 2NP at vertices: ok")

# 2. referee counterexample
P,N=13,166; q=(5,11); r=(7,13); ell=[[61,101],[89,23]]; v=[[3,1],[1,1]]
for i in range(2):
    for j in range(2):
        assert N-ell[i][j]==q[i]*r[j]*v[i][j] and isprime(ell[i][j])
assert 5*11*7*13==5005 and 2*N*P==4316 and v[0][0]*v[1][1]-v[0][1]*v[1][0]==2
print("referee counterexample: ok")

# 3. deficits certificate
assert all(isprime(x) for x in (359,353,349,347)) and prevprime(349)==347
assert 347*53==18391 and 18391-(18352-3)==42
print("finite certificate 347*53 gap 42: ok")

# 4. exponents of section 3
d=lambda s: max(0,2.68-2*s)
for s in [1.295+i*0.0005 for i in range(93)]:
    for u in [0.501+j*0.0005 for j in range(400)]:
        if u> s-0.705: continue
        e=(u+s+d(s)+0.015)/2
        assert e<=0.996+1e-12,(s,u,e)
        assert s-u<=0.840+1e-12
        assert 1.68-s<=0.385+1e-12 and u>0.5   # v<=P^.385<sqrt P<q  => A!=B
print("exponent <= .996, R<=P^.840, v<=P^.385: ok; max delta =",round(d(1.295),3))

# 5. areas and counts (exact)
a,b=F('1.295'),F('1.341')
area=((b-F('.705')-F('.501'))**2-(a-F('.705')-F('.501'))**2)/2
assert area==F('.005152')
dens=F('.875')/(F('.146')*F('.119'))
cm=dens*area; c0=dens*F('.0074095')
print("D_minus area",area,"count",cm,float(cm),"; D count",c0,float(c0),"; total",float(cm+c0))
assert cm==F(322,1241) and c0==F(203,544)
# insert box is u in[.501,.647], s in[1.295,1.414] (PR #154 Add. 13); D_minus inside it
assert b-F('.705')<=F('.647')

# 6. identity (3) on random integer data
import random
for _ in range(1000):
    q,qp,r=random.choice([101,103,107]),random.choice([109,113]),random.randint(2,999)
    v0,vp0,vr,vpr=[random.randint(1,50) for _ in range(4)]
    Nn=10**7; lr=Nn-q*r*vr; lpr=Nn-qp*r*vpr
    dd=vr*vp0-vpr*v0; A=qp*vp0; B=q*v0
    assert A*lr-B*lpr+q*qp*dd*r==(A-B)*Nn
    g=math.gcd(vr,vpr); assert dd%g==0
print("identity (3) and gcd | d: ok")

# 7. small-P diagnostic: genuine D_minus edges and q-pairs with >=2 common r
def scan(P,step=2):
    lo,hi=math.ceil(P**(5/3)),int(P**1.68)
    lo+=lo%2; L=math.log(P); pr=list(primerange(3,P+1))
    edges=pairs=0
    for N in range(lo,hi+1,step):
        nb={}
        for l in pr:
            f=factorint(N-l); ps=sorted(f)
            for x in ps:
                for y in ps:
                    if x>=y: continue
                    u=math.log(x)/L; s=math.log(x*y)/L
                    if .501<=u<=.647 and 1.295<=s<=1.341 and u<=s-.705:
                        edges+=1; nb.setdefault(x,set()).add(y)
        qs=list(nb)
        for i in range(len(qs)):
            for j in range(i+1,len(qs)):
                if len(nb[qs[i]]&nb[qs[j]])>=2: pairs+=1
    return edges,pairs
for P in (101,151,251,401):
    print("P",P,"edges,two-common-neighbour q-pairs:",scan(P))
