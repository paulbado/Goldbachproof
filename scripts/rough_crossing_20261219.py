"""Integer lower bound for the crossing-divisor reduction."""
from math import factorial, prod, isqrt
from itertools import combinations
if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")

def up(a,b):
    return -(-a//b)

# K and t cell endpoints, fixed point scale, mesh for rough counts.
A,B,U,n = 3000,10000,10**14,40000
D=6*A*B
# y=(9999/10000)d and z=d/200000.
# Gap S=(d-y)/z=20, so 2rho(19) <= 2/19!.
assert 2 * 199980 * 10000 * 6 * 10**6 < factorial(19)
g = [U]*(7*n+1)
for j in range(2*n+1,7*n+1):
    g[j] = g[j-1] + up(g[j-n],j-n-1)

margins=[]
for k in range(5*A//3+1,2*A+1):
    price=0
    for j in range(B//2+1,B+1):
        r=max(6*A*(B-j),5*A*B-k*B-2*A*j)
        # d=r/D at the upper endpoints.
        s=up(10000*n*D,9999*r)
        assert 2*n<=s<=7*n
        price += g[s]
    margins.append(((2*k-2-A)*(B//2)*U - A*price,k))

value,k=min(margins)
scale=A*B*U
print("lower before sieve error, K cell", value/scale,k/A)
assert value*10**6>260050*scale

# Group squarefree products above cutoff by their first crossing.
for N in range(2,6000):
    a=N
    divs=[]
    for p in range(2,isqrt(a)+1):
        if a%p==0:
            divs.append(p)
            while a%p==0: a//=p
    if a>1:divs.append(a)
    for y in [3,5,9,16,30,60]:
        group=[p for p in divs if p<=y]
        small=0
        crossing=0
        for m in range(len(group)+1):
            for f in combinations(group,m):
                e=prod(f)
                if e<=y:small+=(-1)**m
                elif e//min(f)<=y and min(f)==min(divs):
                    crossing+=(-1)**m
        assert int(not group)-small==crossing
print("finite crossing checks passed")

# Test the reassignment to the two balanced classes with several cutoffs.
def factors(v):
    a=[]
    for p in range(2,isqrt(v)+1):
        while v%p==0:
            v//=p
            a.append(p)
    if v>1:
        a.append(v)
    return a

for i in range(2,2500):
    ps=factors(i)
    distinct=sorted(set(ps))
    for x,y,z in [(2,3,1),(3,7,2),(6,10,3),(7,18,2)]:
        ref=int(min(ps)>y)
        test=0
        for j in range(len(distinct)+1):
            for f in combinations(distinct,j):
                a=prod(f)
                if a<=y and min(ps)>z:
                    ref-=(-1)**j
                if a<=x:
                    continue
                r=min(factors(i//a),default=i+1)
                if a>y and max(f)<=y and min(f)>z and a//min(f)<=x and r>=min(f):
                    test+=(-1)**j
                if a<=y and r>z and r*a>y and r<min(f):
                    test-=(-1)**j
        assert ref==test
print("balanced regrouping checked")
