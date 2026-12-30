"""Two-window factorial obstruction, PR 139. Run with Python 3, assertions enabled.
The proof uses rational arithmetic. The optional test also checks H exactly. The table specifies a linear
system, with the last column fixing free variables in units of 10**(-12).
"""
from fractions import Fraction as Q
from math import comb, factorial
from itertools import product, combinations

if not __debug__:
    raise RuntimeError("Run without -O")
table = [
    (3, (7, 39), 76726093771),
    (3, (7, 41), 126725648212),
    (3, (10, 38), 4340347651),
    (3, (11, 37), 101140887208),
    (3, (12, 36), 7777723039),
    (3, (13, 35), 130485038335),
    (3, (14, 34), 5985742974),
    (3, (15, 33), 2858532781),
    (3, (16, 32), 92706711999),
    (3, (17, 31), 114316827680),
    (3, (18, 24), 2443989041),
    (3, (18, 29), 66814584976),
    (3, (20, 28), 28294840584),
    (3, (22, 26), 88903525142),
    (3, (23, 25), 85119228838),
    (4, (7, 7, 33), 31361686559),
    (4, (7, 8, 32), 13097561819),
    (4, (7, 9, 31), 8614893849),
    (4, (7, 10, 30), 6280011958),
    (4, (7, 18, 21), 21458054052),
    (4, (8, 15, 18), 2468509494),
    (4, (9, 18, 18), 4106137467),
    (4, (6, 20, 34, 38), 13633890814),
    (4, (6, 21, 34, 37), 61225101742),
    (4, (6, 24, 33, 35), 18719287101),
    (4, (7, 20, 34, 37), 21400281801),
    (4, (7, 24, 33, 34), 60480712899),
    (4, (8, 15, 36, 39), 68154767314),
    (4, (8, 15, 37, 38), 55595232686),
    (4, (8, 25, 30, 35), 8981770847),
    (4, (8, 27, 29, 34), 21088735669),
    (4, (8, 27, 30, 33), 32086699429),
    (4, (8, 27, 31, 32), 34092794055),
    (4, (9, 14, 36, 39), 132000000000),
    (4, (9, 26, 28, 35), 33855348505),
    (4, (9, 27, 28, 34), 11320426562),
    (4, (9, 29, 30, 30), 20824224932),
    (4, (10, 11, 38, 39), 37494992177),
    (4, (10, 12, 37, 39), 11109043818),
    (4, (10, 12, 38, 38), 88855281052),
    (4, (10, 13, 37, 38), 17730905972),
    (4, (10, 28, 30, 30), 24809776981),
    (4, (11, 12, 36, 39), 30161493531),
    (4, (11, 26, 29, 32), 5225381065),
    (4, (12, 19, 32, 35), 22181873907),
    (4, (16, 25, 26, 31), 163725223),
    (4, (16, 25, 28, 29), 28378806412),
    (4, (18, 20, 27, 33), 34251315140),
    (4, (19, 21, 28, 30), 10356875476),
]

def logs(x):
    assert 1<=x<=2
    v=(x-1)/(x+1)
    terms=24
    lo=2*sum((v**(2*j+1)/Q(2*j+1) for j in range(terms)),Q(0))
    return lo,lo+2*v**(2*terms+1)/((2*terms+1)*(1-v*v))
def exp_lo(x):
    return sum((x**j/Q(factorial(j)) for j in range(21)),Q(0))
H=sum((Q(1,k) for k in range(1,101)),Q(0))
glo=H-6*logs(Q(2))[1]-logs(Q(25,16))[1]-Q(1,200)
ghi=H-6*logs(Q(2))[0]-logs(Q(25,16))[0]-Q(1,200)+Q(1,120000)
x=2*ghi
assert 8*exp_lo(2*glo)>Q(2535,100)
assert 8*(exp_lo(x)+x**21/Q(factorial(21))/(1-x/22))<Q(254,10)
def I_bounds(t):
    if t<=2:return Q(0),Q(0)
    l,h=logs(t/2)
    c=4/t-2/t**2-Q(3,2)
    return l+c,h+c
def F_lower(s):
    t=min(s,Q(4))
    return Q(2535,100)/(s*s*(1-2*I_bounds(t)[0]))
# Interval endpoints are Fractions. All monomials have nonnegative arguments.
def scale(c, z):
    u,v = z
    return (c*u,c*v) if c>=0 else (c*v,c*u)

def add(z,w):
    return z[0]+w[0], z[1]+w[1]

zero = (Q(0),Q(0))
def total(zs):
    ans = zero
    for z in zs:
        ans = add(ans,z)
    return ans

def mon(i,j):
    return tuple(u**i*v**j for u,v in zip(A,B))

A = logs(Q(34,25))
B = logs(Q(10,9))
D = [(i,j) for i,j in product(range(9),range(3)) if 100*i+306*j < 850]
assert len(D)==18
P = {}
for i,j in D:
    P[i,j] = total(scale(Q((-1)**(a+b-i-j)*comb(a,i)*comb(b,j),
                             factorial(a)*factorial(b)), mon(a,b))
                   for a,b in D if a>=i and b>=j)
    assert P[i,j][0]>0
# Verify the inversion coefficient by coefficient, independently of A and B.
def fall(a,i):
    return comb(a,i)*factorial(i)
for i,j in D:
    for a,b in D:
        coeff = sum((-1)**(a+b-x-y)*comb(a,x)*comb(b,y)*fall(x,i)*fall(y,j)
                    for x,y in D if x<=a and y<=b)
        assert coeff == ((i,j)==(a,b))*factorial(a)*factorial(b)

def counts(t):
    return sum(v<8 for v in t),sum(v in (18,19) for v in t)

low = [*range(8,18), *range(20,25)]
groups = [(k,i,j) for k in [3,4] for i,j in D if i+j<k-1]
for k,t,_ in table:
    assert (k,*counts(t)) in groups and all(6<=i<50 for i in t)
    if len(t)==4:
        assert k==4 and sum(t)==98 and sum(counts(t))<=1
    else:
        assert len(t)==k-1 and sum(max(7,i)+1 if i!=18 else 20 for i in t)<=50
        assert 6 not in t and 19 not in t
assert all(8*i+20*j<=64 for i,j in D)
# Equality system. Full rows and free rows must share the same group totals.
matrix = [[Q((k,*counts(t))==g) for k,t,_ in table] for g in groups]
rhs = [P[i,j] for k,i,j in groups]
for i in low:
    matrix.append([Q(t.count(i)) for _,t,_ in table])
    rhs.append(scale(2,logs(Q(i+1,i))))

pivots = []
for col in range(len(table)):
    r = len(pivots)
    s = next((s for s in range(r,len(matrix)) if matrix[s][col]),None)
    if s is None:
        continue
    matrix[r],matrix[s] = matrix[s],matrix[r]
    rhs[r],rhs[s] = rhs[s],rhs[r]
    c = 1/matrix[r][col]
    matrix[r] = [c*x for x in matrix[r]]
    rhs[r] = scale(c,rhs[r])
    for s in range(len(matrix)):
        if s!=r and matrix[s][col]:
            c = -matrix[s][col]
            matrix[s] = [x+c*y for x,y in zip(matrix[s],matrix[r])]
            rhs[s] = add(rhs[s],scale(c,rhs[r]))
    pivots.append(col)
assert len(pivots)==len(matrix)
w = [(Q(x,10**12),)*2 for _,_,x in table]
for r,col in enumerate(pivots):
    assert all(matrix[r][j]==(j==col) for j in pivots)
    w[col] = add(rhs[r],total(scale(-a,w[j]) for j,a in enumerate(matrix[r]) if j!=col))
assert min(x for x,y in w)>Q(1,10000)
assert all(abs(x-Q(z,10**12))<Q(1,10**8) and y-x<Q(1,10**18)
           for (x,y),(_,_,z) in zip(w,table))

def use(i,full=False):
    return total(scale(t.count(i),weight) for (_,t,_),weight in zip(table,w)
                 if not full or len(t)==4)[1]

res = [use(i,True)*(i+1)/2 for i in low]
res += [use(i,True)*(i+1)*A[1]/P[1,0][0] for i in (6,7)]
res += [use(i,True)*(i+1)*B[1]/P[0,1][0] for i in (18,19)]
assert max(res)<Q(991,1000)
# A final residual exponent in an all-marked prefix can lie below 1/2.
assert 17/A[0]<56 and Q(100,18)/B[0]<56
tail = 2*56*sum(P[i,j][1] for i,j in D if 8*i+20*j>50)
print("tail density bound",float(tail))
ratios = []
for i in range(25,50):
    s = Q(17*(50-i),100)
    cap = 2*min(10,F_lower(s))/Q(i+1,100)
    ratios.append((100*use(i)+tail)/cap)
print("max high ratio",float(max(ratios)),"max uniform share",float(max(res)))
assert max(ratios)<Q(99,100)
seven = sum(P[i,j][0] for i,j in D if i+j<=2)*sum(P[i,j][0] for i,j in D if i+j<=3)
print("mass at degree seven >=",float(seven))
assert seven>Q(9906,10000)
# All profiles use at least seven entries. Test one off-window pair.
model = total(scale(t.count(9)*t.count(14),weight)
              for (_,t,_),weight in zip(table,w))[0]
s = 17*(Q(499,1000)-Q(27,100))
upper = 2*logs(Q(10,9))[1]*logs(Q(15,14))[1]*Q(254,10)/(s*s*(1-2*I_bounds(s)[1]))
print("pair, model lower / sieve upper",float(model),float(upper))
assert model>Q(13199,100000) and upper<Q(27787,1000000)

for _,t,_ in table:
    assert all(i+j<=23 for i,j in combinations([v for v in t if v in low],2))
assert model-upper>Q(1042,10000)
assert tail<Q(33,1000) and max(ratios)<Q(985,1000)

assert F_lower(Q(374,100))>2
print(len(table),"patterns,",len(pivots),"pivots. OK")

# Optional arithmetic diagnostic. H uses a floating log, checked independently
# against the same rational log series. No inference from finite ratios.
def diagnostic():
    from math import isqrt, log
    from bisect import bisect_right
    from collections import Counter
    limit=24_000_000
    bound=10000
    primes=[]
    for p in range(2,bound+1):
        if all(p%v for v in primes if v<=isqrt(p)):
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
    for N in range(11_000_002,limit+1,40000):
        H=int(N/log(N)**3)
        e=N.bit_length()-1
        lo,hi=add(scale(e,logs(Q(2))),logs(Q(N,2**e)))
        assert H<=N/hi**3 and N/lo**3<H+1 and H<bound
        for m in (3,7):
            if N%m==0:continue
            for ell in primes[bisect_right(primes,H//2):bisect_right(primes,H)]:
                if (N-ell)%m:continue
                q=(N-ell)//m
                r=N-q
                f,g=factors(q),factors(r)
                if len(set([ell]+f+g))!=1+len(f)+len(g):continue
                if any(p**17<2*N for p in f+g):continue
                stats['rows']+=1
                stats['degree>=7']+=int(len(f)+len(g)>=7)
                for fs,a in [(f,N),(g,(1-m)*N)]:
                    for p in fs:
                        if not N**9<p**100<=N**10:continue
                        for v in fs:
                            if N**14<v**100<=N**15:
                                stats['9,14']+=1
                                assert (ell-a)%(p*v)==0 and (p*v)**100<=N**25
    print(dict(stats))

if __name__=="__main__":
    diagnostic()
