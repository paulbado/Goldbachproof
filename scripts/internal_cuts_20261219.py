"""Outward bounds for the predicted pair masses and the two cut thresholds."""
from fractions import Fraction as F
from itertools import combinations
if not __debug__:
    raise RuntimeError("Enable assertions")
a = F(2671,2000)
k = F(5,3)
top = F('1.68')
# log 2 from the first nine terms of twice atanh(1/3).
y = F(1,3)
L = 2*sum(y**i/i for i in range(1,18,2)) + 2*y**19/(19*(1-y*y))
assert L<F('.694')

# For h<=.49, at fixed lower-part mass t, the bound on J_H/h is
# increasing in h. The subtracted numerator is increasing in t.
t0 = F('.35')
assert a*k/2>F('1.11')
assert F('.31') < F('1.11')*(t0-t0*t0/2) < F(1,3)
def gain(t):
    u = min(t, t0)
    return F('1.11')*(u*u/2-u**3/6)+F('.31')*(t-u)
cap = F('.49')
D = 10000
def bound(t):
    return t+F(1,D) - (t*t/2+t*gain(t))/cap
small = max(bound(F(i,D)) for i in range(int(cap*D)))
print('small-set ratio upper',float(small))
assert small < F('.18277')

# For h>.49, sort the lower bounds for the degrees at K=5/3.
# Scores are floored at scale S, reciprocal cell capacities rounded up.
N = 1200
S = 10**12
K = N*5//3
assert N%6==0 and K==k*N and 8013==6000*a
def w(i):
    return max(0,6000*N-8013*(K-i))
scores = []
for i in range(N//2,N):
    b = 6000*N-8013*(K-i)-w(i)
    x = sum(S*max(2000*N,b+8013*j-w(j))//(6000*N*(j+1))
            for j in range(N//2,min(N,K-i-1)))
    scores.append((x,i))
scores.sort()
s = total = 0
minimum = F(1)
stop = 204*S//1000
assert L-cap < F(stop,S)
for x,i in scores:
    mass = min(stop-s,-(-S//i))
    total += mass*x
    s += mass
    gap = F(total,s*S)-F(s,2*S)-a*(top-k)*L
    minimum = min(minimum,gap)
    if s==stop:
        break
print('missing-set ratio lower',float(minimum))
assert s==stop and minimum > F('.19137')

# Costs from original_kernel_20261219 and deficit_core_20261219.
lam, kappa, ell = F('.42'), F('2.27'), F('.0008')
old = 1-F('.70779636')-F('.00085')-lam*L
assert old>F('.00022')
assert ell+kappa*F('.183') < lam
assert ell+kappa*F('.19') > lam
reserve = 1-F('.998592')-F('.00085')-ell*L
print('absolute, relative reserves',float(old),float(reserve))
assert reserve>F('.0000034')
assert ell>F('.000106')*F('7.535')
assert (lam+ell)/2>F('.0279')*F('7.535')

# All four-vertex subgraphs with two simultaneous weight functions.
# J has positive weight on each feasible pair. T is supported inside J.
V = tuple(range(4))
edges = list(combinations(V,2))
sub = [frozenset(u) for j in range(5) for u in combinations(V,j)]
h = {A:sum(F(1,i+2) for i in A) for A in sub}
J = {A:sum(F(i+j+1,(i+2)*(j+2)) for i,j in edges if {i,j}<=A and i+j<=4)
     for A in sub}
assert reserve - F('.000005')/4 > F('.000002')
initial = split = deleted = 0
for mask in range(1,1<<len(edges)):
    T = {A:sum(F(1+i+j,3) for t,(i,j) in enumerate(edges)
               if {i,j}<=A and i+j<=4 and mask>>t&1) for A in sub}
    for price,tau in [(F(1,5),F(1,4)),(F(3,5), F(1,5))]:
        val = {A:T[A]-price*h[A]-tau*J[A] for A in sub}
        if val[sub[-1]]<=0:
            continue
        initial+=1
        bins = [sub[-1]]
        while True:
            change = False
            for H in bins:
                for A in reversed(sub):
                    if A and A<H:
                        B = H-A
                        if len(B)==1 and val[A]>val[H]:
                            assert T[H]-T[A]<price*h[B]+tau*(J[H]-J[A])
                            bins.remove(H)
                            bins.append(A)
                            deleted+=1
                            change = True
                            break
                        if val[A]+val[B]>val[H]:
                            assert T[H]-T[A]-T[B]<tau*(J[H]-J[A]-J[B])
                            bins.remove(H)
                            bins.extend(U for U in (A,B) if val[U]>0)
                            split+=1
                            change = True
                            break
                if change:
                    break
            if not change:
                break
        assert sum(val[H] for H in bins)>=val[sub[-1]]
        for H in bins:
            for A in reversed(sub):
                if A<=H:
                    B = H-A
                    assert T[H]-T[A]-T[B]>=tau*(J[H]-J[A]-J[B])
                    if len(B)==1:
                        assert T[H]-T[A]>=price*h[B]+tau*(J[H]-J[A])
print('Finite checks passed, starts, splits and deletions',initial,split,deleted)
assert min(initial,split,deleted)>0
