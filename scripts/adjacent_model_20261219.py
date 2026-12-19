"""Rational lower and upper sums for the adjacent comparison and smooth model."""
from fractions import Fraction as Q
from contextlib import redirect_stdout
from io import StringIO

with redirect_stdout(StringIO()):
    from mean_obstruction_20261219 import T, D, K0, K1, a, b, g_bounds, log_bounds

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
alpha = Q('.954')
cut = int(T*alpha)
assert Q(cut,T)==alpha

# W'(k) exceeds the derivative of the span penalty, even at horizon 8.
left = Q(K0-a-cut,T)*Q(g_bounds(K1-a)[0],D)
right = Q(K1-b-cut,T)*Q(g_bounds(K1-b)[1],D)
assert left-right > Q(b,8*T)
def ordinary(k):
    lo=hi=0
    prev = g_bounds(k-b)
    for j in range(k-b+1,k-a+1):
        cur = g_bounds(j)
        lo += min(prev[0],cur[0])*(j-1-cut)
        hi += max(prev[1],cur[1])*(j-cut)
        prev = cur
    return Q(lo,T*T*D),Q(hi,T*T*D)

def J(k):
    return Q((k-cut)*b,T*T)-Q(b*b,2*T*T)

w0,w1=ordinary(K0)[0],ordinary(K1)[1]
print('ordinary first moment range',float(w0),float(w1))
print('ordinary lower bounds at 36, 8',float(w0-J(K0)/36),float(w0-J(K0)/8))
assert w1 < Q('.08630')
assert w0-J(K0)/36 > Q('.07835')
assert w0-J(K0)/8 > Q('.05588')

# G(k,h) is separately unimodal. Every rectangle minimizes at a corner.
def Glo(j):
    return min(T*log_bounds(T-j,max(T//2,k-T-j))[0]//(2*T-k)
               for k in (K0,K1))

total=0
count=0
prev=Glo(a)
for j in range(a+1,b+1):
    cur=Glo(j)
    total+=min(prev,cur)*(K0-cut-j)
    count+=min(prev,cur)
    prev=cur
lower=Q(total,D*T*T)
print('model first moment lower',float(lower))
print('model gap lower at 36',float(lower-J(K1)/36))
assert lower-J(K1)/36 > Q('.25318')
print('model listed count lower',float(Q(count,D*T)))
assert Q(count,D*T)>Q('.49')
# Elementary upper bounds log(1+x) <= x and log(2)<.694.
s,b0 = Q('.500001'),Q('.999998')
delete = 6*((2*s-1)+(1-b0)/b0)+Q('.00002')*Q('.694')+2*Q('.000001')
assert delete<Q('.000041')
assert lower-J(K1)/36-Q('.726')*delete>Q('.25315')
excess=2*(Q('.49')-delete)-6*Q('.03')/Q('.97')-Q('1.001')*Q('.694')
print('model middle incidence excess',float(excess))
assert excess>Q('.09')
assert Q('.09')/800>Q('.0001')
