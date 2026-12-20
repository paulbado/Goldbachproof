"""Directed witness for the global subtraction obstruction on exact triples."""
from contextlib import redirect_stdout
from io import StringIO

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

# Reuse the directed enclosures for log, Dickman rho and the primitive
# used in the probability law of conditional-marginals, section 2.
with redirect_stdout(StringIO()):
    from conditional_marginals_20261219 import N, S, K, A, lo, hi, I, J, U, L, up

assert K*3==5*N and 2*A==N and N%120==0
steps = [9734,6516,3982,1980,392,51,602,954,1189,1351,1466,1550,1612,1659,1694]
tilt = [(K-(16+i)*(N//30),K-(15+i)*(N//30),e)
        for i,e in enumerate(steps)]
normlo = sum(e*lo[2*h+2-N] for p,q,e in tilt for h in range(p,q))
normhi = sum(e*hi[2*h-N] for p,q,e in tilt for h in range(p,q))
assert 0 < normlo <= normhi

pair = []
for s in range(K-A,K):
    v = K-s
    ga = sum(e*max(0,I[q-v]-J[p-v+1]) for p,q,e in tilt)
    gb = sum(e*(J[q-v+1]-I[p-v]) for p,q,e in tilt)
    if s<3*A:
        lnlo,lnhi = L[2*s-N],U[2*s+2-N]
    else:
        lnlo,lnhi = L[2*N]-U[2*(s-N+1)],U[2*N]-L[2*(s-N)]
    pair.append((ga*s*S**2//(normhi*lnhi),up(gb*(s+1)*S**2,normlo*lnlo)))
amax = max(v for _,v in pair)
assert 1000*amax < 4993*S

mins = []
for i,e in enumerate(steps):
    low = 10*S
    for t in range(A+i*(N//30),A+(i+1)*(N//30),4):
        u = t+4
        a = t*e*lo[2*(K-t)]*S//normhi
        a += sum(pair[s-(K-A)][0]//(s+1-t)
                 for s in range(max(K-A,u+A),min(K,t+N)))
        low = min(low,a)
    mins.append(low)
assert 1000*min(mins) > 2245*S
print("Lower log intensities at scale",S,mins)
print("Upper pair multiplier at scale",S,amax)
