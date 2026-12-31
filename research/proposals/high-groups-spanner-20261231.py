"""Exact arithmetic verification of extension to high-score groups and
position/covariance transfer. No third-party libraries."""
from fractions import Fraction as F
from math import isqrt
# Uniform K strip [5/3,42/25]; choose j by s and K.
K0,K1=F(5,3),F(42,25)
s0,s1,s2=F(14925,10000),F(14999,10000),F(79,50)
eps=F(1,10000)
tmax=F(9991,10000)
delta=F(1,3000)
gamma=F(14999,15000)
assert 3*(K1-s0)-(K1-1) <= -eps
assert 4*(K1-((3*K1+1)/4+eps))-(K1-1)==-4*eps
assert 6*(K1-s2)-(K1-1) <= -eps
assert 2*s1/3==gamma
assert 5*s2/8<gamma
assert F(7,12)*K1<gamma
assert tmax<gamma
assert (3*K1+1)/4+eps<s2
# Exact grid lower PD(A) mass in retained complementary groups at K0.
D,Q=2400,10**14
h=93*D//100
G={(g,k):0 for g in (10,11,12) for k in (3,4,6)}
for i in range(D//2,D):
    for j in range(i+1,D):
        if 3000*(i+j+2)>(5000-1)*D: break
        if 10000*(j+1)>9991*D: break
        w0=min(i,h)+min(j,h)-h
        w1=min(i+1,h)+min(j+1,h)-h
        if D*9>=16*w0 or 16*w1>12*D: continue
        if (i+j+2)*10000<=14999*D: k=3
        elif (i+j)*10000>=15001*D and (i+j+2)*50<=79*D: k=4
        elif (i+j)*50>=79*D: k=6
        else: continue
        g=(16*w1+D-1)//D
        if g not in (10,11,12) or 16*w0<=(g-1)*D: continue
        G[g,k]+=3*Q*(3*i>=2*D)//(D*(j+1))
        G[g,k]+=3*Q*(3*j>=2*D)//(D*(i+1))
print('lower PD masses by group and cycle half-length (units 1e-14)')
for g in (10,11,12):
    print(g, [G[g,k] for k in (3,4,6)],sum(G[g,k] for k in (3,4,6)))
M=sum(G.values())
print('total',M, '/',Q)
assert F(M,Q)>F(21,100)
# log2 interval: atanh sum for argument 1/3.
r=F(1,3)
lo=2*sum(r**(2*k+1)/(2*k+1) for k in range(12))
hi=lo+2*r**25/(25*(1-r*r))
assert lo>F(2,3) and hi<F(7,10)
# Conditional covariance for uniform x in [0,1], centered.
# |position residual| <=12 P^{-2/3} < 1/1200 for P>=4^6000.
# Cov(x_e,Y) >= Var(x_e)-sqrt(Var(x_e)*Var(error))
# >= 1/12 - (1/sqrt(12))*eta >= 1/12-eta/2.
assert (F(1,12)-F(1,2400))/11>F(3,400) # .0075
assert (F(1,13)-F(1,2400))/11>F(1,150)
# Previous actual C4: refutes exact additive row equality; in group 11.
P,N=1000003,10119771550
q=(28097,28099)
r=(120047,120049)
ell=(889873,721291,169591,997)
def prime(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))
assert all(prime(p) for p in (P,)+q+r+ell)
assert all(q[i]*r[j]*3==N-ell[2*i+j] for i in range(2) for j in range(2))
assert all(x*x>P and x<=P for x in q+r)
assert N**3>=P**5 and N**25<=P**42
assert all((q[i]*r[j])**2000>P**3110 for i in range(2) for j in range(2)) # s>1.555
assert all((q[i]*r[j])**2000<=P**3235 for i in range(2) for j in range(2)) # s<=1.6175
assert all(x**100 < P**93 for x in q+r) # no clipping
assert ell[0]+ell[3]-ell[1]-ell[2]==-12
assert abs(ell[0]+ell[3]-ell[1]-ell[2])*N<=4*P*P
assert (N-ell[0])*(N-ell[3])==(N-ell[1])*(N-ell[2])
print('all exact checks passed')
