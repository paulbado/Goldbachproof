from fractions import Fraction as Q
from math import factorial
# Uniform construction for arbitrary fixed 4e-22 < beta <= 0.001.
k=Q(5,3); beta=Q('.001')
q0,q1,r0,r1,z0,z1=map(Q,('.78','.7801','.82','.8201','.0055','.00551'))
smin=k-beta-q1-r1-11*z1
smax=k-q0-r0-11*z0
wmin=k-q1-r1
wmax=k-q0-r0
assert smin>Q('.0048')>beta
assert smax<Q('.0063')
assert Q('.0004')<wmin<wmax<Q('.147')
assert Q('.025')*wmin>beta
assert beta<Q('.003675') and r1<Q('.9991')
assert (q1-q0)/(2*q1)>Q(1,20000)
assert (r1-r0)/(2*r1)>Q(1,20000)
assert (z1-z0)/(2*z1)>Q(1,1200)
# Maximal leftover exponent (drop beta for conservative upper).
a=k-r0; b=r1
gamma=(a+b)/2+a/6
assert gamma<Q('.9745')<1-beta
c=Q(1,4*20000**2*1200**11*factorial(12))
print('min/max last factor exponents',float(smin),float(smax))
print('w band',float(wmin),float(wmax),'leftover exponent',float(gamma))
print('construction c0=',c,'repetition exponent at beta=.001',float(1-beta))
# Toy finite test: real prime labels, fixed growing-residual *analogue*
# and common residual template; r=0 instead of r=12, not a test of the
# asymptotic exponent slabs.
from sympy import primerange,isprime
P=1000003; d=3
ql=[q for q in primerange(50000,61000) if isprime(q+2)]
rl=[r for r in primerange(62000,69000) if isprime(r+2)]
found=None
for q in ql:
    for r in rl:
        ns=[d*q*r,d*q*(r+2),d*(q+2)*(r+2),d*(q+2)*r]
        span=max(ns)-min(ns)
        if span>P-2000 or not (P**(5/3)<min(ns)<2*P**(5/3)): continue
        for e in range(3,2000,2):
            N=max(ns)+e
            ls=[N-n for n in ns]
            if all(3<=l<=P and isprime(l) for l in ls):
                found=N,q,r,ls,ns
                break
        if found:break
    if found:break
assert found
N,q,r,ls,ns=found
assert N%2==0 and len(set(ls))==4
assert ns[0]*ns[2]==ns[1]*ns[3]
print('finite toy four-cycle P,N,q,r,labels=',P,N,q,r,ls)
