"""Exact rational certificate for the analytic transfer in sieve05-semiprime-bt.
The analytic inputs (Iwaniec sieve, Xi--Zheng local trace estimates) are not
replaced by finite computation.
"""
from fractions import Fraction as F
from itertools import product, permutations
from math import factorial, ceil, gcd
import cmath

C=F(".071"); V=F(".00532699111")
H0=F(".02408")
A=F(1,2)+H0; B=F(1,2)+C
orders=(3,4,5)

def nu_profile(t,nu):
    lam=F(2)-F(2,nu)
    return min((1-t*(F(3,2)+F(1,4*nu)))/lam,
               (F(1,2)-t*(F(1,2)+F(1,2*nu)))/lam,t/4)

# q^1/4 restriction inactive on our entire compact interval: the first two
# arguments decrease with t, and their min at A is < A/4.
for nu in orders:
    assert nu_profile(A,nu)<A/4
    assert F(".071")<nu_profile(B,nu) or nu!=3
n=lambda t:max(nu_profile(t,nu) for nu in orders)
assert n(A)<F(".12") and n(B)>F(".07")
# All inequalities hold on the compact interval by monotonicity or simple
# explicit endpoints (not mere tests). In the raw bound use n<=.12.
assert F(".3")+2*F(".12")+F("2.5")*B<=F("1.9675")
assert F("1.75")+2*F(".12")==F("1.99")
assert 4*F(".12")<A
assert C<F(".3")
assert (1-A)+F(".12")<F(".60")

def profile(t):
    return min(8/(6-7*t),2/(1-t+n(t)))

# Exact upper integral via monotone cap and linear cell weights.
step=F(".00001")
scale=10**20
acc=0
assert ((C-H0)/step).denominator==1
for j in range(1,int((C-H0)/step)+1):
    b=H0+j*step; a=b-step
    z=profile(F(1,2)+b)*(b-a)*(C-(a+b)/2)*scale
    acc += -(-z.numerator//z.denominator)
tail=F(acc,scale)
mean=C*H0-H0**2/2
w=V-tail
threshold=F(".001422")
grid=F(".001421")
assert w>threshold and threshold/F("1.0005")>grid>mean
print("h",float(H0),"tail upper",float(tail),"W strict lower",float(w),
      "mean",float(mean),"target",float(threshold),"grid",float(grid),
      "fixed exponent",float(2*H0),"moving exponent",float(F(6,5)*H0))
print("profile n endpoints",n(A),n(B),"strict small-M'.3 / nonunit slack",.0325,.01)

# Test the all-even CRT combinatorics exhaustively on a deliberately small
# example; pairing upper bound is analytical and extends to every nu.
def even_mod(tup,mod):
    cnt={}
    for k in tup:
        key=k%mod
        cnt[key]=cnt.get(key,0)+1
    return all(v%2==0 for v in cnt.values())
pairings=lambda nu: factorial(2*nu)//(2**nu*factorial(nu))
for p,r,K in [(3,17,5),(5,19,7),(7,23,3),(11,29,6)]:
    T=tuple(k for k in range(-K,K+1) if k and gcd(k,p*r)==1)
    for nu in [2,3]:
        # signed interval [-K,K], and r>2K
        assert r>2*K
        count_p=count_r=0
        for tup in product(T, repeat=2*nu):
            ep=even_mod(tup,p)
            er=even_mod(tup,r)
            assert er==even_mod(tup,2*K+1)
            count_p+=ep;count_r+=er
        assert count_p<=pairings(nu)*(len(T)*(1+2*K//p))**nu
        assert count_r<=pairings(nu)*len(T)**nu
        print("parity diagonals",p,r,K,nu,count_p,count_r)

# Finite CRT identity and Ramanujan exception check (roundoff tolerance only).
def kloost(a,b,q):
    return sum(cmath.exp(2j*cmath.pi*((a*t+b*pow(t,-1,q))%q)/q)
       for t in range(q) if gcd(t,q)==1)
for p,r in [(3,11),(5,13),(7,17)]:
    q=p*r
    rinv=pow(r,-1,p);pinv=pow(p,-1,r)
    for k in range(-8,9):
        if k==0 or k%r==0:continue
        for u in range(q):
            z=kloost(k,u,q)
            crt=kloost(k*rinv,u*rinv,p)*kloost(k*pinv,u*pinv,r)
            assert abs(z-crt)<1e-10
            if k%p==0:
                assert abs(z)<=2*r**.5*gcd(p,u)+1e-10
            else:
                assert abs(z-kloost(1,k*u,q))<1e-10
print("CRT finite checks passed")
