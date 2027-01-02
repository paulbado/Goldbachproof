#!/usr/bin/env python3
"""Exact rational constants + seeded local combinatorial checks. No network."""
from fractions import Fraction as F
from math import factorial
from random import Random
K=F(5,3); h=F(1,2); a=F(379,1500); b=F(223,600)
C=F(161,1161); A=F(374,1000); B=F(490,1000)
d=F(46,10000); e=F(1,1000); M=23
assert A > max(b,h-a/2) and B<h and e<h-B
assert K//A == 4
# log bounds from atanh series with positive remainder.
def log_bounds(x,n=1000):
    assert x>=1
    if x==1:return F(0),F(0)
    # Reduce argument to [1,2], limiting cost and tail.
    if x>2:
        k=0
        while x>2:x/=2;k+=1
        l,u=log_bounds(x,32); l2,u2=log_bounds(F(2),32)
        return l+k*l2,u+k*u2
    z=(x-1)/(x+1); low=2*sum(z**(2*k+1)/F(2*k+1) for k in range(32))
    return low, low+2*z**65/(65*(1-z*z))
Llo,Lhi=log_bounds(B/A)
Tlo,Thi=log_bounds(a/e)
# Integrate unordered close pairs on x<=y<x+d, 1/1000 mesh in x.
# Actual density <= 2/((1-x-y)*x*y); rational cell majorants.
H=F(0)
for j in range(374,490):
    l=F(j,1000);r=F(j+1,1000)
    H += (r-l)*d*2/((1-min(2*B,2*r+d))*l*l)
G=d*(Llo-C-H)
Bmass=(G-e*Lhi)/(4*K)
tail=Thi**M/factorial(M)
Short=Bmass-tail
p=Short*A/K*factorial(M-1)*(e/K)**(M-1)
assert H<F(".062928353606")
assert G>F(".00031531934090")
assert Bmass>F(".00000677546208")
assert tail<F(".00000471980319")
assert Short>F(".00000205565889")
assert p>F("6.82445549e-57")
print("tall intensity",float(Llo),"pair cap",float(H))
print("nonmaximal exponent gaps",float(G),"bad row mass",float(Bmass))
print("BV factorial tail",float(tail),"short subset mass",float(Short),"early path stop lower",float(p))
# Verify deterministic greedy implication for random integer-grid partitions.
# In exact arithmetic this is no proof; proof is in note. Samples include
# duplicate exponents and marks outside J to test inequalities.
rng=Random(76231); tested=0
for _ in range(2000):
    Kp=5000; scale=3000 # K exactly 5/3, etc.
    cuts=sorted(rng.sample(range(1,Kp),rng.randint(5,38)))
    nums=[t-s for s,t in zip([0]+cuts,cuts+[Kp])]
    ys=[n for n in nums if A<=F(n,scale)<=B]
    if not ys:continue
    z=max(ys); low=[n for n in nums if e<=F(n,scale)<=a]
    T=sum(low); gap=F(h*scale-z)
    witness=None
    large=next((n for n in low if n>=gap),None)
    if large is not None:witness=[large]
    elif T>=gap:
        w=[]
        for n in low:
            w.append(n)
            if sum(w)>=gap:witness=w;break
    if witness is None:assert T<gap
    else:assert gap<=sum(witness)<=a*scale
    tested+=1
print("greedy implication tests",tested)
# Zero-early-stops limiting mass obstruction on all compact J and then J->(c,h).
c=max(b,h-a/2)
ll,uu=log_bounds(h/c)
assert ll>F(".2912439640")
assert ll-C>F(".1525704067")
print("exact-zero early-stop mass requires C >",float(ll),"gap",float(ll-C))
# Improve finite subset tail with e^{lambda*a} * integral exp(-lambda*x)/x
# Upper Riemann sum, fixed mesh width 1/100000; each monotone cell bounded
# by 1/(1+lambda*l/(2^k))^(2^k) using (1+t/n)^n<=exp(t).
# Rational interval exponential bounds via fixed Taylor sums are cheaper.
def exp_pos_bounds(x,n=80):
    assert x>=0 and x<F(n+2)
    t=s=F(1)
    for j in range(1,n+1):t*=x/j;s+=t
    tail=t*x/F(n+1)/(1-x/F(n+2))
    return s,s+tail
# mesh with l geometrically increasing by 1/40 (log length uniform), 
# integrate exp(-lambda*l) dx/x on each cell via exact upper log bounds.
lam=F(24); l=e; U=F(0); cells=0
while l<a:
    r=min(l*F(41,40),a)
    _,logu=log_bounds(r/l)
    elo,_=exp_pos_bounds(lam*l,24)
    # avoid very large accumulated Fraction denominators by rigorous rounding.
    v=logu/elo
    v_up=F(-(-v.numerator*10**10//v.denominator),10**10)
    U+=v_up;l=r;cells+=1
expupper=exp_pos_bounds(lam*a,48)[1]
tail2=expupper*U**20/factorial(20)
short2=Bmass-tail2
p2=short2*A/K*factorial(19)*(e/K)**19
assert U < F("3.20")
assert tail2 < F("2.3e-6")
assert short2 > F("4.4e-6")
assert p2 > F("7e-51")
print("log-mesh exponential tail, cells",cells,"integral upper",float(U),"tail",float(tail2),"short",float(short2),"early stop",float(p2))
