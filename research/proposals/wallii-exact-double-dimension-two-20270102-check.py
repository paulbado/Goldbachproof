#!/usr/bin/env python3
"""Exact finite algebra checks for cycle17 two-prime staircase.
Not a test of asymptotic analytic estimates or of Goldbach."""
from fractions import Fraction as F
from math import gcd,lcm,prod,isqrt
from itertools import product

def factors(n):
    ret=[]
    p=2
    while p*p<=n:
        e=0
        while n%p==0:n//=p;e+=1
        if e:ret.append((p,e))
        p+=1
    if n>1:ret.append((n,1))
    return ret

def mu(n):
    fs=factors(n)
    return 0 if any(e>1 for p,e in fs) else (-1)**len(fs)

def divs(n):return [d for d in range(1,n+1) if n%d==0]
profiles=['.30 .018 .70 .60 .065 .118 .20','.35 .012 .65 .56 .055 .096 .18','.40 .004 .63 .55 .044 .086 .16','.42 .002 .61 .53 .039 .078 .16','.44 .001 .59 .53 .033 .066 .13']
for row in profiles:
    rho,sigma,T,t0,h,r,u=map(F,row.split()); a,b=F(5,3),F(42,25)
    ex=[t0+rho+sigma,T+rho+sigma-h,sigma+(b+h)/2+t0*(2*u-F(1,2))+rho/2,2*sigma+3*T/2-a/2+3*rho/2,T+rho+sigma-r/2,sigma+3*T/8+(b+h+r)/4+3*rho/4,3*sigma/2+11*T/8-(a+r)/4+5*rho/4,T/2+rho+sigma]
    assert max(ex)<=F('.998') and r<u*t0 and 2*u<F(1,2)
    print('profile max exponent',float(max(ex)))
root_tests=0
for N in range(10,60,2):
  for j in range(1,10):
    if gcd(j,N)>1:continue
    for q in [13,17,19]:
      for s in [1,2,3,5,6,7,10,15,21,30,42,70,105]:
        if gcd(s,q)>1:continue
        roots=[x for x in range(s) if (x*(N-j*q*x))%s==0]
        split=[]
        # For composite s, the Chinese remainder choices need r(N-jqr)=0 mod s (squarefree).
        for a in divs(s):
          b=s//a
          if gcd(a,b)!=1 or gcd(b,j*N)!=1:continue
          cs=[x for x in range(s) if x%a==0 and (j*x-N)%b==0]
          assert len(cs)==1
          split.append(cs[0]*pow(q,-1,s)%s if s>1 else 0)
        assert sorted(split)==roots,(N,j,q,s,roots,split)
        root_tests+=1
print('CRT roots checked:',root_tests)
sel_tests=0
for N in [12,30,60,86,210]:
  for j in [1,5,7,11,13]:
    if gcd(j,N)>1:continue
    for z in [5,9,15,25]:
      ds=[d for d in range(1,z+1) if mu(d)]
      def g(n):return prod((F(1 if N*j%p==0 else 2,p) for p,e in factors(n)),start=F(1))
      def f1(n):return prod((1/g(p)-1 for p,e in factors(n)),start=F(1))
      G=sum(1/f1(d) for d in ds)
      weights={d:mu(d)/(g(d)*f1(d)*G)*sum(1/f1(t) for t in ds if d*t<=z and gcd(d,t)==1) for d in ds}
      assert weights[1]==1
      assert all(abs(weights[d])<=1 for d in ds)
      direct=sum(weights[d]*weights[e]*g(lcm(d,e)) for d,e in product(ds,repeat=2))
      dia=sum(f1(s)*sum(weights[d]*g(d) for d in ds if d%s==0)**2 for s in ds)
      assert direct==dia==1/G
      # Bound via finite convolution and geometric Euler factors.
      Q=2*N*j; y=isqrt(z)
      A=lambda n:mu(n)**2*2**len(factors(n)); B=lambda n:prod((e+1 if e>=2 else 0 for p,e in factors(n)))
      D=sum(F(len(divs(n)),n) for n in range(1,z+1) if gcd(n,Q)==1)
      H=sum(F(1,n) for n in range(1,y+1) if gcd(n,Q)==1)
      AA=sum(F(A(n),n) for n in range(1,z+1) if gcd(n,Q)==1)
      BB=sum(F(B(n),n) for n in range(1,z+1))
      assert H*H<=D<=AA*BB and AA<=G and BB<3000
      sel_tests+=1
print('Selberg quadratic+convolution checks:',sel_tests)
for p in range(2,200):
    assert (F(1,1)/(1-F(1,p))**2-1-F(2,p))<=F(8,p*p)
print('finite Euler local checks:',198)
