"""Exact rational and finite arithmetic checks for the central-mass discriminator."""
from fractions import Fraction as Q
from math import gcd
K=Q(5,3);a=Q(2,3);b=Q(153,200);c=K-b
h=Q(1,10000);eps=Q(1,20000000);rho=b+2*h
z=Q(1223-977,1223+977)
log_upper=2*sum((z**(2*i+1)/Q(2*i+1) for i in range(6)),Q(0))+2*z**13/(13*(1-z*z))
gap=c-4*log_upper
assert gap>Q(33,10000)
assert c+b*(b-a)/a==Q(243481,240000)
assert (c+b*(b-a)/a)*Q(32,10000)+b/a*eps==Q(77915297,24000000000)<Q(33,10000)
assert Q(9,4999)<Q(181,100000)
assert h*(Q(32,10000)-Q(181,100000))==Q(139,10**9)>2*eps
assert b-a==Q(59,600)
assert rho==Q(1913,2500)
assert 2*rho-1==Q(663,1250)
assert K-Q(113,100)-(2*rho-1)==Q(47,7500)
print('rational log gap lower', float(gap), 'certificate passed')
checks=0
for v in [a+(1-a)*Q(j,10000) for j in range(10001)]+[b,c]:
    m=K-v
    central=max(Q(0),min(m,c)-b)+(v if b<=v<=c else 0)
    assert central==c-b*(v<b)-c*(v>c)
    if a+2*h<=m<b:
        for s in [h,3*h/2,2*h]:
            assert min(b,m)-max(a,m-s)==s
    checks+=1
print('central mass checks',checks)
# Ramanujan grouping: sum over all characters of d times d^-1.
# For distinct primes q,r, primitive character sum is
# (q*1[q|k]-1)(r*1[r|k]-1) by CRT; add two lower denominators and zero.
primes=[3,5,7,11,13,17,19,23,29,31]
checks=0
for q in primes:
    for r in primes:
        if q==r:continue
        for k in range(-100,101):
            cq=q*(k%q==0)-1;cr=r*(k%r==0)-1
            assert q*r*(k%(q*r)==0)==1+cq+cr+cq*cr
            checks+=1
print('exact Fourier grouping checks',checks)
# Test denominator deletion and integer row-count bounds in real finite examples.
def primes_to(n):
    return [p for p in range(3,n+1,2) if all(p%d for d in range(2,int(p**.5)+1))]
checks=0
for P in (101,211,401):
    I=primes_to(P)
    large=[q for q in I if q*q>P]
    small=[r for r in I if r*r<=P]
    for N in range(2*((P*P)//3),2*((P*P)//3)+400,2):
        n={d:sum((N-ell)%d==0 for ell in I) for d in I}
        assert all(n[d]<=P//d+1 for d in I)
        for D in (3*large[0],5*large[-1],7*11*large[0]):
            pairs=[(q,r,ell) for ell in I for q in large if (N-ell)%q==0 for r in small if (N-ell)%r==0]
            retained=[(q,r,ell) for q,r,ell in pairs if gcd(q*r,D)==1]
            deleted=len(pairs)-len(retained)
            marked=sum(n[d] for d in large+small if D%d==0)
            # Each row's other factors at least 3, hence <=bit_length(N).
            assert deleted<=marked*N.bit_length()
            assert all(gcd(q*r,D)==1 for q,r,_ in retained)
            checks+=1
print('finite arithmetic deletion checks',checks)
