from fractions import Fraction as F
from math import isqrt
from random import Random
def fallback(a,b,d,s,h,u):
    ex=[1+s-h,s+(b+h)/2+(1-d)*(2*u-F(1,2)),2*s+F(3,2)-a/2,
        (b+h+s)/2,F(7,8)+F(5,4)*s,1-u/2+s,F(5,4)-a/4+F(3,2)*s,F(1,2)+s]
    assert max(ex)<1
    assert 2*(1-d)-b-h>0 and 2*(1-d)>b
    margin=a-1+d-2/s*(d+d*d/(2*(1-d)))
    assert margin>0
    return ex,margin,(1-2*d)/a
A=fallback(F(5,3),F(179,100),F(343,10000),F(999,10000),F(1001,10000),F(21,100))
B=fallback(F(42,25),F(179,100),F(7,200),F(999,10000),F(1001,10000),F(21,100))
C=fallback(F(179,100),F(183,100),F(3,100),F(2,25),F(801,10000),F(18,100))
assert A[1]==F(201148649,96473430000)>F('.00208')
assert A[2]==F(13971,25000)
assert B[1]==F(20467,12853800)>F('.00159')
assert B[2]==F(31,56)
assert C[1]==F(1133,19400)>F('.0584')
old=lambda k:(1-F(81,500)*(2-k)**2)/k
assert old(F(179,100))==F(4964279,8950000)<A[2]
assert F(5,9)<A[2]
assert F(2,3)+F('.04')-2/F('.116')*(F('.04')+F('.04')**2/(2*(1-F('.04'))))==F(23,8700)
assert max(F('.552'),B[2],C[2],F(100,183))==F(31,56)
assert (F('.002')-F('.0002'))/(F('1.0001')*F('1.0002'))>F('.0017')
print("Exact exponent/margin witnesses:",A,B,C)
def primes(n):
    return [p for p in range(2,n+1) if all(p%d for d in range(2,isqrt(p)+1))]
rng=Random(13012027)
cases=pairs=0
for P in (101,251,1009):
    I=primes(P)[1:]; m=len(I); qs=[q for q in I if q*q>P and q<=P*9//10]
    E_q={}; f={}
    for q in qs:
        arr=[0]*q
        for i in I: arr[i%q]+=1
        f[q]=arr
        E_q[q]=sum((F(n)-F(m,q))**2 for n in arr)
    for j in range(60):
        # Integer heights N<P^(1.79) implies N<P^2; for four q>sqrt P product>P^2.
        heights=rng.sample(range(1,P*P),rng.randrange(2,25)); e=len(heights)
        a={q:[0]*q for q in qs}
        for N in heights:
            for q in qs:a[q][N%q]+=1
        sums=[sum(max(F(f[q][N%q])-F(m,q),0) for q in qs) for N in heights]
        collision=sum(sum(x*x for x in arr) for arr in a.values())
        diag=e*len(qs)
        assert collision<=diag+3*e*(e-1)
        assert sum(sums)**2<=sum(E_q.values())*collision
        assert (min(sums)*e)**2<=sum(E_q.values())*(diag+3*e*(e-1))
        for ii,N in enumerate(heights):
            for M in heights[ii+1:]:
                assert sum((N-M)%q==0 for q in qs)<=3
                pairs+=1
        cases+=1
print("PASS",cases,"actual-prime sparse-set checks",pairs,"pair differences")

D=fallback(F("1.6842"),F("1.79"),F(".03525"),F(".0999"),F(".1001"),F(".21"))
assert D[1]==F(21891283,25700940000)>F(".00085")
assert D[2]==F(9295,16842)<F(".552")
a,b,s,h,u,theta,d=map(F,["5/3","1.6842",".116",".1162",".236",".72",".04"])
stationary=[1+s-h,s+(b+h)/2+(1-d)*(2*u-F(1,2)),2*s+F(3,2)-a/2,(b+h)/2+s*(1+theta)/2,F(7,8)+s*(5-theta)/4,1-u/2+s,F(5,4)-a/4+F(5,4)*s,F(3,4)+F(5,4)*s,F(1,2)+s]
assert max(stationary)==F(24999,25000)<1 and a-s-F(3,2)>0 and 2*(1-d)-b-h>0
assert max(F(".552"),D[2],C[2],F(100,183))==F(".552")
print("Optional sharper sector matching: max exponent",max(stationary),"min excess",D[1])
