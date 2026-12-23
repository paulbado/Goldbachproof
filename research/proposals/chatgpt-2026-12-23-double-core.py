"""Upper Darboux sums with outward integer rounding and exact count checks."""
from fractions import Fraction as R
from math import isqrt,log
assert __debug__
K=R(5,3)
a=R(907,1000)
b=R(1574,1000)
# 1D increasing integrand for the H++ penalty
D=10**6
scale=10**14
H=R(sum((36*(i-907000)*D*scale)//(i*(10*D-6*i))+1
        for i in range(907001,D+1)),D*scale)
# Double integral. A cell with a positive integrand must have left t >=.667,
# right t <= 5/6+mesh. Permit the full cells along both slanted edges.
D=20000
A=907*D//1000
B=1574*D//1000
acc=0
for i in range(B-A,5*D//6+1):
    for j in range(max(i,B-i-1),min(D,(5*D)//3-i+1)):
        numerator=i+1+min(A,j+1)-B
        if numerator>0:
            acc+=(12*scale*numerator)//(i*j)+1
C=R(acc,scale*D)
print('H and C upper',float(H),float(C))
p=(R(7,6)-a-H-C-(1-a)*R(9905,10**6)-R(1,162)-(K-a)/200)/(b-a)
print('double lower before deletion',float(p))
assert p>R(3012,10000)
# total cost including upper tail
top=R(9)*R(14,10000)
short=12*R(11,10000)*R(1,6)/(R(2,3)*R(83,100))
high=3*(K-R(162,100))**2/R(81,100)**2
print('after geometric deletions',float(p-top-short-high))
core=p-top-short-high-R(15,100)*(R(694,1000)+R(2,3))
print('after pruning',float(core))
assert core>R(7,100)
# Small-height rows test the pointwise inequality before taking limits
cases=0
def prime(n):return n>=2 and all(n%q for q in range(2,isqrt(n)+1))
for P in (101,211,503,1009):
    I=[p for p in range(3,P+1,2) if prime(p)]
    N=round(P**(5/3))
    N+=N%2
    for n in range(N,N+40,2):
        for l in I:
            x=n-l
            for q in I:
                if q*q>P:break
                while x%q==0:x//=q
            pset=[]
            for q in I:
                if q*q>P and x%q==0:
                    pset.append(log(q,P))
                    while x%q==0:x//=q
            if x>1:continue
            total=sum(pset)
            bound=float(a)+sum(max(0,t-float(a)) for t in pset)
            if len(pset)==2:
                bound+=float(b-a)+max(0,sum(min(float(a),t) for t in pset)-float(b))
            if len(pset)==3:bound+=1-float(a)+total-1
            assert total<=bound+1e-12
            cases+=1
print('finite nonwitness inequalities',cases)
