"""Outward-rounded rational bounds for the full-band projections and counts."""
from fractions import Fraction as R
assert __debug__
k0=R(5,3)
k1=R(7,4)
scale=10**14
# increasing marginal penalties
def H(A):
    D=10**6
    i0=D*A//1000
    return R(sum((36*(i-i0)*D*scale)//(i*(10*D-6*i))+1
            for i in range(i0+1,D+1)),D*scale)
H1,H2=H(907),H(930)
print('marginal upper bounds',float(H1),float(H2))
assert H1<R(38412,10**6) and H2<R(21824,10**6)
D=20000
A=907*D//1000
B=1574*D//1000
acc=0
for i in range(B-A,5*D//6+1):
    for j in range(max(i,B-i-1),min(D,5*D//3-i+1)):
        num=i+1+min(A,j+1)-B
        if num>0:acc+=(12*scale*num)//(i*j)+1
C=R(acc,scale*D)
assert C<R(9343,10**6)
D=12000
a=93*D//100
acc=0
for i in range(D//2,5*D//6+1):
    for j in range(i,min(D,5*D//3-i+1)):
        num=i+1+min(a,j+1)-a
        acc+=(scale*num)//(i*j)+1
J=R(acc,scale*D)
print('pair upper bounds',float(C),float(J))
assert J<R(9255,10**5)
for K,tri,exc in [(k0,R(9905,10**6),R(1,162)),(k1,R(40621,10**6),R(1,36))]:
    v=K-1
    diff=K-k0
    a=R(907,1000)
    H0=R(38412,10**6)*(3-k0)/(3-K)
    J0=R(9343,10**6)*(2-k0)/(2-K)
    p=(K-R(1,2)-a-H0-J0-(1-a)*tri-exc-(K-a)/200)/(v+R(1,3000))
    assert p>R(3013,10000)+R(44,100)*diff
    a=R(93,100)
    base=K-R(1,2)-a-R(21824,10**6)*(3-k0)/(3-K)-(1-a)*tri-exc-(K-a)/200
    cost=(R(9255,10**5)+diff/4)
    excess=base-R(11,5)*cost
    print(K,'double lower',float(p),'weight lower',float(base),'2.20 margin',float(excess))
    assert excess>R(68,10**5)
# Verify local factors of the cofactor reference by enumeration.
from math import gcd,isqrt
local=0
for p in (2,3,5,7,11,13):
    for n in range(p):
        values=[]
        for m in range(p):
            good=sum(bool((n-m*x*y)%p) for x in range(1,p) for y in range(1,p))
            ratio=R(good*p,(p-1)**3)
            if gcd(gcd(n,m),p)>1:assert ratio==0
            elif n*m%p==0:assert ratio==R(p,p-1)
            else:assert ratio==1-R(1,(p-1)**2)
            values.append(ratio)
            local+=1
        assert sum(values)==p
print('local identities',local)
