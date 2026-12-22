from fractions import Fraction as F
from math import ceil, factorial
from itertools import product
K,b,t=F(5,3),F(79,100),F(4,5)
def den(x):return x*(F(13,3)-3*x)
assert min(den(b),den(K-b))==F(134393,90000)
assert 12*(K-2*b)/den(K-b)==F(93600,134393)<F(7,10)
assert 3*b>K and 2*t-1==F(3,5)
for k in range(100,501):
    a=F(1,k); B=ceil(K/a); r=ceil(1/a)+1
    D=1+3*B**r; delta=a/(100*(1+D))
    assert t/r<a and 2*(a/4)<a and D*delta< F(1,100)
    assert (1+D)*delta/a==F(1,100)
    assert 1-D*delta-F(1,100)>F(98,100)
# Exact uniform permutation factorial count via enumeration of assignments
# to C independent equal-sized cores, with ordered marks of length 1 or 2.
checks=0
for C in range(5):
    for r in range(1,7):
        for hs in product((1,2),repeat=r):
            for n in (3,6,12):
                count=sum(all(sum(h for h,j in zip(hs,assignment) if j==i)<=n
                              for i in range(C))
                          for assignment in product(range(C),repeat=r))
                assert 0<=count<=C**r
                if sum(hs)<=n:assert count==C**r
                if C==1 and sum(hs)>n:assert count==0
                checks+=1
print('401 exact tolerance margins; ',checks,' finite core-assignment checks; central cap',float(F(93600,134393)))
