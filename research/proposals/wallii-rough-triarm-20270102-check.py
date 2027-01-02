from fractions import Fraction as F
from math import isqrt
def J(u,n=16): return sum(u**j/j for j in range(1,n+1))+u**(n+1)/((n+1)*(1-u))
m=F(287,1000)-2*J(F(3,25))-F(1,100)-F(1,200)*F(6932,10000)
assert m>F(17,1000)
assert F(2,10**6)*4*F(17,1000)**3/F(6932,10000)**2>F(7,10**11)
assert F(2,10**6)*4*F(85,10000)**3/F(6932,10000)**2>F(8,10**12)
print('margin',float(m))
ps=[p for p in range(3,2004,2) if all(p%d for d in range(2,isqrt(p)+1))]
cases=stars=active=0
for P in [101,251,503,1009,2003]:
    I=[i for i in ps if i<=P]
    for shift in range(0,40,2):
        N=2*(int(P**(5/3))//2)+shift
        for i in I:
            f=N-i
            hi=[q for q in I if q>isqrt(P) and f%q==0]
            low=[d for d in I if d<=isqrt(P) and f%d==0]
            if len(hi)<2 or not low:continue
            q,r=hi[:2];d=low[-1]
            A={j for j in I if (N-j)%q==0};B={j for j in I if (N-j)%r==0};D={j for j in I if (N-j)%d==0}
            assert A&B=={i}
            a=A-(B|D);b=B-(A|D);c=D-(A|B)
            assert not (a&b or a&c or b&c)
            assert i not in a|b|c
            assert len(a)==len(A)-len(A&D)
            assert len(b)==len(B)-len(B&D)
            assert len(c)>=len(D)-len(A&D)-len(B&D)
            assert f%(q*r*d)==0
            cases+=1;cnt=len(a)*len(b)*len(c);stars+=cnt;active+=cnt>0
print('actual relaxed centres',cases,'positive',active,'four-label tuples',stars)
