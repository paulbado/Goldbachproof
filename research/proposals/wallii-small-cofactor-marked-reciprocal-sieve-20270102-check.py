from fractions import Fraction as F
from math import gcd, isqrt
from random import Random
a,b=F(5,3),F(42,25)
rho,sigma,u,theta,h=map(F,['.02','.092','.226','.7','.113'])
expr={
 'low trivial':F('.88')+rho+sigma,
 'ET lower':F('.9')+rho+sigma-F('.025'),
 'ET upper':1+rho+sigma-h,
 'I first':sigma+(b+h)/2+F('.88')*(2*u-F(1,2))+rho/2,
 'I second':2*sigma+F(3,2)-a/2+3*rho/2,
 'II case1 diag':(b+h)/2+sigma*(1+theta)/2+rho/2,
 'II stationary corr':F(7,8)+sigma*(5-theta)/4+rho,
 'II case2 diag':1-u/2+sigma+rho,
 'II corr second':F(5,4)-a/4+5*sigma/4+5*rho/4,
 'II final':F(3,4)+5*sigma/4+rho,
 'prime powers':F(1,2)+sigma+rho}
assert max(expr.values())==F('.999')
assert max(expr.values())+F('.0004')<1
assert a-rho-sigma-F(3,2)>0
assert 2*F('.88')-b-F('.025')>0 and 2*F('.9')-b-h>0
assert .02<.046
# log(1.5)= -log(2/3) upper tail
x=F(1,3)
log_hi=sum(x**k/k for k in range(1,21))+x**21/(21*(1-x))
assert F('.0009')*sigma/(2*log_hi)>F('.000102')
for name,e in expr.items(): print(name,e,float(e))
def phi(n): return sum(gcd(n,k)==1 for k in range(1,n+1))
def mu(n):
    s=1
    for p in range(2,isqrt(n)+1):
        if n%p==0:
            n//=p; s=-s
            if n%p==0:return 0
    return s if n==1 else -s
def P(n):return n>=2 and all(n%d for d in range(2,isqrt(n)+1))
for j in range(1,30):
 for z in range(2,25):
    D=[l for l in range(1,z+1) if mu(l) and gcd(l,j)==1]
    G=sum(F(1,phi(l)) for l in D)
    lam={l:mu(l)*F(l,phi(l))*sum(F(1,phi(v)) for v in range(1,z//l+1) if mu(v) and gcd(v,l*j)==1)/G for l in D}
    assert lam[1]==1 and all(abs(v)<=1 for v in lam.values())
    assert sum(v*w*F(gcd(l,e),l*e) for l,v in lam.items() for e,w in lam.items())==1/G
rng=Random(1341)
ncase=0
for p in [101,251,503]:
 for _ in range(30):
    N=2*rng.randrange(p*p//20,p*p//10)
    # Relaxed finite cofactor and frequency cutoffs; exact congruence only.
    for j in rng.sample(range(1,16),5):
      lo=rng.randrange(25,p-15); hi=rng.randrange(lo+1,p+1)
      for q in [q for q in range(lo+1,hi+1) if P(q)]:
       for s in range(1,16):
        if gcd(s,j*q)!=1:continue
        r=(N*pow(j*q,-1,s))%s if s>1 else 0
        n1,n2=N-p-1,N-3
        ct=(n2-r*j*q)//(j*q*s)-(n1-r*j*q)//(j*q*s)
        true=sum(i%s==0 and (N-i)%(j*q)==0 for i in range(3,p+1))
        assert ct==true
        ncase+=1
print('Congruence cases', ncase,'Selberg cases',29*23,'pass')
