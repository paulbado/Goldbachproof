from fractions import Fraction as F
from math import factorial,comb
def logbound(a,b,n=24):
    x=F(a-b,a+b)
    lo=2*sum((x**(2*k+1)/ (2*k+1) for k in range(n)),F(0))
    return lo,lo+2*x**(2*n+1)/((2*n+1)*(1-x*x))
def poly(c,v):
    lo,hi=v
    return (sum((x*(lo if x>=0 else hi)**i/factorial(i) for i,x in enumerate(c)),F(0)),
            sum((x*(hi if x>=0 else lo)**i/factorial(i) for i,x in enumerate(c)),F(0)))
def sub(a,b): return a[0]-b[1],a[1]-b[0]
def B(d):return [(-1)**i for i in range(d+1)]
newb=poly(B(6),logbound(4,1)); newu=sub((F(1),F(1)),poly(B(7),logbound(4,1)))
c0=F('24.0064'); ch=F('12.5002')
for a,b,mg in [(8,3,F('1.5')),(2,1,F('2.8'))]:
    oldb=poly(B(4),logbound(a,b)); oldu=sub((F(1),F(1)),poly(B(5),logbound(a,b)))
    gain=c0*sub(oldb,newb)[0]+ch*sub(oldu,newu)[0]
    print('near gain >',float(gain)); assert gain>mg
for a,b,Bn,mg in [(68,43,9,F('.315')),(45,29,12,F('.210'))]:
    gain=12*logbound(a,b)[0]**2/(Bn-1)
    print('degree2 gain >',float(gain)); assert gain>mg
c1=F('.315')*F('.01')*(F(2,3)-F('.008')-F('.65'))*4/F('1.305')**2
c2=F('.210')*(2*(F(2,3)-F('.008'))-F('1.305'))**2/4/F('.68002')**2
c3=F('1.5')*F('.01')*F('.00202')*4/F('1.305')**2
c4=F('2.8')*F('.015')*F('.00202')/F('.68002')**2
print('integral',*[float(x) for x in (c1,c2,c3,c4,c1+c2+c3+c4)]); assert c1+c2+c3+c4>F('.0003')
covers=[(9,[1,-1,1],[0,1,-F(2,8)]),(12,[1,-1,1],[0,1,-F(2,11)]),(45,[1,-1,1,-F(68,75),F(47,75),-F(1,15)],[0,1,-1,F(68,75),-F(47,75),F(149,630)]),(42,[1,-1,1,-1,1,-F(5,42)],[0,1,-1,1,-1,F(2,3)])]
for bn,a,b in covers:
    for n in range(bn+1):
        f=sum(c*comb(n,i) for i,c in enumerate(a)); g=sum(c*comb(n,i) for i,c in enumerate(b))
        assert f>=0 and g>=0 and f+g>=1
    print('cover',bn,'OK')
