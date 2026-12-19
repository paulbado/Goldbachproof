"""Rational certificates for the asymmetric and symmetric modulus tests."""
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")

def ceil_div(a,b):
    return (a+b-1)//b

n=1200
unit=10**13
assert n%3==0
# Dickman upper values via left rectangles in x rho(x).
rho=[unit]*(n+1)
total=n*unit
for i in range(n+1,17*n//3+1):
    rho.append(ceil_div(total,i))
    total+=rho[-1]-rho[i-n]
gap=F(2*rho[-1],unit)
assert gap < F('.000108')

# Ordinary tail of rough indices with at least ten prime factors.
zs=list(map(F,['.035','.03','.025']))
cuts=[ceil_div(n*z.denominator,z.numerator) for z in zs]
m=max(cuts)
R=[0]*n+[unit]*(m-n+1)
tails=[0]*len(cuts)
for k in range(2,m//n+1):
    new=[0]*(m+1)
    for i in range(k*n+1,m+1):
        j=i-1-n
        new[i]=new[i-1]+ceil_div(R[j+1],j)
    if k>=10:
        for l,cut in enumerate(cuts):
            tails[l]+=new[cut]
    R=new

error=F(0)
x=F(1,2)
for z,t,y in zip(zs,tails,[F('.8'),F('.9'),F(1)]):
    level=20*z/3
    assert level==(3-2*y)/6
    error+=(y-x)*(gap/level+F(t,unit))
    x=y
print('twice Dickman upper',float(gap),'tails',*[t/unit for t in tails])
print('price on arbitrary subsets',float(error))
e=F('.0016')
assert error<e
rows=[
    ('5/3','1.02','.46','.009'),
    ('1.70','1.02','.56','.007'),
    ('1.75','1.02','.70','.004'),
    ('1.8','1.02','.83','.004'),
    ('1.85','1.02','.95','.006'),
    ('1.86','1.02','.98','.004'),
    ('1.87','1.01','1.01','.003'),
    ('1.9','1.05','1.05','.012'),
    ('1.92','1.10','1.10','.010'),
    ('1.96','1.20','1.20','.004'),
    ('1.99','1.25','1.25','.008')]
v=F('.925')
for line in rows:
    K,c,u,goal=map(F,line)
    assert 0<u<=c<=F('1.25')
    b=c/u-1
    A=v*(1-c*(5-K-2*v)/12)
    assert A>F('.8')
    h=max(F(0),A-b*(K-1))
    # Tail E and upper derivative through K=2.
    E=(12+c*(K-1))*(1-v)**2/(2*v*(3-K))
    deriv=(12+2*c)*(1-v)**2/(2*v)
    assert (1-goal)*(1-v*c/12)>deriv
    gap=K-(1+c+b)/2-h-E-(1+b)*e
    assert gap>(K-h)*goal
    print(*line,'actual lower at endpoint',float(gap/(K-h)))
