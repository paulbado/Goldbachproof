"""Exact arithmetic, periodicity and shifted Cauchy certificates, not analytic verification."""
from fractions import Fraction as F
from math import factorial, log
from random import Random

fine = [F(j,10000) for j in [1,2,3,5,8,10,15,20,30,40,50,60,70,80,90,100,110,120,140,160,180,200,250,300,350,400,500,600,700,800,900,1000,1100,1200]]
coarse = [F(j,1000) for j in [1,2,5,10,20,40,80,120]]
bands = [(F(153,10),F(1531,100), fine),
         (F(1531,100),F(77,5),coarse),
         (F(77,5),F(309,20),coarse),
         (F(309,20),F(63,4),coarse),
         (F(63,4),F(33,2),coarse),
         (F(33,2),F(357,20),coarse)]
eps=F(1,10**9)
checks=0
def check(b):
    global checks
    assert b
    checks += 1

def parms(b,u):
    x=1-u
    m=x/2-F(1,10000)
    z=F(2,3)*x-u-F(5,10000)
    A=max((b-1+2*u+F(1,1000))/z, 1+(b-2+3*u+F(2,1000))/m)
    k=max(3,A.numerator//A.denominator+2)
    gamma=(m/2-F(1,20000))/(k*(k-1))
    return x,m,z,A,k,gamma

def exp_lower(x):
    return sum((x**i/factorial(i) for i in range(71)), F(0))

for a,b,grid in bands:
    check(grid[-1]==F(3,25))
    check(a<b)
    # U=.5+2 log Q; the ratio product is exact.
    Q=F(1,2)/grid[-1]
    prev=F(0)
    orders=[]
    for u in grid:
        x,m,z,A,k,g=parms(b,u)
        check(u>prev)
        check(z>m>0)
        check(k>=4)
        check(A<k-1 and A>=k-2)
        check(0<g<F(4,10000))
        check(u+F(4,10000)+F(1,1000)<x/6-F(1,10000))
        check(u+F(4,10000)<x)
        check(F(1,2000)>g)
        check(m/(2*k*(k-1))-eps/2>g)
        check(z/(k*(k-1))-eps>g)
        Q *= (u+g)/(prev+g)
        prev=u
        orders.append(k)
    # Strict margin at least 0.0005 for ALL K in [a,b].
    check(exp_lower(a-F(1001,2000))>Q**2)
    print(a,b, "U=", .5+2*log(float(Q)), "orders=",orders)
# critical top band exact margin
check(F(5,3)-F(5,100)-1>F(616,1000))
check(F(2,3)*F(99,100)-F(5,100)>F(609,1000))
check((F(5,3)+F(5,100)-F(99,100))/2-F(609,1000)<-F(24,100))
check(F(5,100)+F(8,100)<F(99,100)/6)
check(F(166,1000)/4>F(39,1000))
check(F(8,100)/2>F(39,1000))
check((F(5,3)+F(5,100)+F(8,100)-2*F(99,100)-F(4949,10000)+F(1,10000))/4<-F(39,1000))
check(F(1,100)+F(39,1000)<F(5,100))
print("exact rational checks",checks)

rng=Random(2026122223)
def abs2(z): return int(z.real)**2+int(z.imag)**2
# Finite periodic unit phase cancellation: no coprimality assumed.
units=[1+0j,-1+0j,1j,-1j]
pc=0
for d in range(1,101):
    G=[rng.choice(units) for j in range(d)]
    for _ in range(500):
        m,v,h=(rng.randrange(1000) for j in range(3))
        assert G[(m*(v+d*h))%d]*G[(m*v)%d].conjugate()==1
        pc+=1
# Stride vdC with arbitrary coefficients and truncation, and exact energy expansion.
sc=0
for n in range(1,25):
    for d in range(1,8):
        for R in range(1,13):
            a=[complex(rng.randint(-6,6),rng.randint(-6,6)) for _ in range(n)]
            lo,hi=sorted([rng.randrange(n+1),rng.randrange(n+1)])
            G=[rng.choice(units) for j in range(d)]
            a=[a[j]*G[j%d] if lo<=j<hi else 0j for j in range(n)]
            e=R*sum(abs2(z) for z in a)
            for h in range(1,R):
                c=sum((a[j+h*d]*a[j].conjugate() for j in range(max(0,n-h*d))),0j)
                e+=2*(R-h)*int(c.real)
            ee=sum(abs2(sum((a[v+h*d] for h in range(R) if 0<=v+h*d<n),0j))
                   for v in range(-(R-1)*d,n))
            assert e==ee
            assert R*R*abs2(sum(a)) <= (n+(R-1)*d)*e
            sc+=1
print("periodic unit cancellations",pc,"stride energy/inequality checks",sc)
# Widened near-top phase K up to 2.37, and the F-dependent exception refinement.
# Type I HB k=3: lower mass-scale exponent for F; k=4: lower Z exponent.
check(F(237,100)+F(5,100)-F(99,100)<3*F(609,1000))
check(F(616,1000)/9>F(39,1000))
check(F(609,1000)/12>F(39,1000))
# Type II: second derivative for F<=P^.5; third derivative above.
check((F(4949,10000)-F(1,4))/2>F(39,1000))
check((2*F(4949,10000)-(F(237,100)+F(5,100)+F(8,100)-2*F(99,100)+F(1,10000)))/12>F(39,1000))
check(F(1,2)/12>F(39,1000))
theta=F(363,400); tau=F(1,100000); eta=tau/4
for K in (F(5,3),F(237,100)):
    v=3*(1-theta)/(3-K)
    logupper=sum(((-1)**(j+1)*v**j/j for j in range(1,42)),F(0))
    check(0<v<1)
    check(K-theta-4*logupper>F(25,10000))
check(2*tau/F(39,1000)<F(52,100000))
check(72*eta*(1-theta)/(F(63,100)*(F(63,100)-6*eta))<F(5,100000))
check(F(25,10000)-F(52,100000)-F(5,100000)-F(1,10000)-F(4,10000)>F(14,10000))
check(2*theta-1==F(163,200))
check(F(14,10000)/F(237,100)>F(4,10000))
print("total exact rational checks",checks)
# Narrow critical block: larger Vaughan cutoffs and averaging h.
check(F(8,100)+F(14,100)<F(99,100)/4)
check((3*F(4149,10000)-F(8201,10000))/6>F(69,1000))
check(F(5865,10000)/6>F(69,1000))
check((F(1,6)+F(14,100))/4>F(69,1000))
check(F(14,100)/2>F(69,1000))
check(F(1,100)+F(69,1000)<F(8,100))
th=F(9072,10000); tt=F(5,1000000); et=tt/4
for K in (F(5,3),F(173,100)):
    v=3*(1-th)/(3-K)
    lu=sum(((-1)**(j+1)*v**j/j for j in range(1,42)),F(0))
    check(K-th-4*lu>F(9,10000))
check(2*tt/F(69,1000)<F(145,1000000))
check(72*et*(1-th)/(F(63,100)*(F(63,100)-6*et))<F(5,100000))
check(F(9,10000)-F(145,1000000)-F(5,100000)-F(5,100000)-F(15,100000)>F(5,10000))
check(F(5,10000)/F(173,100)>F(2,10000))
check(2*th-1==F(8144,10000))
print("including narrow-band follow-up, exact rational checks",checks)
