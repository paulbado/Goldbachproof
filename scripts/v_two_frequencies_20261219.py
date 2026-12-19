"""Two frequencies in V. Rational vertex, cost and identity tests.

Only rational numbers and integers enter the tests.
"""
from fractions import Fraction as F
from itertools import product
from math import gcd, factorial

if not __debug__:
    raise RuntimeError("Run without -O")


def logbounds(x):
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    lo = 2*sum(z**i / i for i in range(1, 32, 2))
    return lo, lo + 2*z**33/(33*(1-z*z))


def integral(a,b,c,d,e):
    """Upper and lower integrals of c/(d-et) on [a,b]."""
    a,b,c,d,e = map(F,(a,b,c,d,e))
    assert a <= b and d > b*e > 0
    return [c*w/e for w in logbounds((d-e*a)/(d-e*b))]


base = integral(".5",".6",8,6,7)[1]
ranges = [
    (".5",".521",8,5,5,F(1,2),F(12,23)),
    (".522",".524",32,32,43,F(12,23),F(32,61)),
    (".525",".533",24,16,17,F(32,61),F(8,15)),
    (".534",".538",48,40,49,F(8,15),F(7,13)),
    (".539",".545",16,11,12,F(7,13),F(6,11)),
    (".546",".571",32,28,35,F(6,11),F(4,7)),
]
prev = F(".5")
for a,b,c,d,e,left,right in ranges:
    assert prev <= F(a) < F(b) < right and left <= F(a)
    prev = F(b)
    base += integral(a,b,c,d,e)[1] - integral(a,b,8,6,7)[0]

z = F(25,39)
K0 = F(5,3)
tau = F(1,100000)


def cost(k,b):
    r = min(5*k/13,b)
    assert z<=r<=b
    return (base+integral(".6",z,28,14-k,10)[1]
            +integral(z,r,44,22-3*k,12)[1]
            +integral(r,b,260,130-15*k,78)[1])



def check(K,t,high):
    s = 1-t
    a = K-t if high else t
    assert 5*K/13 <= a <= 25*K/52
    delta = (20*K-39*a)/390
    x = 3*delta
    d = (6-K-3*t)/6+delta
    r = d-s
    D = 2*r
    J = K-2*t+2*r
    long,short = (D,J) if high else (J,D)
    assert long >= short > 0 and x > 0
    assert t > d > s >= 0 and K-1-2*r>F(".18")
    assert 2*r+(J-t)/2==x
    assert long-r-2*x>=max(2*s/3,d/3)
    assert long-r-4*x>=s/2
    w = t-J+6*x if not high else K-t-D+6*x
    assert w==a+6*x-long
    assert w-8*x==14*(a-5*K/13)/5
    assert long+2*short/7-4*w/7-4*x == 0
    assert long-short/28-3*w/7-4*x==5*K/52-a/5
    assert delta-(K-2*a)/18==(a-5*K/13)/90
    assert delta >= (8*K-15*a)/246
    assert x <= r and 2*r-x>0
    if not high:
        assert d==(130-15*K-78*t)/130
    else:
        assert d==(390-84*K-156*t)/390
    print("vertex",K,t,"level",d,"shift budget",x)

for k in (K0,F(2)):
    for c in (F(5,13),F(25,52)):
        check(k,k*c,False)
for k,t in [(K0,27*K0/52),(K0,F(1)),(F(52,27),F(1))]:
    check(k,t,True)

assert 45-F(196,12) > F(63,25)*4
assert 2*logbounds(F(3,2))[1]+2*logbounds(F(2))[1] < F("2.2")
for k in (K0,F(2)):
    assert 9*k+36*z>33
    for b0,coeff in [(".7582",".0004"),(".7583",".0001")]:
        b=F(b0)+F(".112")*(k-K0)
        assert b < 25*k/52
        margin=k-F(".5")-cost(k,b)
        assert margin > F(coeff)*k
        print("K",k,"cut",b,"mass x 10^12 down",int(margin*10**12))
    for a,lower,slope,goal,mult in [(F(2,3),".14963",".922",".12",124),(F(".7"),".01530",".861",".01",700)]:
        v=k-1-11*tau-cost(k,a)+a-F(".5")
        assert v > F(lower)+F(slope)*(k-K0)
        assert (F(lower)+F(slope)*(k-K0)-F(goal))*mult > k*F("2.2")
        print("K",k,"cut",a,"tail margin x 10^12 down",int(v*10**12))
    r = max(F(2,3),min(5*k/13,F(".7")))
    part = integral(F(2,3),r,44,22-3*k,12)[1]+integral(r,F(".7"),260,130-15*k,78)[1]-F(1,30)
    print("slice x 10^12 up",1+int(part*10**12))
    assert part<F(".13434")+F(".08")*(k-K0)


# Absolute margin for every tail modulus and the original beta.
B=F(".00017")
z0=F(".000008")
for k in (K0,F("1.85")):
    beta=(11-4*k)/18
    assert beta < F(".25") and beta>=F(".2")
    assert F(".94") > k/2
    assert (5-k-2*F(".94"))/6-beta > B
    assert (15-4*k-4*F(".999"))/18-beta > B
    assert F(".999") > 27*k/52 and 8*k/13>1
    for t in (F(".999"),F(1)):
        new = (3-k)/6+(39*t-19*k)/390
        assert new-beta==(8*k-13)/1170-(1-t)/10
        assert new-beta > B
for k in (K0,F(2)):
    assert 9*k+36*z>33
    assert (3-k)/6>=F(1,6)
    assert (3-k)/6>F(".166")+B
assert B/z0>=21
rough_loss=2*F(".25")/(3*z0*B*factorial(20))
assert rough_loss < F("0.000000000051")
print("small-factor bound x 10^14 up", int(rough_loss*10**14)+1)

# The sign in the fourth derivative uses the quadratic minimum.
# Formal differentiation in logarithmic y. In y*d/dy, x'(y)*y=-f'/(2 f'').
# A=f'^2/f'', R=f'f'''/(f'')^2 and T=f'^2 f''''/(f'')^3.
for f,p,q,third,fourth in product(range(-4,0),range(1,4),range(-5,0),
                                  range(1,4),range(-6,0)):
    f,p,q,third,fourth=map(F,(f,p,q,third,fourth))
    a=p*p/q
    R=p*third/(q*q)
    T=p*p*fourth/q**3
    dx=-p/(2*q)
    df=p*dx
    da=(2*p-p*p*third/(q*q))*dx
    dR=((q*third+p*fourth)/(q*q)-2*p*third**2/q**3)*dx
    c3=3*f+(6-R)*a
    dc3=3*df+(6-R)*da-dR*a
    assert 2*dc3-5*c3==-(15*f+a*(45-14*R+3*R*R-T))

# Check the coprime splitting used in the absolute estimate.
cases=0
for r1,r2 in product(range(1,201),repeat=2):
    g=gcd(r1,r2)
    u,v=r1//g,r2//g
    g1=g
    while gcd(g1,v)>1:
        g1//=gcd(g1,v)
    U,V=g1*u,(g//g1)*v
    assert U*V==g*u*v and gcd(U,V)==1 and U<=r1 and V<=r2
    cases+=1
print("Fourth derivative and",cases,"period splittings passed.")


# Alternative near t=1. Two polygons meet at K=2t.
for k in [F("1.85"),F(2)]:
    assert (5-k-2*F(".97"))/6-(46-16*k)/82>B
    assert (7*k+10)/25<F(".97") and (20*k-30)/7>=1
assert 19*F(".001")/82>B

for k,t in [(F("1.85"),F(".999")),(F("1.85"),F(1)),(F("1.998"),F(".999")),
            (F(2),F(1)),(F(2),F(".999"))]:
    a=min(t,k-t)
    delta=(5*k-9*a)/174
    x=3*delta
    s=1-t
    d=(6-k-3*t)/6+delta
    r=d-s
    D=2*r
    J=k-2*t+D
    long,short=max(D,J),min(D,J)
    w=a+6*x-long
    assert d-s/2-(46-16*k)/82>B
    assert 0<x<r and k-1-2*r>F(".18") and t>d>s>=0
    assert 2*r+(J-t)/2==x
    assert long-r-4*x>=s/2
    assert w>=long and short>=8*x
    assert 2*long+short-w==16*x
    print("2D corner",k,t,"absolute level",d-s/2)


# Direct composite deficits. All function values are rounded upwards.
grid=18000
scale=10**22
rho=[scale]*(grid+1)
rolling=grid*scale
for i in range(grid+1,10*grid+1):
    nxt=(rolling+i-1)//i
    rho.append(nxt)
    rolling+=nxt-rho[i-grid]
assert all(x>=y>=0 for x,y in zip(rho,rho[1:]))


def mass_upper(h):
    """H_j(i/grid) <= previous[i]/scale after updating to j."""
    previous=[0]*grid+[scale]*((h-1)*grid+1)
    masses=[F(0),F(1)]
    for j in range(2,h):
        new=[0]*(h*grid+1)
        for i in range(j*grid+1,h*grid+1):
            right=i-grid
            # On [(right-1)/grid,right/grid] bound H_{j-1} at the right,
            # the reciprocal at the left, and round up.
            new[i]=new[i-1]+(previous[right]+right-2)//(right-1)
        previous=new
        masses.append(F(previous[-1],scale))
    return masses


def loss_max(h,k):
    i=grid*h*(3-k)/6
    assert i.denominator==1
    return 4*F(rho[int(i)],scale)


for h,kmax,cert,slope in [(16,15,'.0757','0'),(17,5,'.0568','.2'),(20,6,'.1235','.65')]:
    m=mass_upper(h)
    tail=sum(m[kmax+1:],F(0))
    print("cut",h,"tail mass up x 10^9",int(tail*10**9)+1)
    for k in [K0,F(2)]:
        b=F(2,3)
        hmargin=k-1-11*tau-cost(k,b)+b-F(".5")
        error=loss_max(h,k)
        margin=hmargin-error-tail/3
        print("K",k,"spread up x 10^9",int(error*10**9)+1,
              "result down x 10^9",int(margin*10**9))
        assert margin>F(cert)+F(slope)*(k-K0)
        if h==20:
            assert (F(cert)+F(slope)*(k-K0)-F('.12'))*1100>k*F("2.2")
assert loss_max(40,F(2))<F(".000011")

