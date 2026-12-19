"""Level, linear sieve, and rough-factor tail. Only display uses floats."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError('Run with assertions enabled')

D = F('.1599')
K0,K1 = F(5,3),F('1.68')
xi = F('.00001')
# Allow a small dyadic margin around the support up to 1.226.
w = F('1.2261')
v = F('.901')
large = F('.90')
assert w/2 < large
assert w-large < F('.33') and 2*F('.33') < large
assert large-(K1-1)-D > F('.05')
assert K0-D-w > D
powers = (2*D+K1-2, D+3*w/2-2, v-1, 2*w-1-K0)
print('four exponents before Mellin slack', *map(float,powers))
assert max(powers)+2*xi < F('-.00017')
assert w/2+D<1

def loglo(x):
    # Sum a positive truncation of 2 atanh((x-1)/(x+1)).
    assert x>1
    t=(x-1)/(x+1)
    return 2*sum(t**(2*j+1)/(2*j+1) for j in range(32))

def costs_up(u,n=6000):
    # R_k(s) <= r[i]/unit for s=i/n. On each [j/n,(j+1)/n]
    # bound R_{k-1}(v) from above at the right and 1/v at the left.
    unit=10**14
    m=(u.numerator*n+u.denominator-1)//u.denominator
    r=[0]*n+[unit]*(m-n+1)
    costs=[]
    for k in range(2,m//n+1):
        rr=[0]*(m+1)
        run=0
        for i in range(k*n+1,m+1):
            j=i-n-1
            run+=(r[j+1]+j-1)//j
            rr[i]=run
        if k>=2:
            costs.append(F(rr[m],unit))
        r=rr
    return costs

def check(z,goal):
    s=D/z
    assert 2<s<4
    main=loglo(F('1.226'))*(2/D)*loglo(s-1)
    upper=sum(costs_up(1/z)[3:])
    print('cutoff, lower sieve, upper tail, remaining lower', *map(float,(z,main,upper,main-upper)))
    assert main-upper>goal
    return main,upper

main,upper=check(F('.05'),F('.67'))
assert main>F('2.007') and upper<F('1.333')
check(F('.07'),F('.15'))


# The upper edge moves with the modulus level. The smooth long block,
# the other grouped block and the Mellin slack all have fixed room.
edge=F('1.274')
assert edge-large<F('.38') and 2*F('.38')<large
assert K0-D-edge > D
assert 2*edge-1-K0+2*xi < -F('.11')
assert edge/2+D<1

# Piecewise levels for a better unconditional count.
z=F('.044')
n=10000
cut=F('1.226')
main=loglo(cut)*2/D*loglo(D/z-1)
def Lfloor(x,S=10**13):
    # 16 positive terms suffice. Each is rounded toward zero.
    y=(x-1)/(x+1)
    assert 0<=y<1
    u,v=y.numerator,y.denominator
    return F(sum((2*S*u**j)//(j*v**j) for j in range(1,32,2)),S)

for j in range(12261,12741):
    level=min(D,F('1.9999')-F(3*j,2*n))
    assert 2<level/z<4
    assert level+F(3*j,2*n)-2+2*xi<-F('.00007')
    main+=Lfloor(F(j,j-1))*2/level*Lfloor(level/z-1)
upper=sum(costs_up(1/z)[3:])
print('moving levels, upper tail and difference',float(main),float(upper),float(main-upper))
assert main>F('2.802') and upper<F('1.847') and main-upper>F('.955')

# Composite-only tests. The sharp sieve count uses a fixed range.
z=F('.04')
assert 2<D/z<4
mass=loglo(F('1.226'))
assert mass>F('.2037')
rough=costs_up(1/z)
for k,margin in [(6,F('.013')),(7,F('.119'))]:
    ordinary=sum(rough[:k-1])
    dropped=sum(rough[k-1:])
    gap=mass*(2/D*loglo(D/z-1)-ordinary)-dropped
    print('k, ordinary count, discarded tail, excess',k,float(ordinary),float(dropped),float(gap))
    assert gap>margin+F('.0006')

# Power savings on every major arc of the smooth composite test.
r=F('.001')
arc=(2*r+K1-2, r+3*w/2-2, v-1, 2*w-1-K0)
assert max(arc)+2*F('.002') < -F('.09')
assert F('.96')+3*r < F('.97')

