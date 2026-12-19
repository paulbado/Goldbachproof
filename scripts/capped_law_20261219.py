"""Integer enclosures for a smooth prime law at 5/3."""
from fractions import Fraction as Q
if not __debug__:
    raise RuntimeError("Enable assertions")
n=60000
S=10**13
K=5*n//3
a=n//2
b=76*n//100
def ceildiv(x,y):
    return -(-x//y)
# Enclose S log(i/n), including both end points of all cells.
lo,hi=[0]*(3*n+1),[0]*(3*n+1)
for i in range(n+1,3*n+1):
    lo[i]=lo[i-1]+S//i
    hi[i]=hi[i-1]+ceildiv(S,i-1)
for i in range(n-1,0,-1):
    lo[i]=lo[i+1]-ceildiv(S,i)
    hi[i]=hi[i+1]-S//(i+1)
rlo=[S-x for x in hi]
rhi=[S-x for x in lo]
u=v=0
for i in range(2*n+1,3*n+1):
    u+=lo[i-1-n]//i
    v+=ceildiv(hi[i-n],i-1)
    rlo[i]+=u
    rhi[i]+=v
g=Q('1.55')
p=2*K-n
c0=(S-g*rhi[p])/(hi[K-b]-lo[K-n])
c1=(S-g*rlo[p])/(lo[K-b]-hi[K-n])
assert Q('2.36')<c0<c1<Q('2.37')
bounds=[]
for i in range(0,a,5):
    j=i+5
    s=K-j
    W=hi[n-i]+hi[K-max(b,i+a)]-lo[K-n]-lo[max(b-j,a)]
    upper=g*rhi[2*s-n]+c1*W
    h=Q(max(0,s-3*a),n)
    lower=lo[min(n,s-a)]-hi[max(a,K-i-n)]+S*Q(s,n)*Q(2,3)*h*h*(1-2*h)
    assert lower>0 and upper<Q('3.89')*lower
    bounds.append(upper/lower)
print("c between",float(c0),float(c1),"likelihood at most",float(max(bounds)))

# Complete the endpoint law on composite labels. The signed-pair tables
# provide the same directed recurrence as the affine-pool check.
from signed_pair_deficits_20261219 import H as grid, S as unit, el, eu, cl, cu
def total_lo(i):
    return Q(int(el[i])+int(cl[i]),2*unit)
def total_hi(i):
    return Q(int(eu[i])+int(cu[i]),2*unit)
# On x<=7 the R_6 integral is bounded by the volume 1/5!
# of the simplex on the five extra variables above one, divided by 5!.
# We use only the weaker bound 1/120.
six = Q(1,120)
mass = total_lo(7*grid)-1-six
assert mass > Q("2.89")
assert total_hi(7*grid)<Q("3.94")
# Lower test uses delta(x)<=1-(R(x)-1-six)/mass_upper.
rmax=total_hi(7*grid)-1
gaps=[]
for i in range(4*grid,7*grid,6):
    worst=1-(total_lo(i)-1-six)/rmax
    gaps.append(total_lo(i)-worst-2*Q(int(eu[(i+6)//2]),unit))
assert min(gaps)>Q(".25")
print("Composite mass lower and minimum lower-sieve reserve",float(mass),float(min(gaps)))
# The original single-weight integral and the rounded four tests.
price = Q(".33225")-Q("3.89")*Q(".083")*Q(".11")/Q(".917")
assert price>Q(".293")
defect=price-Q("1.002")*Q(".14")
assert defect>Q(".152")
assert Q(".069")*Q("14.720")*Q(".14") < defect
assert Q(".06")*Q("2.50")<defect
assert total_hi(28*grid)-1<Q("14.722")
# A test with one prescribed divisor of the index.
mark=Q(".30")*Q(1,15)*Q(2,5040)/Q(".04")
unavoidable=Q(7,6)-Q(".2")*Q("3.89")-Q(".30")
assert mark<Q(".0002")
assert unavoidable>Q(".088")
assert unavoidable*Q(".01")/Q(".16")/Q("4.28")>Q(".00128")
print("Marked arithmetic gap and model shortfall",float(mark),float(unavoidable*Q(".01")/Q(".16")/Q("4.28")))
print("Capped law checks passed.")
