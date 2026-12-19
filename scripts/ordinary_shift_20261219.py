"""Rational margins for genuine simultaneous prime realizations of a quotient gap."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

def log_interval(x):
    """Lower and upper bounds from the odd series, for 1 <= x <= 2."""
    assert 1 <= x <= 2
    y = (x-1)/(x+1)
    terms = 12
    low = sum(2*y**(2*j+1)/(2*j+1) for j in range(terms))
    return low, low + 2*y**(2*terms+1)/((2*terms+1)*(1-y*y))

lo = lambda x: log_interval(x)[0]
hi = lambda x: log_interval(x)[1]
k0,k1 = Q(5,3),Q('1.68')
z0,top = Q('.500001'),Q('.999998')
gamma,alpha = Q('.00002'),Q('1e-6')
eta,nu = Q('1e-7'),Q('1e-8')
peel = gamma*hi(Q(2))+2*alpha
trim = Q('3e-6')
assert hi(Q(2))*hi(2*z0/top)<trim
assert peel < Q('16e-6')
assert peel+Q('8.1')*(z0-Q('.5')) < Q('25e-6')

# The ordinary-pairs endpoint inequalities used in the initial count.
assert lo(Q(2))>Q('.6931') and hi(Q(2))<Q('.6932')
assert lo(Q(3,2))>Q('.4054') and hi(Q(4,3))<Q('.2877')
def triple_upper(h):
    return (h*h-h)/6+hi(1+2*h)/12
J53 = (lo(Q(2))**2/2 - (Q(1,3)-Q(2,3)*lo(Q(3,2)))/2
       - Q(3,10)*(Q(7,36)-Q(4,9)*lo(Q(3,2))))
assert J53-2*triple_upper(Q(1,6))>Q('.2027')
assert lo(Q(2))**2/2-2*triple_upper(Q(1,2))>Q('.2027')

# Each of the first two strips costs at most its width divided by two.
initial = (Q('.2027')-eta/2-trim-3*nu-32*eta
           -Q('25e-6')-Q('.0006')-2*nu)
print("lower bound for whole family",float(initial))
assert initial>Q('.202')

edge_target=Q('8e-7')
def check(name,width,xlo,xhi,z,exponent_b,exponent_starts,sigma,edge):
    print(name,"edge fraction lower",float(edge))
    assert edge>edge_target
    assert xlo>=Q('.0671') and xhi<=Q('.499')
    assert exponent_b<xlo
    assert exponent_b+exponent_starts<z
    assert z+xhi<1
    # Number of discarded starts, divided by M, at most:
    light = 9*width*Q('5e-6')
    assert (edge_target-light)/9 > Q('5e-8')
    assert edge_target-light-18*Q("2.5e-8") > Q("3e-8")
    assert sigma<=36

for name,lower,upper,z,B,S in (
        ('A','.0671','.0677','.777','.067','.7099'),
        ('B','.2501','.2507','.690','.250','.4399')):
    l,r,z,B,S=map(Q,(lower,upper,z,B,S))
    t=k0-r
    assert 2*z<t and k1-l-z<top
    assert k1-l<3*z
    # Integral log((t-z)/z)/t is increasing on the relevant range.
    density=lo((t-z)/z)/t
    pruning=gamma*hi((k1-l-z)/z)+2*alpha
    edge=(r-l)*(density-Q(1,36))-pruning-nu
    check(name,r-l,l,r,z,B,S,Q(36),edge)

a,b=Q('1.494'),Q('1.501')
density=min(lo(2*a-1)/a,lo(1/(b-1))/b)
sigma=Q('2.19')
edge=(b-a)*(density-1/sigma)-trim-peel-nu
check("C",b-a,k0-b,k1-a,z0,Q('.0675'),Q('.4325'),sigma,edge)
