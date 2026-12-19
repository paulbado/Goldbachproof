"""Directed rational estimates for the medium-prime correction to A/C_N.

Requires triple_charge_20261219.py in the same directory or on PYTHONPATH.
Only the numerical display uses floating point.
"""
from fractions import Fraction as Q
import triple_charge_20261219 as old

if not __debug__:
    raise RuntimeError('Run with assertions enabled')
G,S,K0,y=old.G, old.S, old.K0, old.y
K1=Q('1.68')
z=K1-y
a=Q('.957')
g=Q('9.38')
c=Q('.66')
blocks=[tuple(map(Q,row)) for row in [
    ('.395','.447','.008'),('.447','.475','.016'),('.475','.500','.026')]]
old.profiles['medium']=(a,36,18,4,7)

def log_ratio(r,upper=True):
    return Q(old.log_bound(r.numerator,r.denominator,upper),S)

# Pointwise coverage and elementary margins.
assert c*(K1-1)*(K1-Q('.5'))**2<=2*a/3
assert K1-2*blocks[0][0]+2*blocks[-1][2]<a
assert K1-3*blocks[0][0]<Q('.5') and 4*blocks[-1][2]<a
rmin=4*a/(3*z)-1-c*(z-1)**2
assert rmin>0
for p,q,b in blocks:
    assert rmin*p>b and a-b>Q('.90')

# Lower bound on the integrated saving from the squared differences.
# Rectangles in base-6000 units, with u and v indexed by right endpoints.
n=6000
def mesh(x):
    assert (n*x).denominator==1
    return int(n*x)
def saving():
    total=0
    Z,C=mesh(K0-y),mesh(K0-1)
    for i in range(n//2+1,Z//2+1):
        for j in range(i+2,min(C,Z-i)+1):
            total+=S*(j-i-1)**2*(C-j)//(i*j*n**3)
    return 2*c*Q(total,S)/(1-K0/2)

# The medium-prime charge on excluded pairs is largest at K1.
def extra_pairs():
    A=old.index(z)
    total=0
    for p,q,b in blocks:
        lo,hi=map(old.index,(p,q))
        sub=0
        for i in range(G//2,A//2):
            t=min(hi,G-i)
            if t>lo:
                sub+=old.up(old.log_bound(A-i,i,True)*old.log_bound(t,lo,True),i*S)
        total+=b*Q(sub,S)
    return 2*total/(1-K1/2)

# Single-vertex charge, the prime bonus, and changes to the first two
# moments in the harmonic law. The integral on [a-b,a] is increasing
# in the integration variable, so use right endpoints.
bonus=V=Jplus=Dplus=Q(0)
for p,q,b in blocks:
    bonus+=b*log_ratio(q/p,False)
    # integral of ((t-a+b)_+ - (t-a)_+)/t from a-b to 1.
    u=old.index(a-b)
    v=old.index(a)
    low=Q(sum(old.up(S*(i-u),i*G) for i in range(u+1,v+1)),S)
    V+=2*log_ratio(q/p)*(low+b*log_ratio(1/a))/(1-K1/2)
    q=min(q,y)
    w=log_ratio(q/p)
    Jplus+=b*(y*w-(q-p))
    Dplus+=b*((2*(K1-a)+b)*(y*w-(q-p))-y*y*w+(q*q-p*p)/2)
    assert 2*(K1-a)+b>y

save=saving()
cost=extra_pairs()
assert Q('.0321')**2>Q(1,972)
delta=Q('.0321')*(1+log_ratio(y/blocks[0][0]))/(16*g)
print('bonus',float(bonus),'extra single',float(V),'extra pair',float(cost),'saving',float(save))
for K in (K0,K1):
    R=K-a
    B=old.first(K,'medium')-Q('.000045')+bonus-V-cost+save
    J=R*y-y*y/2+Jplus
    D=(R**3-(R-y)**3)/3+Dplus
    score=g*B-g*g*D/16-g*J/16-y/96-delta
    slope=g*(R*y-y*y/2)/16+y/96-delta
    print(K,'B',float(B),'score',float(score),'slope',float(slope))
    assert score>Q('.6668')>Q(2,3) and slope>Q('.139')

# The original adjacent-gap test uses a different fixed cutoff.
a0=Q('.954')
assert c*(K1-1)*(K1-Q('.5'))**2<=2*a0/3
assert 4*a0/(3*z)-1-c*(z-1)**2>0
old.profiles['same']=(a0,36,18,4,7)
for K in (K0,K1):
    R=K-a0
    B=old.first(K,'same')-Q('.000135')+save
    J=R*y-y*y/2
    print(K,'G36',float(B-J/36),'G8',float(B-J/8))
    assert B-J/36>Q('.151') and B-J/8>Q('.1285')
