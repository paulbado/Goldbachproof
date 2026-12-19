"""Rational margins for simultaneous degree cores at distinct prime ranks."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
if not __debug__:
    raise RuntimeError("Enable assertions")
env = run_path(str(Path(__file__).with_name("signed_pair_deficits_20261219.py")))
a = F(2671,2000)
mu = 1-a/2
x = 41
H,S,log2 = env['H'],env['S'],env['log2']
Rlo = F(int(env['cl'][x*H])+int(env['el'][x*H]),2*S)
Rhi = F(int(env['cu'][x*H])+int(env['eu'][x*H]),2*S)
V = F(int(env['tail'][10][x]),S)
def price(K):
    d1,d2 = (3-K)/6,1-K/2
    i,j = int(H*d1*x),int(H*d2*x)
    assert i>=j and j>2*H
    # Evaluate both ratios at the previous mesh point, by monotonicity.
    U = F(int(env['cu'][i])*H*x,S*i)
    D = F(int(env['el'][j])*H*x,S*j)
    assert U>=Rlo and Rhi>=D
    return log2*(U-Rlo+(a/2)*(Rhi-D)+mu*V)+a*V/(4*F(5,3)-2)
def singles(K):
    b = K-1/a
    return 6*a*max(0,1-b)**2/((3-K)*b)
d = F(1,10**6)
ratio = 1/(1-d)
top = F("1.680002")
mid = F("1.748")
assert F('1.68')*ratio<top and F('1.7479')*ratio<mid<1+1/a
assert mu == F('.33225') and mu < F(1,3)
assert a*(5-3)>1
low = F('.70779636')-a/2  # H++ in original_kernel_20261219.py
assert price(top)<F('.00085')
for k,e in [(top,low),(F('1.70'),singles(top)),(mid,singles(F('1.70')))]:
    v=mu-e-price(k)-F('.42')*log2
    print("Endpoint, transfer, initial surplus",float(k),float(price(k)),float(v))
    assert v>F('.000231')
# High band, uniform Dickman bound with epsilon/4 <= 1/12.
gap=2*F(1,12)**3/(10*9*8*7)
assert log2*(1+a/2)*gap<F('.000001')
assert singles(F('1.7479'))<F('.000006')
# Two-variable sieve. Upper exponents for Q and T/Q.
z=F('.16')
xi=F('.001')
assert F(5,3)-2*z-ratio>F('.34')
assert F(1,2)+3*z+(ratio-1)/2+3*xi/2<F('.983')
terminal=(2/z**2)*(ratio-1)
assert terminal<F('.000079')
# Lower endpoint strip via 2 log(1/(1-2d)), upper via 12 times that log.
strips=14*2*d/(1-2*d)
assert strips<F('.000029')
loss=F('.000079')+F('.000029')+F('.00001')+d
assert F('.000231')-loss>F('.00011')
for t,init,theta,b,ret in [
    ('.42','.00011','.000005','.00004','.000017'),
    ('.42','.040','.001','.03','.001'),
    ('.47','.006','.0002','.003','.001')]:
    t,init,theta,b,ret=map(F,(t,init,theta,b,ret))
    if init>F('.001'):
        assert mu-F('.000007')-t*log2-loss>init
    final=init-12*log2*theta-b-2*F('.000005')-4*F(1,10**7)
    print("Threshold, surviving normalized surplus",float(t),float(final))
    assert final>ret
for k,cap,h in [(top,F('7.54'),F('.055')),(mid,F('17.2'),F('.024'))]:
    assert max((1-a*(1-d)*(2-k))/(1-11*k/20),1/(1-k/2))<cap
    assert cap*h*h<F('.42')*h+F('.00004')
assert F('.03')/6==F('.005')
print('All rank-layer comparisons passed.')
