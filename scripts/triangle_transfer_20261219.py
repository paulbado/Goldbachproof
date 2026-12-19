"""Composite deficit thresholds via conductor splitting. Exact checks.
Requires NumPy and the earlier directed rough-count tables.
"""
from fractions import Fraction as F
import numpy as np
from signed_pair_deficits_20261219 import cu, cl, el, H, S
if not __debug__:
    raise RuntimeError("Enable assertions")

K = F("1.68")
assert 3*K-5<F(".06")<1-11*K/20==F(".076")
assert 1-K/2==F(".16")
a = F("1.3355")
assert 1-a*(K-1)<F(".11") and a>F(4,3)
n = 1200
scale = 10**8
def up(x):
    return -(-x*scale//1)
# u_i=1/2+.18*i/n. In grid ticks 2u+v=1.5+.18*(2i+j)/n.
inv_u_den = 50*n+18*np.arange(n,dtype=np.int64)
cc = np.array([up(max(F(1,3),1-a*(F(".68")-F(".18")*j/n)))
               for j in range(2*n+1)],dtype=np.int64)
def multiplier(x,k):
    # Level with the 0.076 floor. The u/8 refinement is unnecessary here.
    d = max(F(".076"),min(F(".16"),F(".5")-F(".18")*k/n))
    j = -(-H*x*d//1)
    return F(int(cu[j]),S)/d

def cost(xL,xU,RL,RU,discount):
    # W + (R-B) - discount*R bounded below by the final reserve.
    price = multiplier(xU,0)-(1-discount)*RU
    assert 0<price<F("2.31")
    excess = np.array([up(max(0*F(1),multiplier(xL,k)-(1-discount)*RL-price))
                       for k in range(3*n+1)],dtype=np.int64)
    assert excess.max()<14*scale and cc.max()<=scale
    assert 14*scale*scale*4<2**63 and 60*n*scale<2**63 and (100*n)**2*scale<2**63
    j = np.arange(n,dtype=np.int64)
    part=0
    for i in range(n):
        inv = -(-(100*n)**2*scale//(inv_u_den[i]*inv_u_den))
        idx = 2*np.minimum(i,j)+np.maximum(i,j)+3
        val = -((-excess[idx]*cc[i+j+2])//scale)
        part += int(np.sum(-((-val*inv)//scale)))
    extra = F(part,2*n*n*scale)*F(".18")**2
    reserve = 1-F(".70779636")-price*F(".1281034")-extra
    print(xL,xU,'required ratio',float(1-discount),'coefficient, extra, reserve',
          float(price),float(extra),float(reserve))
    return reserve
assert F(int(cl[H*28])+int(el[H*28]),2*S)-1>F("14.720")
for row in [(53,28,"26.968","14.472",".044"),(28,28,"14.472","14.472",".053"),
            (25,25,"12.329","12.329",".006"),(28,28,"14.720","14.720",".069")]:
    x,y,L,U,t = row
    floor = {(53,"26.968"):".0926",(28,"14.472"):".0984",
             (25,"12.329"):".0104",(28,"14.720"):".1302"}[x,L]
    assert cost(x,y,F(L),F(U),F(0))>F(floor)
    assert cost(x,y,F(L),F(U),F(t))>F(".00015")
print("All triangle comparisons passed.")
