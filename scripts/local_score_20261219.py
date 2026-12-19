"""Exact local-normalization certificates. Reuses only the integral helper."""
from fractions import Fraction as F
from functools import lru_cache
from short_hybrid_20261219 import pair, up, index, grid, scale

if not __debug__:
    raise RuntimeError('Run with assertions enabled')

alpha, x0, y = F('.946'), F('.00001'), F('.499')
K0 = F(5,3)
assert 2*x0/(F('.5')-x0)<F('.000045')

@lru_cache(None)
def single(K):
    A,k = index(alpha),index(K)
    return F(sum(up(scale*16*(i-A),i*(5*grid-k-2*i))
                 for i in range(A+1,grid+1)),scale)

def bounds(K,dual,g):
    r=K-alpha
    first=K-F(1,2)-alpha-single(K)-pair(K,dual,alpha)-F('.000045')
    j=r*y-y*y/2
    d=(r**3-(r-y)**3)/3
    penalty=g*j/16+y/64
    return g*first-g*g*d/16-penalty,penalty

for end,dual,g,base,extra in [
  ('1.67',False,'6.91','.358','.109'),
  ('1.68',False,'6.24','.302','.099'),
  ('1.67',True, '7.54','.428','.118'),
  ('1.68',True, '7.05','.388','.111'),
  ('1.69',True, '6.48','.339','.103'),
  ('1.70',True, '5.83','.283','.093')]:
    val=min(bounds(k,dual,F(g))[0] for k in (K0,F(end)))
    slope=bounds(K0,dual,F(g))[1]
    assert val>F(base) and slope>F(extra)
    print(end,'sixth' if dual else 'fourth',float(val),float(slope))


# Normalized upper bound via the variance note.
V=16*F(1490595879,1394168776)*(1/F('.501')-1)
assert V<F('17.039')
z=2*487
m=128*F(15,7)*F('3.076')
assert z>m and (z-m)**2>z*F('17.039')
