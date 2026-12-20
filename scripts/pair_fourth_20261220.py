"""Strict numerical margins for the product-window and Selberg proposals."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Enable assertions")


def upper_log(x):
    assert x > 1
    t = (x - 1) / (x + 1)
    return sum(2*t**j/j for j in range(1, 100, 2)) + 2*t**101/(101*(1-t*t))


Z, z, level = map(F, [".0888", ".08332", ".16665"])
rho, eps, x, y = map(F, [".001", ".000001", ".022", ".068"])
assert 2*z < level < F(1,6)
assert 2*Z-level < x and rho < x and Z+rho < level
assert 2*Z < F(".19")
smooth_loss = F(3,2)*Z*(eps/rho)**2
side = Z - smooth_loss
central = side - (Z-z)*(upper_log(Z/y)+F(3,2)*(x/z)**2)
assert central > F(".08676428") > 1/F("11.526")
assert side == F(".0887998668") > 1/F("11.262")
print("Certified local multipliers 11.526 and 11.262")

smin, smax, cmin = level-Z, Z+rho, level-Z-rho
assert 5*Z < F(4,9) and 11*Z < 1
assert smin-y > 0 and smax-x <= y
assert smax+y < F(1,6)-F(".008")
assert F(1,6)+F(".008") < level+cmin/2-y/4
for left,right,theta in [(".852",".889",F(1,8)), (".889",".908",F(0))]:
    lmin, lmax = F(left)-F(2,3), F(right)-F(2,3)
    nmin, nmax = 1-F(right), 1-F(left)
    assert 2*smax < lmin and smax < nmin
    assert lmax < level+(1-2*theta)*cmin
    assert nmax < (F(1,2)+theta)*(level+cmin)
print("All central and side comparisons passed")

for alpha,gamma,offset in [(".05",".074",".01"), (".055",".074","0")]:
    a,c,r = F(alpha),F(gamma),F(offset)
    s = 2*a
    assert 3*a < F(1,6)-r and 4*(F(1,6)+r-a)<3*(a+2*c)
    assert s+c>F(1,6) and 3*(s+c)-s<F(4,9) and 6*(s+c)-s<1
print("Two marked level examples passed")
