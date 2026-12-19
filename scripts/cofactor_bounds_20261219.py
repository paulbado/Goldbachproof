"""Rational checks for the cofactor CDF, moments and gcd energy.
Use Python 3 without optimization. No external dependency.
"""
if not __debug__:
    raise RuntimeError("Assertions must be enabled")
from fractions import Fraction as F

def lower(x):
    assert 1 <= x <= 2
    y = (x - 1) / (x + 1)
    return 2*sum(y**i / i for i in range(1,22,2))

def upper(x):
    y = (x - 1) / (x + 1)
    return lower(x) + 2*y**23 / (23*(1-y*y))

a, K, c, h = F(".94"), F(5,3), F(".2966"), F(".069")
V = 1-a-a*lower(1/a)
T = K-F(".5")-a-12*V+16*(1-a)**3/6
gap = T-F(".000085")+(1-2*h)*lower(1/(1-2*h))-2*h-(K-a-h)*c
assert 1-16*V>F(".96")
print("minimum gap above",float(gap))
assert gap>F(".000055")
remaining = c-2*upper(1/(1-2*F(".067")))
print("remaining fraction above", float(remaining))
assert remaining > F(".0088")


def rounded_upper(x):
    scale = 10**12
    return F((x*scale).__floor__()+1,scale)

a, c, h = F(".94"), F(".2966"), F(".069")
V = 1-a-a*lower(1/a)
slope=F(".675")
for K in [F(5,3),F(2)]:
    T = K-F(".5")-a-(12+16*(K-F(5,3)))*V+16*(1-a)**3/6
    gap = T-F(".000085")+(1-2*h)*lower(1/(1-2*h))-2*h-(K-a-h)*(c+slope*(K-F(5,3)))
    print("cardinality gap", K, float(gap))
    assert gap>F(".000055")

n=1024
J=F()
for i in range(n):
    x=1+F(i+1,2*n)
    y=F(3,2)+F(i,6*n)
    J+=rounded_upper(upper(2*x-1)/x)/(2*n)+rounded_upper(upper(1/(y-1))/y)/(6*n)
print("J upper",float(J))
assert J<F(".205")
assert upper(F(3,2))/F(5,3)<F(".25")
assert upper(F(2))**2/2<F(".2403")
assert upper(F(2))**3/3<F(".112")
c2=c+slope/3-upper(F(54,46))
print("high range retained fraction",float(c2))
assert c2>F(".3612")
k=F("1.44")
assert c-k*F(".205")==F(".0014")
assert F(".3612")-k*F(".2403")>F(".0151")
assert F(".0151")*F(".04")**2/8>F(".000003")
for K in [F(5,3),F("1.96")]:
    e=F(".0014")+(slope-k/4)*(K-F(5,3))
    assert e*(2-K)**2/8>F(".000003")
assert c*c/F(2,3)>F(".131")
assert F(".3612")**2/F(".96")>F(".131")
assert 2*k*F(".0014")>F(".004")
assert c*c/F(".205")>F(".429")
assert F(".3612")**2/F(".2403")>F(".429")
print('Checks passed')


# Every pair per row, clipped at both ends of the cofactor range.
K0=F(5,3)
T0=K0-F(".5")-a-12*V+16*(1-a)**3/6
Tbase=F(".20506")
assert 1-16*V>F(".97")
assert T0-F(".000085")-F("1.06")*2*upper(1/(1-2*F(".00001")))>Tbase
def square_weight(K):
    R=K-a
    return F(29,81)*R**3-(1-a)*R**2/9
assert Tbase**2 > F(".3141")*square_weight(K0)
assert 2*Tbase*F(".97")>F(".3141")*F(29,27)*F("1.06")**2
for lo,hi in [(F("1.96"),F("1.98")),(F("1.98"),F(2))]:
    d=hi-F("1.96")
    loss=F("1.06")/3*2*upper((F(".5")+d)/(F(".5")-d))
    retained=Tbase+F(".97")*(lo-K0)-loss
    assert retained>F(".374")
    assert retained**2>F(".3141")*square_weight(F(2))

# Monotone factors on each interval give one-sided Riemann sums.
# On [3/2,5/3] take g at the left and the increasing weight at the right.
n=4096
omega=lambda v:max(v-a,(K0-a)/3)
energy=F()
weighted=F()
for j in range(n):
    x=1+F(j+1,2*n)
    y=F(3,2)+F(j,2*n)
    z=F(3,2)+F(j,6*n)
    gx=rounded_upper(upper(2*x-1)/x)
    gy=rounded_upper(upper(1/(y-1))/y)
    gz=rounded_upper(upper(1/(z-1))/z)
    energy+=(gx*gx+gy*gy)/(2*n)
    weighted+=gx*omega(x)/(2*n)+gz*omega(z+F(1,6*n))/(6*n)
print("upper sums for geometric and weighted profiles",float(energy),float(weighted))
assert energy<F(".0777")
assert weighted<F(".09293")
assert F(".314")>4*F(".0777")
assert (K0-a)*upper(F(3,2))/K0 < F(".18")
assert F(".18")+F(".2403")/3 < F(".261")
assert Tbase-F("2.2")*F(".09293")>F(".00060")
assert F(".97")-F("2.2")*F(".261")>0
# For K>1.96 use the sharper derivative bound from the shorter first interval.
assert F(".18")+F(".463")*(a+F("1.06")/3-1)/3 < F(".226")
assert F(".374")-F("2.2")*(F(".09293")+F(".226")/3)>F(".00060")
assert F(".00060")/(F("1.06")*5000)>F("1e-7")
assert F(2,3)*upper(F(2))<F(".463")
print("All cofactor and exact gcd checks passed.")
