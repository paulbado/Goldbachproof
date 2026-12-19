"""Rational check of both endpoint costs and uniform K monotonicity."""
from fractions import Fraction as F

def log_upper(x):
    assert F(1) < x < F(2)
    z = (x-1)/(x+1)
    return sum(2*z**i/i for i in range(1, 21, 2)) + 2*z**21/(21*(1-z*z))

def term(num, shift, slope, lo, hi):
    return F(num, slope)*log_upper((shift-slope*F(lo))/(shift-slope*F(hi)))

def iw(lo, hi): return term(8, 6, 7, lo, hi)

def fv(hi): return term(28, 14-F(5,3), 10, ".60", hi)

plain = iw(".5", ".60")+fv(".755")
improved = (iw(".5", ".546")+term(32, 28, 35, ".546", ".571")
            +iw(".571", ".60")+fv(".756"))
assert F(".156")*28/(14-2-F("7.56"))**2 < 1
assert plain < F("1.16137") < F(7,6)-2*F(".002")
assert improved < F("1.16623") < F(7,6)-2*F(".0002")
print("At .755 integral < 1.16137 and at .756 integral < 1.16623.")

higher = F(1,2) + F(8,7)*log_upper(F(15,8)) + 2*log_upper(F(1,3)/(1-F('.756')))
assert higher < F('1.85')
print("Above K=2 the cost is below 1.85.")
