"""Rational arithmetic for the height argument. No dependency outside Python 3."""
from fractions import Fraction as F
from math import factorial

def log_upper(x):
    """Use range reduction and the positive arctanh series with a geometric tail."""
    assert x >= 1
    if x > 2:
        return log_upper(F(2)) + log_upper(x / 2)
    z = (x - 1) / (x + 1)
    assert isinstance(z, F) and 0 <= z <= F(1, 3)
    return 2 * (sum(z**j / j for j in range(1, 30, 2))
                + z**31 / (31 * (1 - z**2)))

def main():
    if not __debug__:
        raise RuntimeError("Run without -O to keep the rational assertions")
    theta = F(".9006")
    for k in (F(5,3),F("1.8001")):
        gap = k-theta-F(36,7)*log_upper((18-4*k-7*theta)/(11-4*k))
        assert gap > F(".0002")
    assert (2*theta-1)*F(3,5) == F(".48072")
    print("Dispersion consequence: both endpoint gaps exceed .0002")
    # Compact-band estimate for K >= 16.
    assert F(133900, 59) < F(45391, 20)
    assert F(45391, 20) < sum(F(3091,400)**j / factorial(j) for j in range(20))
    print("f(16) < 15.955")
    # Refinement on 31/2 <= K <= 16.
    p, r = F(2,29**2 * 32), F(88,30*29*32)
    for k_lo, k_hi, x, y in [
        (F("15.5"), F("15.6"), F(".000256"), F(".000280")),
        (F("15.6"), F(16), F(".000242"), F(".000265")),
    ]:
        for t, d in [(F(".99"), x), (F(".999"), y)]:
            g = ((F("1.5")*t-F("1.0004"))*(p+r) - p*(k_hi-F("1.5")*t+F(".016"))) / 2
            assert g > d + F(1, 10**6)
        budget = (F(1,2) + F(8,7)*log_upper(F(15,8)) + 2*log_upper(F(100,3))
                  + 2*log_upper((F(".01")+x)/(F(".001")+x))
                  + 2*log_upper((F(".001")+y)/y))
        assert budget < k_lo - F(".02")
        print(f"{float(k_lo)} <= K <= {float(k_hi)}: budget < {float(k_lo-F('.02')):.2f}")
if __name__ == "__main__":
    main()
