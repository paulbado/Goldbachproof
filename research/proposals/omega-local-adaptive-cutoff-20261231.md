# Lemma Ω — height-adaptive local exceptional exponents

- **Author/lane:** ChatGPT analytical, PI Idriss Olivier Bado.
- **Date:** 2026-12-31 UTC.
- **Base main:** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Task:** issue #1 / Ω / adapt actual prime local dispersion.
- **Status:** proved local corollary, no pointwise conclusion.
- **Dependencies:** 3c67c599581516b28da683e6ef2a929962356265 (local additive LS; primary MV1973 Thm1 Eq1.4 and §2 duality); d064488ee4a50143489b4349c3a786313fb71173 (H++ tail, primary/endpoint audit). Same fixed ε>0 and uniform K∈[5/3,2−ε].

## Statement and proof

For a fixed cutoff θ let R_θ analogously restrict q≤P^θ. The exact proof of B in 3c67c599 works with .911 replaced by θ throughout and yields exception count O((M+P^(2θ))log²P/P) for R_θ>(θ−.5+.001)P in every interval of M consecutive even heights. The mean is (θ−.5+o(1))P, and the additive large sieve spacing is P^(−2θ). By H++ tail the good heights satisfy Ω η=.002 if

    G_θ(K)=K−θ−6 log[(5−K−2θ)/(3−K)] > .003.

For fixed θ<1, G is concave in K: derivative 1−12(1−θ)/[(3−K)(5−K−2θ)] has negative derivative, so the minimum on any closed band is at an endpoint. Write x=2(1−θ)/(3−K), 0<x<1. The seven-term alternating logarithm partial sum is an exact rational upper bound:
    log(1+x) ≤ sum_(j=1..7) (−1)^(j+1) x^j/j.
The following rational endpoints and θ therefore have strictly certified G minimum lower than true minimum but >.003 (display rounded down):

K band | θ | min lower bound for G | local scale exponent 2θ−1
---|---:|---:|---:
[5/3,1.7] | .911 | .00380545 | .822
[1.7,1.75] | .909 | .00483032 | .818
[1.75,1.85] | .906 | .00334157 | .812
[1.85,1.9] | .902 | .00374780 | .804
[1.9,1.95] | .901 | .00591265 | .802
[1.95,2] | .900 | .00387856 | .800

All band endpoints treated by evaluating the exact rational expressions. For each eligible window within a single height band, M≥P^(2θ−1)log^(2+B)P with B>0 suffices for exceptional fraction O(log^(−B)P). In the last band this improves the .822 power to .800. The finite interval bound is uniform in start; the H++ tail has the previous asymptotic endpoint quantifiers.

## Verification

Standalone exact checks (Python Fraction):

```python
from fractions import Fraction as F
rows=[(F(5,3),F(17,10),F(911,1000)),(F(17,10),F(7,4),F(909,1000)),(F(7,4),F(37,20),F(906,1000)),(F(37,20),F(19,10),F(902,1000)),(F(19,10),F(39,20),F(901,1000)),(F(39,20),F(2),F(9,10))]
for a,b,t in rows:
    def lo(k):
        x=2*(1-t)/(3-k)
        assert 0<x<1
        return k-t-6*sum((-1)**(i+1)*x**i/i for i in range(1,8))
    assert min(lo(a),lo(b))>F(3,1000)
```

Passed all six exact rational checks; Lean/lake unavailable. No paid API, rerun, main or workflow changes.

**First lock:** eliminate all individual exceptional heights, not simply quantify their local sparsity. No claim that an almost-all result proves Ω or Goldbach.
