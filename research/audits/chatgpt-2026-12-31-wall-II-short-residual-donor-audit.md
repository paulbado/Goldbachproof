# Refutation of the previous adaptive donor field under short-residual common marks

- Lane: ChatGPT sieve/distribution, PI Idriss Olivier Bado; 2026-12-31 UTC.
- Sources: 0ca9e9b5043e391d273c3d6d1138595bfe5a33c7 (new common marked BV envelope), a70d878b41110d770828f86f5e9a00a2aaf379aa (rational verifier), prior polygon-redistribution note/script/exceptions on sprint branch (source main 715bb7a, sprint d09c88e), polygon theorem ed1f6c4.
- Status: exact arithmetic obstruction for that FIXED conditional donor field assuming the new marked analytic proof; not a refutation of all relaxed fields, not a new global cost certificate. No Lean executable, no paid calls.

The previous adaptive insertion g occupies trimmed cells indexed i=501..706,j=1291..1413, with trimming e=10^-6, widths .001−2e=.000998. Height h_ij is computed exactly from source cap, sparse exceptions and old asymmetric cap. Thus for each whole trimmed s interval I_j=(j/1000+e,(j+1)/1000−e), insertion marginal is CONSTANT
    F_j=.000998 sum_i h_ij.
The original field may contribute additional nonnegative density but is not needed for this obstruction. Donor sequence has K=5/3+o(1). For each such I_j the new bound f_all(s)<=E_K(s)-G_j applies, with G_j obtained from its parent slab. Since E_(5/3) is decreasing in s, its UPPER bound over I_j is Emax_j=2/(j/1000+.5-5/3). Unlike earlier comparisons using E at right endpoint, this is sufficient to refute on the ENTIRE trimmed interval.

Example j=1384, G_j=1.4378:
    F_j=10593271/1250000=8.4746168
    Emax_j-G_j=6328193/815000
    F_j-(Emax_j-G_j)=144654923/203750000>0.70.
The strict gap survives K=5/3+o(1). No cancellation by the original field can help, since density is nonnegative.

Companion Python Fraction test computes 46 whole trimmed s-columns with positive excess. Maximum whole-column excess >.7129 at j=1389. A necessary weighted reduction of the fixed insertion field with no relocation is bounded below by
    L=sum_j (j/1000)*.000998*(F_j-Emax_j+G_j)_+
      = .022814422751106626... > .0228.
The exact numerator and denominator are printed by the test. Consequently any subfield of the prior insertion respecting this new envelope has weighted mass at most
    1.17507437142523-.0228 <7/6.
This does NOT forbid a distinct modified donor field reallocating mass to other columns or u regions, nor bound actual total cost. High-t bound separately passes old conservative test (minimum slack >1.05). The older common-mark envelope of 3ef9104 did not refute this field. This quantitative obstruction is new, conditional only on the strengthened all-u analytic bound.

First remaining lock: optimize/rebuild joint relaxed witness under new product envelope (and all existing joint-mark constraints), or use strengthened bound in a rigorous capacity theorem giving full expected budget. Need genuine Wall II dispersion to conclude; Omega and Goldbach remain open.
