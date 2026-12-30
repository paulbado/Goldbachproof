# Wall II. Grouped witnesses and a disjoint composite-divisor gain in the reciprocal strip

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, PR #138
- **Date:** 2026-12-28 UTC
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a; research source ee7a6b659161add6cd66530d4b61946e9c8bc863.
- **Task ID:** issue #1 / Mur II / primo-radius, including N=3p+3.
- **Status:** proposed unconditional quantitative refinement, independently reviewable; analytic inputs as in SC, with a separate exact rational certificate. Not a Goldbach proof, effective threshold, or Lean-compiled result.
- **Assumptions:** James Maynard, [Primes in arithmetic progressions to large moduli III, Theorem 1.2, p. 3](https://arxiv.org/pdf/2006.08250#page=3); classical PNT and Mertens formulas, e.g. [Garcia and Lee §1](https://arxiv.org/pdf/2007.10313). Maximal Bombieri–Vinogradov and interval Brun–Titchmarsh as explicitly referenced in SC. No independence hypothesis, GRH, EH or additional paid API run.
- **Dependencies:** [Reciprocal strip coverage](chatgpt-2026-12-28-wall-II-reciprocal-strip-coverage.md) (SC), in particular its shape (A), discrepancy bound (1), harmonic convolution (5), and first-prime signed obstruction (3)–(4). [Reciprocal cutoffs](chatgpt-2026-12-28-wall-II-reciprocal-cutoffs.md) (RC). The accompanying [certificate](../scripts/chatgpt_reciprocal_grouped_certificate.py) uses only Python standard-library integer/rational arithmetic.

## Statement

Retain all notation and hypotheses of SC. In particular, N is an arbitrary even integer tending to infinity; L=log N, ell=log L, K is the largest power of two at most sqrt(N)/L^B, R=N/K, B sufficiently large and fixed. Eligible m in (K,R) are squarefree and coprime to N. A modulus is covered if some coprime divisors f,g have exponents u=log(f)/L, v=log(g)/L satisfying

    .001 <= u <= .049,    u+v >= .100005,    .6u+v <= .099995.         (A)

The uncovered set U is the same set as in SC; we improve the certified lower fraction of the covered set, rather than enlarging shape (A). Uniformly on complete dyads in the strip the covered fraction in reference weight 1/phi(m) is at least

    0.17087637 + o(1) > .17

for all sufficiently large N. The certificate establishes a lower bound strictly greater than .17087637; the displayed decimals in the proof are for reporting, not assumptions. Thus the conclusion of SC §4 strengthens to

    W_U := sum_{m in U} H_m/phi(m)
        <= (1.66+o(1)) B^2 ell^2 phi(N)/N,   H_m=log(R/m).            (1)

Under exactly the hypothetical zero and low-range hypothesis (3) of SC, its signed obstruction strengthens to

    sum_U H_m y_m/phi(m) / W_U
       >= (exp(2 gamma)/(8 log(2)*1.66)-o(1)) eta/(B^2 L)
       > .34 eta/(B^2 L).                                           (2)

Here U must have positive mass in that situation, y_m is the centered and Möbius-signed error defined in SC, and eta is a fixed positive number less than 8 log 2. This is an improvement from the certified .3325977 coefficient to .3446193. A bound at the latter scale is still needed; there is no claim of uniform control of the actual residual error.

## Proof or derivation

### 1. Extend the marked-prime moment identity

Let X=N^(.5+o(1)) uniformly in the reciprocal strip, and use the probability notation E_X for normalized weight 1/phi(m) on eligible m in (X,2X]. This is not a random model of primes. For every squarefree marked product a coprime to N with a<=N^(.5-delta0), where delta0>0 is fixed,

    sum_{m in (X,2X], a|m} mu(m)^2 1_{(m,N)=1}/phi(m)
       = log(2) phi(N)/(Na) + O_F(1/(a L^F)).                        (3)

Indeed the convolution in SC §3 applies without the former four-prime restriction: after writing m=ab, the harmonic scale X/a is at least N^(delta0/2) for large N. The Euler-product absolute coefficient moment at exponent 1/ell is ell^O(1), uniformly for Na of size at most N^2, by the same split at L and the bound on the number of prime divisors of Na. The small coefficient indices give a power-saving harmonic interval error, and the large indices save every log power since the scale is a fixed positive power of N. The main factor phi(Na)/(Na)/phi(a) is phi(N)/(Na). This also works for subintervals (X,tX], 1<=t<=2, with log t in place of log 2 and uniform absolute error.

In particular, if up to a fixed number of distinct primes are marked in fixed positive log-exponent intervals and their total exponent stays below .5 by a fixed margin, their summed factorial moment under E_X is the corresponding integral with reciprocal prime measure ds/s, plus o(1). More explicitly, sum the right side of (3) over the allowed tuples: the sum of 1/a is O(1) by Mertens, and the relative normalizing loss N/phi(N) is O(ell). Removing coincident primes costs o(1) by the reciprocal-square bound; removing primes dividing N costs at most O(L/N^.001) in the intervals used below. Uniformity therefore holds even for growing first missing prime r. We use only finitely many cells, independent of N.

### 2. Group all witnesses with the same second prime

The former pair count overcounts when a single g has multiple f witnesses. Instead group those witnesses before Bonferroni. Take J=20000, second-prime cells I_j=(j/J,(j+1)/J], J/20<=j<J/10. Define

    a_j=max(.001,.100005-j/J),
    b_j=min(.049,(.099995-(j+1)/J)/.6),
    A_j=(a_j,b_j].

Discard empty A_j. Every f in A_j and g in I_j satisfies (A); the f and g ranges are disjoint. Put w_j=log((j+1)/j), lambda_j=log(b_j/a_j), and lambda_jk=integral_{A_j union A_k} ds/s.

For each eligible m let Z(m) number distinct prime divisors g with exponent in some retained I_j and with at least one prime divisor f in A_j. Then 1_covered >= 1_{Z>0} >= Z - binom(Z,2).

Write V_d(n)=sum_{h=0}^d (-1)^h binom(n,h) and P_d(t)=sum_{h=0}^d (-t)^h/h!. The binomial void bounds V_odd(n)<=1_{n=0}<=V_even(n) hold for every nonnegative integer n, by finite inclusion-exclusion. With n_j the number of prime factors in A_j, the hit indicator is at least 1-V_8(n_j). In each term after marking g, (3) applies: g and up to eight distinct f factors have total exponent at most .1+8*.049=.492. Thus

    E_X Z >= S1+o(1),
    S1=sum_j w_j (1-P_8(lambda_j)).                                 (4)

For distinct g,h with cells j,k, the simultaneous hit indicator is exactly

    1 - 1_{n_j=0} - 1_{n_k=0} + 1_{n_{j union k}=0}.

Bound this above by 1-V_5(n_j)-V_5(n_k)+V_6(n_{j union k}). The marked-product exponent is at most 2*.1+6*.049=.494. Consequently,

    E_X (Z(Z-1)) <= S2+o(1),
    S2=sum_{j,k} w_j w_k
       [1-P_5(lambda_j)-P_5(lambda_k)+P_6(lambda_jk)].               (5)

This includes j=k (distinct g,h in the same cell); it does not include g=h. In particular the joint hit is not replaced by a product of independent hits. The two sets A_j and A_k can overlap heavily, so even a model with independent prime divisibility would not justify such multiplication.

The rational certificate encloses the 966 retained cells. Lower S1 is 0.19602985707156..., upper S2 is 0.05767733916087..., and therefore

    fraction of grouped-prime coverage >= 0.16719118749... + o(1).

### 3. A further disjoint event from three small prime factors

A second event is missed by the grouped-prime construction but satisfies the same Maynard shape. Require exactly three distinct prime factors of m with exponent in T=(.025,.049], and none in D=(.05,.1]. The three T factors must have exponents x<y<z in distinct cells of width 1/10000. Require their cells to satisfy

    x+y+z >= .100005,     x+y+.6z <= .099995

throughout. Then f is the largest-exponent prime, g the product of the two others, f and g coprime. Conditions (A) hold, so the entire event is covered. The absence of a factor in D ensures disjointness from the event Z>0, even if m has other small prime factors outside T.

Let Q be the union of the accepted triples of cells, and

    t3=integral_Q dx/x dy/y dz/z,   Lambda=log(.049/.025)+log(.1/.05)
                                        =log(98/25).

Mark the three primes in those cells. The exact three-factor and no-D requirement is an absence condition on additional factors in T union D, excluding the three marked primes. Use the lower void polynomial V_3. Its terms have total exponent at most 3*.049+3*.1=.447, so (3) applies to all configurations. Omitting the three marked primes from additional prime sums changes the limiting reciprocal moments by o(1). Each qualifying m is counted once, since there are exactly three T factors. We obtain

    fraction of additional coverage >= t3 P_3(Lambda)+o(1).

The certificate uses cell indices i<j<k in 250,...,489. The lower constraint is i+j+k>=1001, and the upper constraint is 5(i+j+2)+3(k+1)<=4999. These are sufficient with the indicated closed/open endpoints. Summing integer prefix weights gives lower t3=0.02593192261149..., lower P_3(Lambda)=0.142110050102, and lower extra fraction 0.00368518682156....

The two disjoint fractions sum to at least 0.17087637431269...+o(1); compare exactly with 17/100 as in the certificate. No assertion about the distribution of the source primes i is made here.

### 4. Arithmetic consequences

SC §2 already applies Maynard to the entire shape (A), regardless of whether the selected divisors are prime or composite. In particular its absolute discrepancy estimate on the covered moduli is unchanged. Summing the improved reference fraction over complete dyads, replacing H_m by its dyadic endpoint at total cost O_B(ell phi(N)/N), and including the final incomplete dyad as in SC §4 gives (1): 2*(1-.17)=1.66. Substituting (1) in the unchanged signed obstruction proof of SC §5 gives (2). In that proof beta_r S N/phi(N) >= (exp(2 gamma)-o(1)) ell^2/L; this is uniform in r. The same y_m<=4+o(1) pointwise cap implies that the moduli with y_m >= .17 eta/(B^2 L) must have at least .043 eta/(B^2 L) of W_U (otherwise the mean is at most (.17+4*.043+o(1)) eta/(B^2 L)= (.342+o(1)) eta/(B^2 L), strictly lower than the certified coefficient).

## First unsupported estimate / gaps

The first remaining estimate is a pointwise-in-N upper bound on the signed mean of the uncovered moduli at the scale .34 eta/(B^2 L), alongside the low-range hypothesis of SC. The reference mass improvement cannot by itself bound this mean. The large-prime uncovered sector of SC §4, with asymptotic mass log(5/4), remains untouched. All conclusions are asymptotic; no effective threshold has been derived. Local Lean/Lake were not available; the real analytic implications and the finite certificate are not formal Lean proofs.

## Quantitative gain (or quantified obstruction)

The previous 14% certified coverage is increased to 17% using two new estimates: higher marked moments, with exact exponent budget .494<.5, and an additional disjoint composite witness event. The residual H-weight coefficient drops from 1.72 to 1.66, and the compulsory mean coefficient increases by about 3.61%. It is a reduction of reference mass, not a measured reduction of actual signed error.

The exact certificate evaluates every logarithm by the rational series for log(r) with z=(r-1)/(r+1), after range reduction to 1<=r<=2. It truncates after 20 positive terms, with tail <=2 z^41/(41(1-z^2)), and rounds outward at scale 10^12. All polynomial terms, cell products and final comparisons are enclosed by integers or exact fractions. Run:

    python3 research/scripts/chatgpt_reciprocal_grouped_certificate.py

It also checks 909 pointwise void bounds and all 32 subsets in a small overlapping-witness example; no violation of the combinatorial inequalities was found. These checks are not evidence for Goldbach at unbounded N.

## Next action

Attack the actual signed mean on the large-prime reciprocal sector, or partition U further by the distribution of small-factor products outside the grouped shape. Prioritize estimates that act on the centered progression error, not additional unsigned coverage alone. A higher-order grouped witness certificate is possible only after explicitly checking the marked exponent budget, not by unqualified Poisson independence.

## Cycle audit

Main and PR #3 were unchanged at inspection; issue #1 had 87 comments (latest 2026-12-23). PR #138 source build 52313265615 succeeded, but does not certify this note. Latest accessible bounded API report run 52242977483 failed after the 900-second timeout; preflight guard estimate USD 2.380952, actual billed usage unavailable, no artifact. No paid API call or rerun was made. No main modification or merge.
