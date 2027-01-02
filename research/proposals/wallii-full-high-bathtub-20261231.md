# Mur II / Ω — joint row-count restriction from the full-high cofactor switch

- **Author (lane):** ChatGPT arithmetic/combinatorics, PI Idriss Olivier Bado; independent of paid sprint lanes.
- **Date:** 2026-12-31 UTC, 12:07–12:16 cycle.
- **Base commit:** main `715bb7ab8e082dc8b60a26aa5834bc80c33babf2`.
- **Task ID:** issue #1 / PR #121 / high-single versus complementary multi-high rows.
- **Status:** proved uniform necessary joint inequalities, conditional only on the existing audited H++ and classical BV/BT. No proof of Ω or Wall II; no arithmetic realization of saturation asserted.
- **Assumptions/dependencies:** arbitrary-cofactor subset switch `684e5e00edcd5842667636b36d8ff0427ee56bad` §A (ordinary maximal-residue BV, PNT and Mertens; finite Selberg square), its singular harmonic normalization `37d1b130aa6e6f94457ca700e03f39eeddb01f36`; H++ in `docs/hooley-large-residue.md` §9, audited in main, and integrated endpoint estimate in `d064488ee4a50143489b4349c3a786313fb71173` §B1. Primary sources for these dependencies: Vaughan, *The Bombieri–Vinogradov theorem*, §1 eqs. (1)–(4), https://personal.science.psu.edu/rcv4/Bombieri.pdf (ordinary prime count through sqrt(P)/log^B P, not reflected shifts); Montgomery–Vaughan (1973), *The large sieve*, Thm. 2 (1.10), https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf. Bharadwaj–Rodgers arXiv:2402.11884v4 Eq. (7) is not needed here: we use the reference's *unmarked* harmonic cumulative only. No higher BV level or genuine shifted-prime PD law.

## Statement

P prime tends to infinity, even N, K=log_P N in [5/3,42/25], m=π(P)−1, h=1/2. For each odd prime label ell≤P let D(ell) be the product of all DISTINCT prime divisors q of N−ell with sqrt(P)<q≤P. Put S(ell)=log_P D(ell). Write B=E S, the empirical m-normalized log mass, so Ω's normalized target is B<K−h by a fixed margin. A sequence approaching saturation means B≥K−h−o(1), not any hypothesis about the location of high factors. Let a be the fraction of rows with exactly one counted high prime, b the fraction with at least two. Then uniformly,

    B ≤ a−11 a²/200 + K b − b²/8 + b³/48 + o(1),       (1)

with a+b≤1. In particular every saturating sequence requires liminf b>.306 (strict margin below), improving the elementary lower threshold 1/4 obtained from B≤1−b+K b at K=5/3. The same inequalities apply to arbitrary subsets of the singleton and multi-high rows, including the complement of the I-strip. There is no assumption of squarefreeness, P-smoothness, or uniqueness of a chosen pair in multi-high rows.

## Proof or derivation

### A. Full-high product cofactor reference, including triple rows

Let v=(N−ell)/D(ell), w=log_P v, so S=log_P(N−ell)−w≤K−w. For every fixed compact interval J⊂[0,.5), the fraction of **any** chosen subset of these rows with w∈J (including the multi-high class) is bounded by

    ∫_J 2/(.5−w) dw + o(1).                              (2)

Indeed discard ell|N, O(log N)/m rows. Given ell,v the quotient (N−ell)/v=D is a uniquely determined integer free of primes ≤sqrt(P); the number of actual complete high products for fixed ell,v is 0 or 1, even for triple factors. The proof of 684e5e00 §A never requires the quotient to have exactly two prime factors: it replaces each (ell,v) by a majorizing finite one-dimensional Selberg square with sieving radius z_v=floor((sqrt(P)/(v log^B P))^(1/2)). The modulus vd after unfolding d divides the quotient is exact also when gcd(v,d)>1, and vd≤sqrt(P)/log^B P. Uniform error after summing v and nonnegative subset weights is the same divisor-weighted maximal-residue BV error. Thus apply that proof verbatim to the superset of all these rough quotients. Positivity allows a further arbitrary restriction depending on ell (we don't assert factorization of those restrictions or an asymptotic equality). The singular harmonic main term is 1/log P times sum over v in J of R_N(v) H(w); the cumulative ∑_(v≤Y) R_N(v)=log Y+O((1+log log P)^3) includes Y=1, as in 37d1b130. By Stieltjes integration this gives (2) with uniform o(1), including the left endpoint w=0. In contrast to a freely chosen pair, D is defined canonically from the complete row; no multiplicity factor 3 is introduced or omitted. Repeated counted prime divisors beyond their first occurrence stay in v, as required by S being the distinct-factor log sum. All count formulae ignore only the vanishing ell|N set.

Take a subset of multi-high rows of limiting fraction b. For every b∈[0,1], w*=h(1−exp(−b/2))≤.197<h. Pointwise S≤K−w*+(w*−w)_+. Integrate the positive part by (2), or approximate by a finite partition. This yields

    B_subset ≤ (K−w*)b + ∫_0^w* (w*−w) 2/(h−w) dw + o(1)
             = (K−h)b + 2h (1−exp(−b/2)) + o(1)
             ≤ K b−b²/8+b³/48+o(1).                     (3)

The last inequality is the alternating exponential Taylor bound, 0≤b/2≤1/2. This argument automatically handles rows whose v is large (they have no positive part in the selected hinge). For uniformity take a subsequence along which b and K converge; the cutoff w* is then fixed and has a uniform margin to .5. Therefore the limsup inequality for every such subsequence is equivalent to the displayed uniform o(1). In particular no distribution theorem at w→.5 is used. The positive quadratic debit is new compared with using only the total upper bound K per row.

### B. Singleton high mark top-fill debit

For any subset of singleton rows with fraction a, its mark t∈(.5,1] has incidence measure dominated on [.8,1] by the full high-prime incidence. H++ yields log-weighted cap C_K(t)=12/(5−K−2t) on compact subintervals; the endpoint estimate of d064488 §B1 (elementary two-root switch) proves no limiting atom at t=1 and O(ξ) mass in [1−ξ,1], uniformly. Incidence density there is ≤C_K(t)/t≤100/11 since t(5−K−2t) is concave and at both endpoints of [.8,1] it is ≥33/25 for K≤42/25. For threshold z=1−11a/100≥.89, the nonnegative part (t−z)_+ is supported in this covered band. Thus its integral is ≤(100/11)(1−z)^2/2, and

    B_subset ≤ z a+(100/11)(1−z)^2/2+o(1)=a−11a²/200+o(1).

This uses the weighted H++ bound in its correct measure normalization: convert to an incidence density by dividing by t. Adding (3) to this bound on disjoint actual row sets proves (1). No independence or separate marginals pretending to be a common array. The same subsequence uniformity argument applies.

### C. Explicit rational inequalities at saturation

Set f_K(a,b)=a−11a²/200+K b−b²/8+b³/48. This increases in each argument on [0,1]^2, and f_K(1−b,b) is strictly increasing in b: derivative K−1+11(1−b)/100−b/4+b²/16≥5/3−1−1/4>0. Its deficit to K−h at a fixed b<1 increases with K (derivative 1−b). At K=5/3,b=153/500=.306, exact arithmetic gives deficit .0002642171666...>.00026. Consequently b cannot even approach .306 from above on a saturating sequence (continuity/compactness). This is a uniform positive improvement of at least .056 over the elementary 1/4 threshold. The exact threshold of the cubic relaxation is not claimed optimal.

For a selected I-pair set with s∈[1.295,1.414], a third high mark is impossible because s+.5>K. Let β,α denote the fractions of multi-high and singleton rows **outside** I respectively. Then for arbitrary sequences

    B ≤ B_I + α−11α²/200 + Kβ−β²/8+β³/48+o(1).        (4)

This is a new coupled necessary condition on complement *actual* row counts. If one also invokes the independently audited full-dyad I coefficient .895674343105 (the stronger unmarked density result on the wider I=[1.291,1.414], local source `sieve-published-density-audit-20261231.md`), then saturation requires α−11α²/200 + Kβ−β²/8+β³/48≥K−.5−.895674343105−o(1). In particular if β→0 then liminf α>.275; if α→0 then liminf β>.164. These two numerical complement consequences are *conditional on that stronger independent full-dyad input*; the proof of (1) and (4) does not use it. The weaker independently verified 9c91b510d07d48ccc116e054c63c1501830d8ad7 I-bound may instead be substituted without any new distribution hypothesis, with weaker constants.

## Verification, gaps and next action

The following rational regression checks certify the constant comparisons (not the analytic inputs):

```python
from fractions import Fraction as Q
h=Q(1,2); K=Q(5,3)
f=lambda a,b:a-Q(11,200)*a*a+K*b-b*b/8+b*b*b/48
b=Q(153,500)
assert K-h-f(1-b,b)>Q(26,100000)
I=Q('.895674343105')
assert K-h-I-f(Q('.275'),0)>0
assert K-h-I-f(0,Q('.164'))>0
assert Q('.8')*(5-Q('1.68')-2*Q('.8'))>=Q(33,25)
assert 5-Q('1.68')-2>=Q(33,25)
```

The failed alternative in this cycle: numerical LP seeking a debit from the old weighted polynomial P(n) only using forced factorial tuples with lower exponent sum>b_I and strict/partial BV lower plus BT upper moments (108 signed columns over 34,055 common patterns) had optimum about 2.2e−14, attributable to the old tiny positivity correction. No certified gain from that route; it is not invoked here. No Lean/lake executable is available. The first remaining lock is an arithmetic upper cap on the complementary actual multi-high and singleton row counts jointly that contradicts (4), or a stronger weighted bound on the full complementary field. The new lower bound .306 is a restriction on near-saturating configurations, not a contradiction. No paid API calls, reruns, workflow/main modification or merge.

**Finite arithmetic counterexample search (diagnostic only):** seeded random sampling, 32 even heights in `[P^(5/3),P^1.68]` for each P=1009,5003,20011. Directly enumerate all odd-prime labels in each high-prime congruence class and count distinct marks. Maximum sampled `B−f_K(a,b)` respectively −.088725, −.097849, −.097659; there were no finite saturating rows of heights in these 96 cases (no sampled height with B≥K−.5). This is not evidence of an effective asymptotic threshold; the proof is (1)–(4).
