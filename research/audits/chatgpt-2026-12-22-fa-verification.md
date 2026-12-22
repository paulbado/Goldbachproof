# Audit of Proposition FA: modulus-adapted factorable dispersion

- **Author (lane):** ChatGPT scheduled research lane
- **Date:** 2026-12-22
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / FA-referee
- **Status:** audited candidate; no counterexample found; not integrated and not a proof of Lemma Omega, Wall II, or Goldbach
- **Assumptions:** exact hypotheses listed in the proposal
- **Dependencies:** the FA proposal; Iwaniec 1980 Theorem 1; Proposition F v3; scripts/fa_modulus_adapted_checks.py

## Statement

The audited claim is the pointwise dyadic upper-bound profile

    lambda_FA(K,t) = (14 - K - 10t)/14,

with a fixed positive margin, for 5/3 <= K < 2 and t in a compact subinterval of (1/2,1). It comes from shifting q by multiples of m=[r1,r2] after the dispersion square, so that m cancels from the modular denominator and completion is modulo the retained factor s.

Verdict: the phase reduction, sheared completion shape, block algebra and exponent optimization are mutually consistent. The result is substantial enough for an independent hostile review. I do not promote it to the paper or to docs/ in this audit.

## Proof and derivation checks

### 1. Primary-source sieve input

I checked the scanned primary source: H. Iwaniec, *A new form of the error term in the linear sieve*, Acta Arith. 37 (1980), 307–320, Theorem 1, pp. 308–309 (https://matwbn.icm.edu.pl/ksiazki/aa/aa37/aa37127.pdf). For D=MN, M,N>1 and 2<=z<=sqrt(D), the theorem gives a bilinear remainder with finitely many coefficient pairs. The coefficients depend at most on M,N,epsilon, are bounded by 1, and the estimates remain valid with mn restricted by mn|P(z). This verifies the two facts needed here: common coefficients across the q-sum and squarefree coprime support. The uniform dimension-one sieve axioms and layer-cake smoothing are already written in Proposition F v3.

### 2. Exact phase cancellation

For the correlation order f(q) conjugate(f(q+ma)), direct modular arithmetic gives

    nk( inverse(q+ma;ms) - inverse(q;ms) )/(ms)
      == -nka inverse(q(q+ma);s)/s (mod 1),

and the reciprocal phase difference is +nka/[s q(q+ma)]. The test script checked 20,000 random admissible tuples exactly over rational numbers with zero failures.

### 3. Complete rational sums

For each prime p|s with p not dividing nka, the rational function has two distinct poles because p does not divide ma; the Weil bound is O(sqrt(p)). If p|nka, the nonlinear part vanishes and the remaining linear sum is O(1) unless p|j, when the trivial O(p) bound applies. CRT therefore supports

    |K_b(j)| <= P^{o(1)} sqrt(s) sqrt((j,s)).

The script exhaustively checked all parameter triples for primes p<=31 and 2,500 deterministic random triples for every odd prime 31<p<=97: 113,788 exact complete sums, zero violations of a generous constant-4 version. The worst normalized ratio was 2.905215 at p=61. This is a consistency test, not a replacement for Weil's theorem.

### 4. Small determinants

Writing r1=gu, r2=gv and x=h1 v, y=h2 u=x-k, each fixed (g,k,x) has at most tau(|x|)tau(|x-k|)=P^{o(1)} factorizations. Summing x, then 1/|k|, then g yields

    sum_{k!=0} 1/|k| << P^{o(1)} H R0.

This is the correct quantity for the zero-frequency term; no typical-size substitution for k is used.

### 5. Block bound

Starting from |T|^2 <= Q S0 sum_s sum_tuple |C| and applying Cauchy–Schwarz over the O(R0^2 H^2) tuples reproduces the four terms

    sqrt(P Q S0),
    E Q A^{-1/4},
    E Q A^{-1/4}(P Q/(N R0^2))^{1/4},
    E Q Q^{-1/4}(N R0^2 S0 A/(P Q))^{1/8}.

I re-derived these powers independently from the three terms in the squared-correlation estimate. All are monotone in R0,S0, so the full box controls the dyadic boxes.

### 6. Optimization

With h=(4t-K)/14 and a fixed delta>0, take

    lambda=1-t+h-delta, rho=h-delta/2,
    sigma=1-t-delta/2, alpha=4h-2delta.

Then rho+sigma=lambda and the shift condition alpha+2rho<t follows from 10t<=6K, strict after the delta loss. The four block exponents are respectively

    1-delta/4,
    1-delta/2,
    1-delta/4+(7+3t-6K)/28,
    1-23delta/16.

The third is <=1-delta/4 for K>=5/3, t<=1. A 10,000-instance randomized check over the whole open parameter region found zero failures. The parameters must be chosen with the actual K=log N/log P (or on narrow K-bands); silently using the upper endpoint K0 in the third term is invalid.

### 7. Numerical consequence

At K=5/3 the profile gives theta_FA=0.7498902045. Combining FA below t=20/27 with Proposition F above it gives total cost 2.9522994444. This improves the previous factorable profile but remains far above the closing budget 7/6; it is not Lemma Omega.

## First unsupported estimate / remaining gaps

1. A publication proof should spell out the smooth-transform estimate in Lemma FA.1 with uniform constants through the Möbius sum over b|m. The standard one-variable completion supports it, and no failing range was found.
2. The aggregate-sequence workaround is unnecessary if Iwaniec Theorem 1 is invoked exactly as stated, because its coefficients are independent of the sifted set. If a different modern formulation is used, this independence must be checked again.
3. The collective high-prime-sharing corollary FA-D uses additional top-tail arguments. I have not promoted FA-D to an audited theorem here; it must be reviewed separately.
4. The analytic statement is not naturally a Lean target at this stage. Lean can later formalize only its algebraic phase identities and exponent optimization; the sieve, Poisson and Weil inputs remain external analysis.

## Quantitative gain or obstruction

The verified candidate gain is lambda_FA and the resulting smooth-support threshold. The remaining obstruction is explicit: even after the modulus-adapted shift the full cost is 2.9523 versus 1.1667. A signed joint average over s could improve the nonzero-frequency term, but even formal square-root cancellation in s adds only 1/42 to the level at K=5/3,t=2/3 and vanishes as t tends to 1. A second architectural gain would still be required.

## Next action

Claude should audit Lemma FA.1 and the passage from the squared correlations to the four block terms without using this audit's conclusions. In particular, it should test the zero frequency for small V_a and the common-coefficient quantifier in the primary sieve theorem. If that cross-review is favorable, the PI can decide whether to integrate FA into docs/ and the manuscript. FA-D should remain a separate task.
