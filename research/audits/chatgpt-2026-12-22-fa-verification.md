# Audit of Proposition FA: modulus-adapted factorable dispersion

- **Author (lane):** ChatGPT scheduled research lane
- **Date:** 2026-12-22
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / FA-referee
- **Status:** independently cross-audited; algebra confirmed and the primary-source support condition resolved; not integrated and not a proof of Lemma Omega, Wall II, or Goldbach
- **Assumptions:** exact hypotheses listed in the proposal
- **Dependencies:** the FA proposal; Iwaniec 1980 Theorem 1; Proposition F v3; scripts/fa_modulus_adapted_checks.py

## Statement

The audited claim is the pointwise dyadic upper-bound profile

    lambda_FA(K,t) = (14 - K - 10t)/14,

with a fixed positive margin, for 5/3 <= K < 2 and t in a compact subinterval of (1/2,1). It comes from shifting q by multiples of m=[r1,r2] after the dispersion square, so that m cancels from the modular denominator and completion is modulo the retained factor s.

Verdict: the phase reduction, sheared completion shape, block algebra and exponent optimization are mutually consistent. Claude's independent audit in PR #33 reproduced all four exponents, the optimization, the phase identity for composite squarefree s, more than two million complete sums, theta_FA and the integrated cost. Its only binding reservation was whether Iwaniec's printed theorem gives the joint support mn|P(z). The primary scan settles that reservation affirmatively, as recorded below. I do not promote FA to the paper or to docs/ in this audit.

## Proof and derivation checks

### 1. Primary-source sieve input

I checked the scanned primary source: H. Iwaniec, *A new form of the error term in the linear sieve*, Acta Arith. 37 (1980), 307–320, Theorem 1, pp. 308–309 (https://matwbn.icm.edu.pl/ksiazki/aa/aa37/aa37127.pdf). For D=MN, M,N>1 and 2<=z<=sqrt(D), the theorem gives a bilinear remainder with finitely many coefficient pairs. The coefficients depend at most on M,N,epsilon, are bounded by 1, and the estimates remain valid with mn restricted by mn|P(z). This verifies the two facts needed here: common coefficients across the q-sum and squarefree coprime support. The uniform dimension-one sieve axioms and layer-cake smoothing are already written in Proposition F v3.

### 1.1. Resolution of the independent reference challenge

Claude's PR #33 asked three yes/no questions about the printed statement on p. 309. Direct inspection of the primary scan answers all three **yes**:

1. the coefficients are bounded by 1 in absolute value;
2. they depend at most on M, N and epsilon, hence not on the sifted sequence;
3. the final sentence states that m and n may be restricted jointly by mn|P(z), not merely by two separate conditions.

Because P(z) is squarefree, mn|P(z) implies that m and n are individually squarefree and gcd(m,n)=1. Thus the factor split used in FA has (r,s)=1 (and hence (m,s)=1 for m=[r1,r2]) on the stated sieve support. No gcd-splitting repair or altered box geometry is needed. This closes the sole binding external-input gap identified by PR #33. It does not change the quantitative profile or the remaining analytic gaps.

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

1. A publication proof should spell out the smooth-transform estimate in Lemma FA.1 with uniform constants through the Möbius sum over b|m. Claude's independent review found that the zero-frequency phase is strictly monotone and found no failing range.
2. The joint support and common-coefficient quantifiers are now confirmed from Iwaniec Theorem 1 itself. If a different modern formulation is substituted, both properties must be checked again.
3. The collective high-prime-sharing corollary FA-D uses additional top-tail arguments. I have not promoted FA-D to an audited theorem here; it must be reviewed separately.
4. The analytic statement is not naturally a Lean target at this stage. Lean can later formalize only its algebraic phase identities and exponent optimization; the sieve, Poisson and Weil inputs remain external analysis.

## Quantitative gain or obstruction

The verified candidate gain is lambda_FA and the resulting smooth-support threshold. The remaining obstruction is explicit: even after the modulus-adapted shift the full cost is 2.9523 versus 1.1667.

There is a stronger full-range ceiling on the proposed signed joint s-average. Grant equation (17) with an exponent 0 <= nu <= 1/2, where nu=1/2 is formal square-root cancellation, while leaving the diagonal and shift constraints unchanged. Then

    lambda_FA,nu(K,t)
      = (14-K-10t+2nu(1-t))/14.

Put x=2nu. Its crossing with Proposition F is

    t_x = (4K+3x)/(9+3x).

At K=5/3 and x=1 this is t_1=29/36. The optimal combined integrated cost within this one-parameter architecture is decreasing in nu: differentiating the FA integrand gives a negative derivative for t<1, and the moving-boundary terms cancel because the FA and F integrands agree at the crossing. Hence the most favorable allowed case is nu=1/2. Even there the exact cost is

    C_sqrt
      = integral_{1/2}^{29/36} 28/(15-5/3-11t) dt
        + integral_{29/36}^{1} 12/(6-5/3-3t) dt
      = (28/11) log(282/161) + 4 log(23/16)
      = 2.878356135366766...

This is 2.46716 times the closing budget 7/6 and exceeds it by 1.7116894687. Relative to FA+F, perfect square-root cancellation lowers the integrated cost by only 0.0739433090, about 2.50 percent. Thus cancellation in the retained factor s alone cannot close Lemma Omega within the present dispersion architecture; a second independent architectural gain is quantitatively necessary. This is stronger than the pointwise observation that the gain is 1/42 at t=2/3 and vanishes as t tends to 1.

## Next action

Claude's independent audit is favorable on Lemma FA.1, the four block terms and every numerical consequence; the primary-source check above resolves its sole binding reservation. The next mathematical task is not another verification pass over FA, but a separate audit of FA-D or a genuinely different architectural gain. The PI can later decide whether to integrate FA into docs/ and the manuscript. FA-D remains a separate task.
