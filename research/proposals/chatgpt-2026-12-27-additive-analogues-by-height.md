# Additive Goldbach-type problems indexed by height: an exact Williamson decomposition

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-27
- **Base commit:** main observed 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a; research continuation of hybrid parity note 9486ad63
- **Task ID:** issue #1 / modular Goldbach research programme requested by PI
- **Status:** elementary exact reformulation and assembly conditions, not new existence theorems. Individual universal existence assertions remain conjectural unless separately proved.
- **Dependencies:** Goldbach/WilliamsonMurII.lean (BadFamily, PreviousRankConditions), Goldbach/WilliamsonDual.lean (dual representation), Goldbach/WilliamsonMurIIBridge.lean (first failure, bridge to Goldbach), docs/closure-status.md, theorem-W and residual-region notes. Prior rank-quotient and hybrid parity analyses.
- **Assumptions:** none for the exact finite arithmetic equivalences; ordinary PNT only when discarding the N<2P range at sufficiently large previous ranks. Polynomial ceiling is a separate written result with its own threshold and review status.

## Statement

Let P>=5 be a prime, N>P an even integer. A BadFamily(P,N) means that for every odd prime i<=P, N-i is composite (or not prime) and every prime divisor of N-i is strictly below P.

For N>=2P,

    not BadFamily(P,N)
    iff exists primes i,r and an odd integer m>=1 such that
        3<=i<=P<=r, N=i+mr.                               (A)

The integer m necessarily satisfies mP<=N-3.

Define the height-indexed additive assertion A_k for integer k>=1:

    For every prime P>=5 and even 2kP<=N<=2(k+1)P,
    there exist primes 3<=i<=P<=r and j in {0,...,k}
    such that N=i+(2j+1)r.

These assertions are exactly equivalent to absence of BadFamily in their respective bands (not necessarily to Goldbach(N) at each individual N). Examples:

- A_1: 2P<=N<=4P, multipliers 1,3.
- A_2: 4P<=N<=6P, multipliers 1,3,5.
- A_3: 6P<=N<=8P, multipliers 1,3,5,7.
- A_4: 8P<=N<=10P, multipliers 1,3,5,7,9.

The sharp multiplier-transition partition is 2P<=N<3P+3 (m=1 only) and, for h>=2, (2h-1)P+3<=N<(2h+1)P+3 (odd m<=2h-1). These sharp slabs are optionally more useful for exact analysis. At N=2P the representation P+P is immediate.

## Proof or derivation

If not BadFamily and N>=2P, then for some odd prime i<=P either N-i is prime, or it has a prime divisor r>=P. In the first case r=N-i>=P, m=1; in the second case N-i=mr and m is a positive odd integer because N-i is odd, and r>=P. Conversely any such identity contradicts the prime-factor cap when r>=P; m=1 also directly supplies an odd-prime Goldbach representation. In both directions mP<=N-i<=N-3. In band k this gives m<(2k+2), hence m<=2k+1 by oddness. This proves the equivalence. The exact sharp slabs follow from the same inequality; for N<3P+3, m=3 is impossible. A representation with m>1 need not be a Goldbach representation of N; it is a certificate excluding restricted support at rank P.

For P<N<2P there is a different simple equivalence: not BadFamily iff ordinary odd-prime Goldbach at N. A composite odd complement cannot have a prime factor >=P because it would be at least 3P>N; and if N has a representation as two odd primes, the smaller prime is <=N/2<P. This initial region must be covered or eliminated by the earlier first-failure constraints, not silently omitted.

## First-failure-specific subproblems

For P the next prime after p, the previous rank necessary conditions imply

    N=ap+j, a>=3 odd, j odd prime <=p.

Restrict attention to N>=2P (automatic for all sufficiently large such first-failure ranks by P~p). Since N<= (a+1)p <(a+1)P, the multiplier m in (A) is odd and <=a.

Define B_a for each odd a>=3:

    For every relevant pair of consecutive odd primes p<P
    and odd prime j<=p such that N=ap+j>=2P,
    there exist primes 3<=i<=P<=r and odd 1<=m<=a
    with ap+j=i+mr.

The separate conjectural objectives are B_3 (m=1,3), B_5 (m=1,3,5), B_7 (m=1,3,5,7), etc. B_3 covers every height 3p+j in the first-failure near-linear region. For 3p+j<3P+3 this is exactly a restricted binary Goldbach assertion; in particular the three offsets j=3,5,7 have this property, as proved in the neighboring-heights note. For other N the m=3 alternative is also allowed. The existing quotient filter may remove certain j from a first-failure proof, but a universal B_a would be stronger than a result only under that filter.

## First unsupported estimate / gaps

No universal A_k or B_a is established here. The uniform hybrid parity bound controls low-complexity composites in the first A_1 band, but it leaves the prime-conditioned large-lcm and high-factor residuals unresolved. The rank-quotient filter yields deterministic exclusions for some j, not the whole B_3.

An assembly must distinguish fixed-index asymptotics from a uniform theorem: "for each fixed k there is a P_k" does not control a sequence with k=k(P) growing. In the central or polynomial-height bands, multipliers grow with P. For example in the band P^(5/3)<=N<=P^(2-epsilon), (A) permits m up to floor((N-3)/P) <= P^(1-epsilon); the first-failure problem is still the pointwise Omega obstruction. A written upper ceiling N<P^959 for P sufficiently large would limit the necessary range but still permit m of order P^958. Any use of that ceiling must respect its review status and finite-threshold obligations.

## Quantitative gain (or quantified obstruction) and assembly

The formulation supplies individual self-contained Goldbach-type conjectures and an exact target for each height region. If all A_k are proved pointwise for all relevant P,N (or the B_a for every actual first-failure candidate, with uniform coverage of growing a), and the initial N<2P and finite-threshold obligations are also eliminated, no first failing rank can exist. The exact bridge to Goldbach in Lean would then apply. If one proves the additive statements only for the multiple-deficit configuration, this eliminates Wall II alone; Wall I must still be discharged separately. No assertion of separate logical independence or originality of the elementary reformulations is made.

## Modular publication plan / next action

1. Near-linear article: A_1 or B_3. State the conjecture explicitly; do not present it as proved until a pointwise certificate exists. The neighboring-height and hybrid Möbius transfer lemmas are partial contributions with specific residual estimates.
2. Fixed-multiplier bands: A_2,A_3,... or B_5,B_7,... . Seek uniform proofs or reusable mechanisms, not isolated finite verification.
3. Growing-multiplier bands: formulate the actual additive statement with m<=floor((N-3)/P), including the residual central band, and establish a uniform estimate.
4. High-height exclusion and finite threshold: complete the existing ceiling and low-rank coverage with all hypotheses.
5. Assemble via the minimal-rank bridge with neither wall nor any height left unresolved.

Prefer substantial, independently reviewed papers with distinct proved results; the notation and elementary decomposition alone do not establish publishability. The user requested a staged programme, not a claim that Goldbach is solved. Main untouched.
