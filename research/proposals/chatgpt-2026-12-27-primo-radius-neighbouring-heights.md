# Wall II: the minimal height is not the only near-linear target

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-27
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a; follow-up to e816a83d2d340c5acf3310f492d622fd3079e3e3
- **Task ID:** issue #1 / scope of 3p+3 obstruction
- **Status:** exact elementary reduction; no exclusion or Goldbach closure claimed; not formalized.
- **Assumptions:** only the definitions of BadFamily and PreviousRankConditions, Bertrand for P<2p and the existing written uniform private-owner estimate if we also discuss MultipleDeficits.
- **Dependencies:** Goldbach/WilliamsonMurII.lean, Goldbach/WilliamsonMurIIBridge.lean, docs/closure-status.md, docs/residual-region.md, research/chatgpt-2026-12-27-near-linear-private-collapse (gap-window equivalence), research/chatgpt-2026-12-27-rank-quotient-filter (PR #131), #137–138.

## Statement

Let p>=7 be prime and P its successor. For each j in {3,5,7}, put N_j=3p+j. Then:

1. PreviousRankConditions(p,P,N_j) holds.
2. BadFamily(P,N_j) is equivalent to the absence of a prime complement N_j-i for every odd prime i<=P.
3. Under that absence, the full necessary rank-chain conclusion holds: for every prime q with 3<=q<P there are primes i<=q and q<=r<P with r | N_j-i.
4. For sufficiently large p the existing near-linear private-owner bound implies MultipleDeficits(P,N_j), regardless of the presence of prime complements.

Thus, even if the restricted prime-pair assertion at 3p+3 were proved, it alone would not eliminate the analogous Wall II targets 3p+5 and 3p+7. No logical independence between their prime-pair assertions is claimed.

## Proof or derivation

The previous-rank condition is immediate from N_j>=3p+3 and N_j=j mod p. Because P>=p+2, N_j<=3p+7<3P+3. For odd prime i<=P, N_j-i>1 by Bertrand. If composite, each prime factor r of the odd complement satisfies 3r<=N_j-i<=N_j-3<3P, and so r<P. This proves (2) in both directions; it is the existing gap-window equivalence.

For q>=j let i=j and r=p. Then i<=q<=p<P and r divides N_j-j=3p. This witnesses the chain. For j=5 or 7 and q<j, q is 3 or 5. The complement N_j-3 is odd and is not divisible by 3 (since j=5 or 7). Under the absence assumption it is composite, and every prime divisor r satisfies 5<=r<P by (2). Thus i=3 and such an r witness the lower ranks. There are no lower q when j=3. This proves (3) without a new analytic estimate. It is the chain conclusion only, not the global minimal-rank hypothesis or its converse.

The existing private-owner estimate on the near-linear branch gives D(P,N)=(1-o(1))(pi(P)-1) uniformly for bounded N/P as P grows. In particular these heights have at least two deficient rows for sufficiently large p. This proves (4), subject to the previous written analytic estimate.

## First unsupported estimate / gaps

For the three displayed fixed offsets, the required positivity of prime complements with i<=P remains open in our method. Removing just j=3 does not prove positivity for j=5 or 7. In the general parameterization N=ap+j, the rank quotient filter (PR #131) excludes an asymptotic fraction >=61/192 of candidate labels for fixed a=3 and the pointwise upper slice N/p>=3.75+epsilon through 4, for sufficiently large p and under the full first-failure chain. This is not the entirety of the a=3 band nor a proof of WallIIAt without the chain hypothesis. The chain conclusion for j=3 survives for every fixed odd a>=3 via i=3,r=p. In the distinct central band P^(5/3)<=N<=P^(2-epsilon), Lemma Omega remains open pointwise (the EH route in docs/switched-sieve.md is conditional). The written polynomial height ceiling excludes sufficiently high N but not every N different from 3p+3.

## Quantitative gain (or quantified obstruction)

There are at least three explicit near-boundary prime-pair targets, not only one, on which smoothness of composites is automatic and the rank-chain necessary conditions do not further exclude a hypothesized absence of prime complements. The proof is deterministic and uses no claim about the frequency of prime pairs. This is a scope clarification and small extension of the existing gap-window analysis, not a new asymptotic exclusion.

## Next action

Continue the prime-conditioned logarithmic weight reduction in the full near-linear range, checking whether a uniform estimate can simultaneously address the offsets 3,5,7; maintain a separate track for growing-height and central-band Omega. Main unchanged.
