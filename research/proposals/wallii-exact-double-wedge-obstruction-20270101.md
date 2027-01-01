# Mur II — exact doubles strengthen the internal-wedge counter-obstruction past the target

- **Author (lane):** ChatGPT coordinator / referee, for PI Idriss Olivier Bado
- **Date:** 2027-01-01 UTC
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; parent PR #121 d450f425d3e875972fde0d0708ac1c5669fc8fcd
- **Task ID:** issue #1, M2/M3 joint deficiency; refinement of wallii-internal-wedge-obstruction-20270101.md §3
- **Status:** unconditional averaged paper counter-obstruction, exact finite numerical certificate; new Lean finite factor-count and coarse-grid arithmetic candidates, CI pending. Does not construct a BadFamily or resolve Goldbach.
- **Assumptions:** only PNT/reciprocal-prime Mertens and elementary CRT used in parent §3; no F, no unverified recent paper.
- **Dependencies:** parent §3, earlier local-deficit wedge lower bound (ff436e7), M23LocalCut singleton_owner_card, current module M23DoubleObstruction.lean.

## Statement and derivation

At K=5/3, choose the **exactly two** high-band prime rows, not all rows with at least two. Parent §3 gives averaged factorial moments with limiting constants C2,C3. Since k_i≤3,

    1_{k_i=2} = binom(k_i,2)-3 binom(k_i,3).

Hence average exact doubles=(C2-3C3+o(1))m. All the deletions in parent §3 remain valid on this restricted cohort independently: repeated band prime squares cost o(m) in average; every remaining complement has all prime powers <=U=P/log P because dividing out q,r leaves <=4P^(K-1)<U; genuine private rows removed at cost o(m) uniformly by singleton power injection; deletion of centers with a unique q owner in the retained cohort also costs o(m).

The crucial improved packing: now every vertex of the original retained cohort has **exactly two** high-band primes. Each of the per-prime cyclic successor permutations is injective. Each vertex occurs as a successor at most twice (once per prime) and as center at most once. Thus each triple meets at most 6 other triples and greedily selecting one and deleting its conflicts obtains at least G/7 disjoint wedges rather than G/10. Witnesses are distinct by 2qr>P-3 as in parent. All three rows are genuine Deficient P N and P-smooth, all their prime powers <=P/log P.

The parent fine grid yields exact lower bound

    C2-3C3 >= 407848111127/(2*10^12)-3/972
            = 32535697001287/162000000000000
            > 0.2008376358 > 1/5.

Consequently for all sufficiently large prime P there exists an even N in [P^(5/3),2P^(5/3)] with >m/5 exact-double internal centers and >m/35 disjoint wedges. In fact this happens on a positive fraction of these heights: eventually mean >=.2004m, while G<=m, giving fraction >=.0005 where G>.20m.

Since 1/35≈.02857 > 1/40=.025, this *strictly exceeds* the earlier necessary disjoint-wedge threshold under BadFamily. Therefore any attempt to prove <(1/40-o(1))m disjoint internal wedges by using only their local deficiency, smooth complements and prime-power caps is false. The global absence of nonsmooth rows must enter the inequality, or a genuinely stronger necessary property of bad families is needed. This is a counter-obstruction to that strategy, **not** a counterexample to Goldbach, and not a proof of existence of a global BadFamily. It strengthens the parent .02m obstruction.

## Lean finite certificate

M23DoubleObstruction.lean gives exact_double_factorial and its sum for arbitrary finite row sets, plus a coarse 30-grid integer evaluation using kernel decide (not native_decide). Analytic Riemann comparison is unchanged, except mesh 30 and i,j=16..30, i+j<=50, downward rounding to 10^-8; exact sum 38157088. Thus

    C2-3C3 >= 38157088/(2*10^8) - 3/972 > 7/40.

Division by seven already exceeds 1/40; the stronger >1/35 wedge conclusion uses the fine Python Fraction certificate. Only the closed finite grid arithmetic and factorial identities are proposed for Lean here; PNT, averaging, integral comparison and matching transfer remain paper proof. No assumptions equivalent to closure. CI and transitive axiom checks pending.

Independent finite exact-double diagnostics on the same 140 even heights: initial exact doubles, genuine deficient, internal centers, disjoint triples:
P=509: (167,114,15,11); P=1009: (275,200,42,26); P=2003: (537,420,94,42); P=5003: (1556,1297,536,219). None violated exact-double factorial identity or G<=7*disjoint. These finite fractions are not used as limiting evidence. Companion wallii-exact-double-wedges-check.py, same seed as parent.

## First unsupported estimate / next action

Seek a uniform inequality using global BadFamily constraints on the complement of the deficient cohort, joint distribution in the balanced bands, or sufficient weighted cut criterion rather than local wedge rarity. The stronger obstruction is not a numeric upper bound on bad families. Execute only ordinary Lean CI; no paid rerun or workflow changes. Main untouched.
