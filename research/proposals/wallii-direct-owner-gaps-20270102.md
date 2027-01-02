# Mur II — direct owner-gap localization and near-full tail cross-height injection

- **Author (lane):** ChatGPT Lean-first coordinator, PI Idriss Olivier Bado.
- **Date:** 2027-01-02 UTC, 09 cycle.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; source PR #121 3d68b4a0425594a2633ecbb308a031240159d845.
- **Task ID:** issue #1 / high record geometry, actual FirstFailure + BadFamily.
- **Status:** eight exact finite implications submitted to Lean CI at d7ad3bffecaa527dcaac8064657caa873154db1b; quantitative corollaries below paper proof using cited ordinary gap second moment. No closure.
- **Dependencies:** M23RankCuts, M23RankRecords, M23RankTerminal and previous record-prime-gaps note. J. Maynard, *On the difference between consecutive primes*, arXiv:1201.1787v3, Theorem 3.1 p.5 and §5 proof, G2(x) ≪_eps x^(5/4+eps), acknowledging earlier Peck thesis; classical Heath-Brown JLMS (1979), 177–178 bound 23/18+eps quoted by Maynard §2.5 (14). Sources and scope audited previous cycle; no full re-verification of analytic proofs. No new analytic assumption in the code.

## Statement and exact proof

Fix actual FirstFailure(P), BadFamily(P,N), N≥6. For any high record (i,r,b), N=i+rb, i≤r<P and b odd, and any prime 3≤q<i, the prior certified descending-rank theorem gives q(b+2)+3≤N. Put δ=r−i and g=i−q. Subtract:

    r+3 ≤ (b+1)δ + (b+2)g.                              (1)

This is a **direct constraint on the owner**, unlike the previous argument using the predecessor *record modulus*; it does not identify or count any predecessor record. In particular for any real 0<θ<1, if δ(b+2)≤θ(r+3), then

    (b+2)g ≥ (1−θ)(r+3)+δ ≥ (1−θ)(r+3),
    δ ≤ [θ/(1−θ)]g.                                     (2)

Take q to be the ordinary prime preceding i (provided i≥5). The half-tail θ=1/2 implies δ≤g and 2(b+2)g≥r+3; if 2(b+2)D≤r+3 for an integer D, then g≥D. These implications and the finite squared-gap budget are the Lean targets. They improve the former fixed inner tail δ≤P²/(10N), using all but a shrinking fraction of the **natural** late-tail width for each actual cofactor.

A separate exact result generalizes terminal uniqueness to *all* records and all heights. For any q<i, if (r−q)(b+2)<r+3, then q(b+2)+3>r(b+2)−r=rb+r≥rb+i=N, impossible. Consequently, for a fixed pair (r,b) at most one owner i satisfying (r−i)(b+2)<r+3 is possible among actual first-failure bad heights, even if different radius P is allowed. Proof: if i<j are two candidates, apply the exclusion to q=i at the second. Thus the triples (i,r,b) in this tail inject into (r,b) across different heights; N is uniquely recovered.

## Quantitative owner localization, dyad-wide

Fix real X≥16 and sector P∈[X,2X], P^(5/3)≤N≤P^(42/25), r≥3P/4. The owner of a late-tail record cannot be 3: r≥12, b≥1, and (r−3)(b+2)≥3(r−3)>r+3. Thus q≥3 exists. Also b≤N/r≤(4/3)P^(17/25), so b+2≤2P^(17/25)≤4X^(17/25). By (2),

    g ≥ (3/16)(1−θ) X^(8/25) ≥ d0 := (1−θ) X^(8/25)/8.

Let G2(x)=Σ_{q prime≤x}(nextprime(q)−q)². Define deterministic owner set A_{X,θ} of right prime-gap endpoints i≤2X with gap at least d0 (restrict predecessors q≥3). Define modulus set B_{X,θ} as union, over those endpoints, of integer intervals [i,i+θg/(1−θ)]. These sets depend only on ordinary prime gaps and θ, not N or P. Each allowed record has i∈A and r∈B. Distinct endpoints have distinct predecessors; using g≥1 and g≥d0:

    |A| ≤ G2(2X)/d0² = 64(1−θ)^−2 X^(−16/25)G2(2X),
    |B| ≤ Σ_{g≥d0}g/(1−θ)
         ≤ 8(1−θ)^−2 X^(−8/25)G2(2X).

For fixed θ this yields O_eps(X^(.61+eps)) possible **owner prime labels** and O_eps(X^(.93+eps)) possible moduli via Peck/Maynard. Previous result for moduli covered a fixed smaller inner tail and did not restrict owners to right gap endpoints. For θ=1−X^(−.03) these exponents become .67 and .99 respectively (and .697777..., 1.017777... under weaker Heath-Brown; latter does not give sparse moduli). Hence the entire natural late tail apart from a relative X^(-.03) boundary layer is localized to o(X) possible modulus values under stronger gap moment, and O(X^(.67+eps)) owner labels. Uniformity in moving θ follows from displayed constants.

By cross-height injection and b≤4 X^(.68), number of distinct (i,r,b) in truncated tail, hence distinct heights with at least one such record, ≤8(1−θ)^−2 X^(-.32)G2(2X)*(1+4X^(.68)). For fixed θ this gives O_eps(X^(1.61+eps)). Unlike prior terminal-only count this applies to any high record. **Not** an improvement on existing global exceptional-height bound for actual BadFamily; new improvement is structural owner localization and finite cross-height injection.

## Exact finite diagnostics

See companion script; checks eligible rank-cut antecedents on actual arithmetic allowed-factor prefix records and checks cross-height uniqueness among that relaxed class, without claiming actual FirstFailure/BadFamily. Algebra also checked by exhaustive integer parameter tests of scalar implication. No local Lean executable; new module has explicit #print axioms and is built by existing CI.

## First unsupported estimate / next action

Outer sliver of late tail and all early records remain possible. Rank-only early-owner constructions of 3d68b4a still survive. Need exploit non-witness lines of actual smooth family, or prove a contradictory bound on early-owner lead budget. Gap-moment input is asymptotic, not numerically effective here. No M2/M3 closure, no Lemma Omega implication, no Goldbach proof.
