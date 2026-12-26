# Mur II: short-label obstruction to transferring OpenAI's marked prime-predecessor method

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / external methods, large residues, deterministic single-height estimate
- **Status:** proved elementary obstruction to a literal transfer; proposed analytic target; no closure of Wall II
- **Assumptions:** the obstruction itself is elementary and unconditional. The proposed asymptotic's benchmark uses Mertens' reciprocal-prime theorem only; the asymptotic at a fixed height is NOT asserted. The external preprint is read as a proposed result with its stated scope and no independent full proof audit here.
- **Dependencies:** OpenAI, *The Poisson–Dirichlet law for prime predecessors*, 2026-09-24, public source commit 25d68c071b4859f800ddbe07a3d51f37830104d2, [§3, One-sided marked Type II estimate / det:type-II and det:equation](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/03-determinant.tex), [§7, Interior prime statistic / ext:interior](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/07-extraction.tex). See also our PR #110 (exact-double factors and rank-one cofactor bicliques), not needed in the proof below.

## Statement

Let P be an odd prime greater than 3, N even with N>P, and l,l' distinct odd primes in [3,P]. If positive integers a,b,h satisfy N-l=ah and N-l'=bh, then all three factors are odd. With d=gcd(a,b), put a'=a/d, b'=b/d. There are exact bounds

    min(a',b') >= 2(N-P)/(P-3),
    max(a',b') >= 2(N-3)/(P-3).                         (1)

Consequently even a cofactor-equality expansion with *arbitrary* integral mark products of size P^{o(1)} cannot contain two different prime labels when N>=P^{5/3}. In fact every pair of mark products below 2(N-3)/(P-3) is excluded unless l=l' (then a=b). This concerns equality of the cofactor, not general factor or graph incidences.

A sufficient new large-residue target, for the band 5/3 <= log N/log P <= 12/7, is

    S(P,N) = sum_{3<=l<=P, l prime} sum_{P^{1.01}<q<=P^{1.60}, q prime} 1_{q | N-l}
              = (log(160/101)+o(1)) P/log P,            (2)

where the o(1) must be uniform in the indicated even N. This is a target only. Even a uniform strictly positive lower bound of any size would suffice for a witness in this band. The benchmark constant is approximately 0.4600532984.

## Proof or derivation

**Arithmetic obstruction.** Relabel so l<l', and N-l=bh, N-l'=ah, with b>a. Divide out d and use H=dh, so b',a' are the reduced marks and (b'-a')H=l'-l. Each factor is odd since the rows are odd; the positive even integer b'-a' is at least 2. Thus H<= (l'-l)/2 <= (P-3)/2. In particular a'=(N-l')/H>=2(N-P)/(P-3). Also

    b' >= 2(N-l)/(l'-l) >= 2(N-l)/(P-l)
       >= 2(N-3)/(P-3),

because (N-t)/(P-t) increases for 3<=t<P and N>P. This proves (1), including the version after cancelling arbitrary common labels.

**Where the OpenAI argument stops.** In §3 of the cited preprint, expanding marks and using Cauchy in the common cofactor h of mn-1=a h and rs-1=b h gives exactly bmn-ars=b-a. The proof uses a dyadic mark-product scale Y and a cutoff |bmn-ars|=O(Y), with subpower marks; these cutoffs enter the determinant primitive-vector estimate. Its hypothesis X=H_m H_n is comparable to x, the scale of mn. In our family l=mn, l'=rs and the reflected shift gives N-mn=a h and N-rs=b h, so the corresponding equation is

    bmn-ars=N(b-a).                                    (3)

With N>=P^{5/3}, mn,rs<=P, and a,b<=Y=P^{o(1)}, even the *exact* off-diagonal is impossible: |bmn-ars|<=YP<N, whereas a!=b gives |N(b-a)|>=N. Thus the issue is not just insufficient saving in a Fourier estimate. Cauchy in the common cofactor loses cross-label correlations altogether. Equation (1) gives the sharp stronger threshold (roughly 2N/P) and shows that cancellation of shared marks cannot change it. For the published fixed K groups the upper bound on one mark product is exp(2K(log P)^.2) (taking x=P), possibly with fixed comparable-scale changes; reaching the threshold would require K at least of order (log P)^.8 even if one ignored the fixed-K hypothesis. Setting x=N instead does not change the subpower nature, and breaks the comparable-scale hypothesis for the prime endpoint. A different method or polynomial-scale marks are needed.

**Scope and relevance of the external theorem.** The interior prime statistic in §7 treats prime p, the predecessor p-1, and fixed-positive-power prime slots whose upper endpoints have product at most x^{1-eps}; it achieves an o(x/log x) centered smoothed prime average. This is precisely the kind of large-divisor information absent from classical level-one-half arguments, but it is neither uniform in a growing opposite-sign shift N nor an interval of prime endpoints of length P=o(N). It cannot imply (2) by substitution. The related OpenAI weighted dilation graphs paper is [here](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Weighted-Dilation-Graphs-Smooth-Shifted-Primes-and-Totient-Fibers-September-24-2026/paper.pdf); its lifted shift theorem treats nonzero shifts bounded by powers of log x under marked endpoint and discrepancy hypotheses, not the needed uniform N.

**Consequence of (2).** Since q>P, any such factor divides at most one row: two rows differ by at most P-3<q. Also q^2>P^{2.02}>N in the stated band, so at most one such factor occurs in each row. Hence S is exactly the number of rows with a high prime in the displayed range and S<=V, with V as in #110. Mertens gives sum_{P^1.01<q<=P^1.60}1/q=log(1.60/1.01)+o(1); replacing 1/q by 1/(q-1) changes this by o(1), and the q dividing N contribute o(1), since at most one such q can divide N. This predicts (2) but does not prove it. A positive S contradicts V=0; no bounds on AP2/AP3 are needed for this conditional implication.

**Exact numerical control.** P=149, N=4456 (within the band 5/3 <= log N/log P <= 1.69), l=3 and l'=149: H=73, reduced marks 61 and 59, all prime. Equality holds in both bounds (1). Thus the threshold cannot be increased in general for arbitrary marks, even when the reduced marks are prime. This finite example asserts neither a bad family nor admissibility for the external fixed marking scheme. A Python trial-division and gcd test checked 601791 distinct label pairs for P in {11,17,29,53,101,149,197} and even N in the indicated 1.69 band, with exact integer power inequalities. No counterexample. Lean not executable.

## First unsupported estimate / gaps

Neither the published predecessor theorem nor its marked graph proof yields (2). First missing estimate: uniform prime extraction over l<=P and positive-power divisors of N-l, with N fixed and in the band, or a weaker one-sided result sufficient to force S>0. One possible route is to build a marked graph on polynomial-scale common cofactors (cf. #110); the subpower independent-label model cannot simply be copied. No claim of uniformity in N or effective threshold from the published theorem. We also do not assert that (2) is necessary.

## Quantitative gain (or quantified obstruction)

The exact separation (1) is a quantitative obstruction to a literal transfer of the marked Type II strategy that persists after any shared-label cancellation. It identifies a necessary mark scale of at least roughly 2P^{2/3} in the critical band, rather than P^{o(1)}; the numerical example realizes equality. The target (2) isolates a concrete .460053... benchmark and explains why a proof of any uniform positive lower bound would bypass the AP2/AP3 reductions in this band.

## Next action

Study polynomial-scale cofactor graphs and seek a lower bound for S at a *single* deterministic height; alternatively inspect OpenAI's independent tensor arithmetic inequalities for amplification without relying on subpower cofactor collisions. No external paid API call or rerun. No modifications to main.
