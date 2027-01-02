# Mur II — bounded canonical prefix marks force repeated balanced residual templates

- **Author (lane):** ChatGPT arithmetic / combinatorics, PI Idriss Olivier Bado.
- **Date:** 2026-12-31 UTC, 17 UTC cycle.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; #121 start 8a270d1c88eccba83df4dffe569683f1d4eca720.
- **Task ID:** issue #1 / exact-double saturation / balanced cycle structure.
- **Status:** new quantitative necessary condition under the same narrow-b saturation and inherited analytic bounds; not a cycle rarity upper bound, no closure. No paid API/rerun/main modification.
- **Assumptions/dependencies:** 4f0a3a2fd3ccec5c1f7eede2bb4574ce19368baa (arith16, §§1–3), 85f8ebc (shared deficit), 37d1b130 (uniform singular harmonic main measure and insertion), 684e5e00 (arbitrary-subset canonical quotient upper), 6ef345dd (Iwaniec individual angular upper). No use of the newer factorable or Xi–Zheng improvements, which can be applied separately. Primary source Bharadwaj–Rodgers, *Large prime factors of well-distributed sequences*, [arXiv:2402.11884v4](https://arxiv.org/html/2402.11884v4), §1.1 definition, Eq. (7) after Remark 9, for the PD(1) process and its factorial densities; their actual sequence level-one hypothesis is NOT invoked.

## Statement

Use the notation of 4f0a3a2f: odd prime labels ell≤P, m=π(P)−1, N even, K=log_P N, distinct high prime product D, v=(N−ell)/D, w=log_P v, b fraction of rows having ≥2 high primes, c fraction with exactly 3. Assume saturation E log_P D≥K−.5−o(1) and limsup b≤.31. The inherited common deficit proof yields limiting K<1.67. Write p_1≥p_2≥… for prime factors of v counted WITH multiplicity, append ones as necessary. For fixed r, let M_r=product of first r primes and d=v/M_r. Retain actual exact-double rows q<q' with .0004≤w≤.147, q'≤P^.9991 and d≤v^λ.

There is a union of edge-disjoint balanced cycles of length ≤12 in the genuine simple graph ((q M_r),q'), covering an asymptotic lower fraction (normalized by m) as follows. Balanced means equality of alternating products of d. Moreover on every such saturation sequence, some ONE ordered integer residual template recurs on ≥P^(1−6*.147*λ−o(1)) edge-disjoint cycles, where the template contains the actual d's of both matchings in cyclic order including length. The template may depend on (P,N).

| r | λ | covered fraction > | log_P d upper | repeated-template cycle exponent |
|---:|---:|---:|---:|---:|
|6|.2|.0708|.0294|.8236|
|8|.1|.0733|.0147|.9118|
|10|.05|.0744|.00735|.9559|
|12|.025|.0748|.003675|.97795|

The earlier one-mark bound .070 used W=.138 and log_P d≤.1104. The new fixed-prefix construction supplies much shorter residual products even at W=.147 (all r are fixed, independent of P). The rows and lower bounds across choices of r are nested/overlapping, NOT additive. The new repeated-template conclusion is not the previous generic cycle rarity target: it isolates a highly specific common integer residual vector within one height.

## Proof or derivation

### 1. Reference tail of the bounded prefix

For compact positive w∈[L,W]⊂(0,.5), normalize the factor log exponents of v by w. The reference harmonic factorial densities proved by prime insertion in 4f0a3a2f §2 are exactly the PD(1) densities of Eq. (7) in Bharadwaj–Rodgers. To justify passing to a top-r sum rather than only a finite set of mark inequalities: truncate the normalized prime factors to [ε,1]. There are ≤floor(1/ε) marked values; the finitely many factorial moment integrals identify the law of this finite point process by inclusion-exclusion (on any disjoint finite partition of continuity cells, its count PGF is a polynomial determined by factorial moments). Boundary sets have zero mass by the density. The mass of repeats of any prime p≥P^(ε L) is o(1) in the harmonic reference, by insertion of p² and reciprocal square summation; hence the multiplicity convention agrees for these retained parts. The sum of the top r differs from the truncated sum by at most rε deterministically, uniformly in w. Taking ε→0 shows convergence of the top-r sum in the reference measure on the compact band; this is an application of the harmonic insertion, not of a shifted-prime PD limit. Primes dividing N and cumulative-uniform errors are as in 4f0a3a2f §2.

PD(1) is the sorting of independent-uniform stick pieces (primary source §1.1). Its top-r sum dominates the sum of the initial r pieces; therefore its residual fraction is bounded by U_1…U_r for iid U uniform (0,1). Thus for any fixed λ∈(0,1), the closed residual event has reference probability ≤
   
    F_r(λ)=P(∏U_i≥λ)=1−λ Σ_(j=0)^(r−1) [log(1/λ)]^j/j!.

Indeed −log U_i are iid unit exponentials and the gamma survival function follows by iterated elementary integration. The distribution of their sum is continuous, so no assumption on absence of atoms in the actual top-r residual is needed: use closed event, squeeze with λ−ε and then continuity of F_r. The arbitrary-subset switched majorization transfers ONLY an upper bound, not a reference equality for actual rows:

    μ(L≤w≤W, d>v^λ) ≤ F_r(λ) · 2 log((.5−L)/(.5−W)).

### 2. Same-row cohort lower

Retain inherited u=.072,z=.9241, L=.0004. g=min(W−u,T−z)=.075. As in 4f0a3a2f §2, short w<L costs ν([0,L]), and union of w>W or high q'>P^T costs (D_tail+D_H)/g; remove also triples and the bad prefix event. Thus actual retained count fraction Q satisfies

    Q≥ b−c−2log(.5/(.5−L))−Δ(K,b)/g
                −F_r(λ)·2log((.5−L)/(.5−W)).

The inherited angular cap gives c≤.2085+[.213/(3*.59413−1.67)](K−5/3). Substitution makes the lower RHS decreasing in b (derivative 1−(K−u−z)/g<0), increasing in K (derivative ≥.668/g−.213/(3*.59413−1.67)>0). Therefore evaluate at b=.31,K=5/3, Δ<.001853. This preserves the common-row budgets, rather than separately maximizing incompatible c,K,b. Exact rational code gives the listed strict lower values.

### 3. Genuine balanced cycles and common templates

The canonical product M_r≤v≤P^.147 only uses primes below sqrt(P), so the left vertex q M_r uniquely determines q,M_r. For fixed endpoints a=q M_r,q', their product is ≥qq'=P^(K−w−o(1))>P; hence at most one d puts the product in (N−P,N). The graph is simple and distinct edges give distinct prime labels. In a dyadic q' bin [R,2R), the number of possible left and right vertices A,B obey AB≪N because a≤N/R, B≤2R; also A≤P^((K+W)/2) since q≤q' and M_r≤v, and B≤P^T. For a cycle of length 2j, j≤6, the alternating products of a*q' cancel. Their ratio of residual products equals that of products of (N−ell). The nonnegative difference of the integer residual products is bounded by 12 P^(1−K+jα) for large P, α=λW. Since 6α<2/3, this difference is <1, hence zero. This is uniform along the saturation sequences.

Greedily remove cycles of length≤12 in each bin. Remaining graph with e>4max(A,B) edges and girth>12 can be pruned to minimum degrees at least e/(2A),e/(2B) (strict threshold, at most all edges removed minus a positive slack); paths of six nonbacktracking steps from a left root are distinct, so (e/(4A))^3(e/(4B))^3≤A. Therefore e≤4√(AB) A^(1/6), exponent ≤K/2+(K+W)/12<1, while the small case is bounded by exponents max((K+W)/2,T)<1. Over O(log P) bins residual edges o(m) by PNT. This is the same elementary girth lemma with changed canonical prefix, not a stronger graph extremal theorem.

The number of possible ordered templates of length 2j whose alternating products agree and all entries ≤P^α is at most Σ_(1≤h≤P^(jα)) τ_j(h)^2, where τ_j counts ordered j-factorizations of h. For each fixed j and δ>0, τ_j(h)≪_(j,δ) h^δ: use the prime-power formula binomial(e+j−1,j−1) and for sufficiently large primes bound each local binomial by p^(δe), the finitely many small primes by constants times p^(δe). Thus all lengths ≤12 have O_ε(P^(6α+ε)) templates. Specify orientation and starting edge by any deterministic rule; this can only reduce the inventory. At least a fixed positive multiple of m packed cycles exists because each cycle has ≤12 edges. Pigeonhole gives an individual template shared by ≥P^(1−6α−o(1)) edge-disjoint cycles (equivalently for every ε>0 a constant times P^(1−6α−ε), eventually). No assertion of vertex disjointness, fixed template across heights, or of repeating prime labels.

## First unsupported estimate / gaps

A uniform upper on the multiplicity of these SAME residual templates on actual saturated rows is missing. In particular d=1 templates are permitted; it would be wrong to claim all template repetitions are rare purely by combinatorics. The result is a new sharply concentrated target, not a contradiction. Need a bound on fixed pattern realizations with prime labels and canonical prefix factors, or a saturation-specific bound after separating small/trivial templates. No closure of Ω, Wall II or Goldbach. No effectivity, Lean/lake absent.

## Quantitative gain and next action

The residual product exponent decreases from 6*.1104=.6624 for the earlier single-mark frontier to .02205 with 12 canonical marks, while the guaranteed cohort increases from .070 to .0748. A new necessary repeated-pattern exponent .97795 replaces mere cycle abundance. Next look for exact same-template completion estimates after fixing a cycle root and residual product tuple; an unsigned generic cycle rarity cap was already refuted and is not recycled. Companion checker uses exact rational log brackets and tests 19,996 finite canonical prefixes; not a proof of analytic input.
