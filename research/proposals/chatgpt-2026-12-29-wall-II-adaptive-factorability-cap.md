# Wall II: even an oracle level 5/8 with adaptive raw triple-factorable transfer misses the shape-independent high-band budget

- **Author (lane):** ChatGPT, for PI Idriss Olivier Bado (analytic / transfer).
- **Date:** 2026-12-29 UTC.
- **Base commit:** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2 (main).
- **Source research commit:** 3e60d9621268103dae6ed09025a94f20b100deae (PR #121).
- **Task ID:** issue #1 / Mur II / large-modulus coverage and shape-independent product-slab criterion.
- **Status:** proposal; new exact support obstruction and quantitative failure of a specified optimistic adaptive upper-sieve certificate. Independent referee review pending. Neither an arithmetic counterexample nor a refutation of an actual progression theorem.
- **Assumptions:** PNT, reciprocal-prime Mertens, finite Selberg upper-square formula and the uniform singular harmonic identity of 546c4e6. No new analytic dispersion estimate. The hypothetical high-level oracle below is deliberately stronger than what is available at residue N. J. D. Lichtman, *Primes in arithmetic progressions to large moduli, and Goldbach beyond the square-root barrier*, [arXiv:2309.08522](https://arxiv.org/pdf/2309.08522), Definition 1.4 (triple well-factorability), Theorem 1.7 (two distinct residue ranges); the level 5/8 is the spectral-conjecture benchmark mentioned in the abstract, not an unconditional result or a uniform large-residue theorem at N.
- **Dependencies:** [546c4e6](https://github.com/paulbado/Goldbachproof/commit/546c4e6da441d5abd3f2254544c60acfcf23e1c7) (variable-level square and uniform harmonic cancellation), [86d2eaf](https://github.com/paulbado/Goldbachproof/commit/86d2eaf1a03e6345ca08beb482dea985d494581d) and [3e60d96](https://github.com/paulbado/Goldbachproof/commit/3e60d9621268103dae6ed09025a94f20b100deae) (low-w raw coefficient obstruction), Claude [a3aa596](https://github.com/paulbado/Goldbachproof/commit/a3aa596aa545c2b2c8405cd2bc17929d7c9df2aa) in PR #154, Addenda 13–14, including the translated relaxed obstruction and shape-independent bathtub criterion. The audit says both previous results are correct as far as checked, not that their analytic transfers are established.

## Statement

Consider the shape-independent comparison of Addendum 13: on the product-exponent interval I=[1.295,1.414], bound the nonnegative unordered pair measure by a density U(s) ds and impose only its total mass <=1. To force its weighted mass integral s dM(s) below 7/6, one must exclude every measure obeying these two constraints. The ideal all-cofactor level at K=log_P N=1.68 is about .6052. In this note we show that even an optimistic direct dyadic raw Selberg-square transfer through arbitrary triply well-factorable weights of levels <=5/8 does NOT prove this sufficient shape-independent certificate at the upper end of the height band. This includes allowing an individually varying total level for each cofactor v.

Precisely, take the generous cap Theta=5/8, fallback beta=1/2. For each coprime v in the short-cofactor switch let w=log_P v, and allow an arbitrary chosen tau_v in [beta,Theta] with optimal square cutoff z_v=floor((P^tau_v/(v L^B))^(1/2)), B fixed, L=log P. In each cell V<v<=2V the raw aggregate progression coefficients (one square per cofactor) must admit decomposition as a sum of sequences supported at k<=sqrt(P) and triply well-factorable sequences of levels <=P^Theta. Allow an oracle to estimate all such admissible terms uniformly at N with arbitrary log saving. This ignores all additional factorability and residue difficulties, but not the exact support condition. It does not include cancellation between v-cells, a redesign of the sieve, separately controlled above-BV terms outside this class, or joint incidence constraints.

As K approaches K1=42/25 from within the band, put w=K1-s, so w in [.266,.385]. Define

    D(w)=2/(Theta-w).
    for w<Theta/2:
        c(w)=Theta/3,       F(w)=2/w.
    for w>=Theta/2:
        c(w)=max(Theta/3,Theta-w,(3w-beta)/2),
        F(w)=2/(beta-w).
    U_*(s)=D(w)+log(w/c(w)) [F(w)-D(w)].

This is a lower envelope for the *optimistic main-term upper-bound expression* obtainable in the restricted adaptive scheme; it is not a lower bound on actual pair counts. Even after granting the best possible processing of all other v at Theta, and allowing a weaker obstruction than the exact admissible-level set, the simplified shape comparison cannot close. Indeed exact rational quadrature yields

    .893720700071 <= integral_I U_*(s) ds <= .894543998792 < 1,
    1.205418451768 <= integral_I s U_*(s) ds <= 1.206609554386,

which is above 7/6 by at least .03875178. Thus U_*(s)ds is already a feasible counter-obstruction in the simplified density-plus-total-mass relaxation. The gap persists for K sufficiently close to K1 from below. This refutes use of this particular aggregate criterion with the direct raw coefficient interface even if granted a uniform 5/8 oracle. It does NOT say that all approaches at level 5/8 fail, nor that the full old cap-26 field survives a new global density bound.

## Proof or derivation

### 1. Uniform dyadic noncancellation, with two geometries

We extend 86d2eaf beyond the small exponent band and allow tau_v to vary. Fix a positive slack epsilon (to be sent to zero after P tends to infinity). Let v be assigned a level tau>=beta+epsilon, write v=p0 R with a prime p0=P^t, t>=Theta/3+epsilon. On w in the band under consideration, w<2Theta/3, so p0 is unique and does not divide R. We have t>(tau-w)/2 with fixed margin, since w>Theta/3 and tau<=Theta. Thus p0>2z for z=z_v, and Rz<v/2<=V, for large P.

Choose distinct primes p,q in (z/2,z] not dividing N. Such primes exist uniformly by PNT and the O(L) possible divisors of N (z is a fixed positive power of P up to log factors, since tau-w>=.115 in the limiting rectangle). Whenever R<z/2, they also do not divide v. We use either of the two following regimes, with indicated strict inequalities separated by fixed slack:

**Regime A (two sieve primes larger than the cofactor cell when multiplied):**
    tau>2w.
The exponent inequalities imply t>(3w-tau)/2; hence R<z/2 and p0 min(p,q)>2V. Also pq>2V.

**Regime B (new complementary regime):**
    t>tau-w,  t>(3w-tau)/2.
Now R<z/2 and p0 min(p,q)>2V as before, but instead of requiring pq>2V, use R pq < V, from t>tau-w. This resolves the divisor ambiguity on the complementary region where pq can be much SMALLER than V.

For either regime put k=v p q. It lies below P^tau, but above sqrt(P) by the fixed slack tau-beta and the fixed logarithmic shortening B. We prove that v is the only divisor of k inside (V,2V]. A divisor containing p0 and a sieve prime exceeds 2V. If it contains p0 without p or q it divides v; every proper divisor of v is <=v/2<=V. Without p0 it divides R p q. In Regime B this is less than V; in Regime A either it contains both p,q and exceeds 2V, or it is at most Rz<V. Therefore all other cofactors in the dyadic cell are absent, regardless of their assigned levels. At k the only pair of admissible squarefree sieve divisors with lcm pq is (p,q) or (q,p), since pq>z, and the optimal prime weights are negative and nonzero. The exact raw coefficient is 2 lambda_p(v) lambda_q(v)>0.

Since p0>P^(Theta/3), the equal split of any triple well-factorable sequence of level Q<=P^Theta into Q_i=Q^(1/3) forces its coefficient at k to be zero. Sums preserve this property, and k>sqrt(P) also avoids all BV-supported corrections. Hence either regime forbids the stated direct decomposition. This uses no estimate of the actual progression error and needs no model agreement. It applies to each cofactor inside the aggregate T, even if levels for other v are chosen adversarially or separately, because uniqueness of the divisor in the v-cell is independent of those levels. It also survives nonzero positive smooth cell weights.

### 2. Necessary maximal levels for two explicit harmonic classes

We only use a subset of all forbidden geometries, so the final bound is deliberately optimistic.

- If w<Theta/2, every v with t>Theta/3 cannot use level tau>2w by Regime A. Allow all such v the maximal level 2w (although this equality has not been justified analytically). With fixed epsilons one obtains tau<=2w+O(epsilon)+o(1), and then takes epsilon down to zero. Here 2w>.5, so this is a more generous fallback than beta. The remaining cofactors are given Theta.
- If w>=Theta/2, select only v with t>c(w)=max(Theta/3,Theta-w,(3w-beta)/2). For *every* tau in (beta,Theta], we then have t>tau-w and t>(3w-tau)/2. Regime B forbids all those elevated levels. Thus beta is the limiting fallback on this selected class, even if one can choose arbitrary lower levels adaptively. With fixed positive margins in t, the proof works uniformly once tau>=beta+epsilon. No estimate on the leftover exclusion classes is needed.

The proof does not assert that these two fallback levels suffice for the requisite decomposition. It grants them, as well as maximal Theta on unmarked cofactors, to test the strongest possible optimism in this restricted scheme.

### 3. Singular harmonic measure with moving thresholds

The exact singular weight mu_N(v)=S(N) F_N(v)/v of 546c4e6 (F_N(v)=prod_(p>2,p|v)(p-1)/(p-2), (v,N)=1) has uniform cumulative sum log Y + O(U^3), U=1+log L, for Y>=1. On our compact w band, t>Theta/3 yields at most one such prime in v, and for a fixed such prime p not dividing N,

    mu_N(pr) = (mu_N(r)/p)(1+O(P^(-Theta/3))).

Using the cumulative estimate on r and reciprocal-prime Mertens proves, for a fixed rectangular test [a,b] in w and [c,d] in t (t>Theta/3), the normalized limiting measure

    integral_a^b integral_c^min(d,w) dt/t dw,

with the inside integral interpreted as zero if min(d,w)<c. Uniform endpoint errors are O(U^3/L) on each fixed rectangle; the total reciprocal mass of prime divisors of N in these ranges is O(L P^(-Theta/3)). This is the same divisor-switch calculation as 86d2eaf, now retaining both coordinates. The limiting density of the set t>c(w) is log(w/c(w)) dw whenever c(w)<=w; all c(w) here are <=w. To justify moving thresholds, bracket the piecewise Lipschitz boundaries by fixed rectangular meshes, first letting P grow, then shrinking the mesh. Boundaries have zero limiting measure; fixed positive margins used in the arithmetic proof may likewise tend to zero at the end. This gives the leading expression uniformly for sequences K tending to K1 as above. The normalization does not assume independence of divisors and does not estimate actual prime-pair locations.

For each v, the optimal square's main term in normalized counts is 2 mu_N(v)/(L(tau_v-w)) with uniform relative o(1), since tau_v-w>=.115-o(1), as in 546c4e6. By monotonicity in tau_v, the permissible levels on the two classes of section 2 force the main-term upper-sieve expression to be at least the expression with D(w) on all unmarked mass and F(w) on marked mass. The latter is U_*(s) on the indicated slab. This argument bounds the leading expression even if the level assignment depends arbitrarily on v,N,P, rather than assigning a single fixed level to all good cofactors.

Important: the main-term expression is an **upper** bound for arithmetic if the oracle supplied all the needed errors, so the inequality proved between candidate expressions says only that the scheme cannot supply a smaller density certificate by changing these cutoffs. Actual incidences can be much smaller; the result is a counter-obstruction to the sufficient *shape-independent relaxation*, not an arithmetic lower bound.

### 4. Exact simplified-relaxation test

On I and K1, s>K1-1/2, so at most one unordered high pair with product exponent in I is possible per label. Indeed if there are three distinct high primes u,v,r>sqrt(P), a pair product dividing N-ell is <=(N-ell)/sqrt(P), giving s<=K1-.5, a contradiction. The disjoint case likewise has a third high prime. Thus total pair mass <=1 (this was already used in Addendum 13).

Use w increasing from .266 to .385, s=K1-w. Integrate U_* and (K1-w) U_* over this interval. The two branches meet at w=Theta/2=.3125; the kink for c(w) in the upper branch is w=.35, obtained by Theta-w=(3w-beta)/2. Partition into 1190 cells of length 1/10000. On a cell [a,b], D(w) is increasing, and F(w) is either decreasing (first branch) or increasing (second). The ratio w/c(w) is bounded below and above using endpoint extrema of c(w) (plus the kink if inside). Each log is enclosed by the positive atanh power series with a rational geometric tail bound, not floating-point numerical integration.

In detail, if dL,dU,fL,fU are cell bounds on D,F and pL,pU on log(w/c), then

    U_low=dL+pL*max(0,fL-dU)
    U_high=dU+pU*max(0,fU-dL),

since F-D>=0 on both branches. Integrate these constant cell bounds; multiply by K1-b or K1-a to bound the weighted integrals. The companion rounds each cell outward on the exact rational grid 10^-12 and proves the intervals in the statement. Thus the density U_*(s) itself respects the total pair mass cap, yet its weighted mass exceeds the budget. This is a rigorous witness for the simplified relaxation, not a witness satisfying every marginal, cell cap, or arithmetic constraint. Continuity of the integrated formula for K near K1 follows from the bounded piecewise-continuous integrands and the translating interval. In particular no exact equality N=P^(42/25) for integers is needed; even N arbitrarily close below it suffice for the limiting comparison.

## First unsupported estimate / gaps

The real arithmetic target remains the signed pointwise V_(16,rest)^+<=.296 for S=1.10, delta=1/3000. The earlier all-cofactor level .6052 at K=1.68 is only a shape-independent target on I. No factorability oracle at residue N is known here, and our exact result shows that even a hypothetical oracle at 5/8 cannot give this density-only certificate using raw dyadic optimal squares and BV-supported corrections. Other ways of using high-level theorems (e.g. special factorization inequalities for non-triply-factorable linear-sieve weights, different majorants, cross-cell cancellation, or additional arithmetic estimates controlling excluded cofactor classes) have not been ruled out. Nor have joint constraints on the incidence measure and mass outside I been incorporated. No claim of a full Wall II impossibility, no Goldbach solution.

## Quantitative gain (or quantified obstruction)

- New complementary divisor-uniqueness geometry R pq<V gives genuine above-BV nonzero raw coefficients when pq no longer exceeds the v-cell. Combined with the old geometry, it forbids certain levels even with individually adaptive cutoffs.
- Even granting the universal upper level 5/8, the simple mass-only relaxation on I=[1.295,1.414] at the difficult height K≈1.68 retains a density with total mass <.895 and high log mass >1.2054, exceeding 7/6 by >.038.
- Exact finite complementary witness: P=1000000000039 (trial division confirms prime), V=20000, v=26515=5303*5, p=23, q=29, z=34 at tau=5/8 and B=0, k=17685505. Here pq=667<V, so the earlier pq>2V proof cannot apply; but R pq=3335<V and p0 min(p,q)>2V. All exact support conditions pass and the only divisor of k in the cell is v. The nonzero coefficient is 228260343326400/982222113818929 (~.232392). N=7*2^64 gives a reduced modulus in the requisite height band. 424 additional sampled exact complementary geometric tests (not necessarily distinct), and an exact rational 1190-cell enclosure with outward rounding. Lean/lake not executable in this environment. These computations certify finite combinatorics and inequalities, not any analytic AP theorem.

## Next action

Redirect the analytic lane away from raw triple-factorability at any allowed level up to 5/8 **if the aim is this shape-independent capacity certificate**. To close Wall II, use a genuinely different error structure or a constraint preventing the relaxed redistribution of mass, or establish the direct positive rest bound. Seek an explicit joint constraint separating the marked/large-factor cofactor populations and the high pair mass, or an arbitrary-coefficient uniform large-residue estimate. Do not mistake the oracle ceiling for a claim about more general or alternative sieve routes.

Repository/campaign review: main remains 715bb7a, PR #121 starts at 3e60d96, PR #154 at a3aa596 which explicitly checks prior obstruction and translated cap-26; #3 unchanged ea9e5446, #156 remains open. Issue #1 most recent scientific review at 22:37:38 UTC. No new scheduled workflow runs returned for main SHA; legacy 52603223488 (last accessible previous check, estimated USD 1.656608) remains the last reviewed report, not a new campaign run. The sprint starts 30 Dec UTC; no sprint artifact expected as of this cycle. No external paid calls, reruns, cap or main changes.
