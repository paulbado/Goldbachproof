# Mur II — genuine pointwise low-low minorant wedge, and exact obstruction of direct well-factorable coverage

- Lane/time: ChatGPT sieve and analytic transfer, PI Idriss Olivier Bado, 2027-01-01 01 UTC, independent of paid sprint.
- Source: research head 114230bf (coverage, prior 00 UTC), `arith24-low-cross-20270101.md`; issue #1 through 8268868213 and latest PR #175 audit handled by coordinator. Earlier analytic comparisons: 2026-12-29 `chatgpt-2026-12-29-wall-II-maynard-marked-cofactor.md` (three-factor marked cofactor, different test), `chatgpt-2026-12-29-wall-II-triple-factorability-obstruction.md` (raw Selberg-square support, different moduli). This lane has not relied on Proposition F or any unverified recent proof for the unconditional transfer.
- Status: **unconditional positive uniform-in-height lower bound for X, not sufficient to exclude (A)**; rigorous exact support obstruction to a specified direct coefficient transfer even with arbitrarily large residue uniformity. All thresholds are leading asymptotic quantities, not explicit finite P0. No closure of Mur II, Ω or Goldbach.
- Primary inputs: J. Maynard, [Primes in arithmetic progressions to large moduli III: Uniform residue classes, arXiv:2006.08250](https://arxiv.org/pdf/2006.08250), Theorems 1.1–1.3 (pp. 2–4, specifically Thm 1.3 conditions (1)–(3)), Corollary 1.4 and remark on effectiveness p.4; classical PNT/reciprocal-prime Mertens; J. D. Lichtman, [Primes in arithmetic progressions to large moduli, and Goldbach beyond the square-root barrier, arXiv:2309.08522](https://arxiv.org/pdf/2309.08522), Defs. 1.3–1.4, Cor. 1.5 and Thm 1.7 (used only for coefficient hypotheses). A. Pascadi [arXiv:2505.00653v2](https://arxiv.org/html/2505.00653v2), Def.1.1 and Thm1.3(i) (again only the coefficient condition); J. Stadlmann [arXiv:2309.00425v3](https://arxiv.org/pdf/2309.00425), Cor.2 and Prop.2 (smooth-modulus result, inapplicable). 
- Source PR audit covers F as conditional. All new bounds below use the actual label average from arith24, no probability on N and no assumption of independent primes.

## 1. Target and notation

P prime, m=π(P)−1, N even with K=log_P N in the project band [5/3,1.68]. Average uniformly over odd prime ell≤P; define

    X_P(N)=1/m Σ_{p<r≤sqrt(P), pr>sqrt(P)} (log_P p)(log_P r)
                                    # {odd prime ell≤P : ell≡N mod pr}.

Here p,r are prime, and this is exactly arith24's unordered distinct low-low test. Write u=log_P p<t=log_P r and s=u+t. The region A is 0<u<t≤1/2, s>1/2. Ideal reciprocal-prime main-term measure of A is area 1/16. To exclude the narrow saturation branch under the inherited dependencies of arith24 would suffice to show liminf inf_N X_P(N)≥.04911. (Arith24 establishes strict limsup <.04911 on that branch.) This note does not claim the inherited F is proved, or resolve the large-b branch.

## 2. An unconditional positive minorant wedge

Take a fixed δ>0 sufficiently small for Maynard III Theorem 1.3, also δ<1/175 (necessary nonempty factor-cap range). Put a0=2/5+5δ, a1=3/7, b0=1/2+δ. Then for every such δ,

    liminf_{P prime→∞} inf_{N even, K in band} X_P(N)
       ≥ c(δ) := (δ/35−(9/2)δ²)/8 > 0.                   (1)

Uniformity is over the whole allowed band; no averaging. Indeed a positive lower measure is proved on a specific small open region:

    Wδ={ 2/5+4δ < t < 3/7,   1/2−t < u < b0−max(t,a0) }.

The lower edge t>2/5+4δ makes Wδ nonempty. Throughout Wδ, 0<u<t<1/2 and 1/2<s<b0; in fact u>1/14, u<1/10. The two-prime moduli count once in the ordered designation (q1=r the larger prime, q2=p). The boundary lines have zero reciprocal-prime limiting measure.

**Use of the primary theorem.** For all sufficiently small fixed δ, Theorem 1.3 produces a real minorant ρ of the prime indicator with Σ_{n≤P}ρ(n)≥π(P)/8. For every cap Q1∈[P^(2/5+5δ),P^(3/7)], Q2=P^(1/2+δ)/Q1, and any A>0, the sum over q1≤Q1,q2≤Q2 of maximum reduced residue discrepancies between ρ in that progression and its coprime total divided by φ(q1q2) is O_{δ,A}(P/log^A P). The function in this assertion works for any such caps; no arbitrary residue size restriction. Note specifically that ρ need not be nonnegative on composite n. Its coprime mass nevertheless has the exact uniform LOWER bound

    Σ_{n≤P,(n,pr)=1}ρ(n) = Σρ(n)−Σ_{(n,pr)>1}ρ(n) ≥ π(P)/8−2.

Only the two primes p,r can have positive ρ in the deleted multiples; they each contribute at most 1, whereas composite entries are nonpositive. No pointwise absolute bound on ρ is necessary. Thus for (pr,N)=1,

    π(P;pr,N) ≥ [π(P)/8−2]/[(p−1)(r−1)]−e_δ(P;p,r)

where e≥0 is the absolute maximal discrepancy of the minorant. This gives the desired lower bound on prime counts (not merely existence in each progression). Passing to odd labels changes counts by at most the one label 2; its total weighted X contribution is O_K(1/m), since the sum of distinct logs over any factors of N−2 is ≤K and the pair sum ≤K²/2. 

For a closed rectangle V compactly inside Wδ (with positive separation from each boundary), let t_max be its upper t endpoint and u_max its upper u endpoint. Choose cap exponents c1=max(a0,t_max), c2=b0−c1; then c1≤a1 and u_max<c2. Maynard's theorem applies to all primes of this rectangle, with weights ut≤1. Delete primes dividing N from the main reciprocal sum: in the support p,r≥P^(1/14), and there are O(log P) divisors of N that are prime in that range. Their weighted reciprocal mass tends to 0 uniformly, so the deletion costs o(1); actual summands deleted are nonnegative. The summed weighted error divided by m tends to 0, choosing A>2. Weighted Mertens Σ_{P^a<p≤P^b} (log_P p)/(p−1)→b−a yields the main term area(V)/8 uniformly over N. For finitely many pairwise disjoint interior rectangles the same result holds after summing, each error uniform. Rectangles with boundary included or excluded make no difference in the limit by continuous reciprocal-prime measure (can use half-open rectangles for no overlap). Exhaust Wδ by finite disjoint rectangles to arbitrarily small missed area; their count is fixed before P→∞. Conclude (1).

Compute area by integrating over t: on (2/5+4δ,a0) the width is t−(2/5+4δ), making triangle δ²/2; on (a0,3/7) constant width δ. Hence area δ/35−(9/2)δ². Maximizing this quadratic divided by 8 over 0<δ<1/175 gives 1/176400≈.0000056689 at δ=1/315. This is an upper bound on the numerical size of the **guaranteed lower constant from this specific region**, not an upper bound on actual X. We do not assert Maynard's unspecified admissible δ reaches 1/315 (the theorem explicitly does not specify a numerical δ, and its remark says constants ineffective). For example δ=.0001 would formally give c=.000000351517857... only IF that δ were admissible. The direct lower is well short of the target, but importantly not zero.

Why not Maynard III's Thm1.2 full prime equidistribution? Its factor caps multiply to P^(.5+δ), with Q2>P^(40δ), Q3>P^(.1+12δ)/Q2 and Q2<P^(.05−7δ) so Q3>P^(.05+19δ), also Q2 Q3<P^(.12−(34/5)δ) by the upper caps, giving Q1>P^(.38+(39/5)δ)>P^δ. A semiprime needs one actual factor q_i=1, hence product ≤P^(.5+δ)/Q_i<P^.5 (Q_i>P^δ for all i). Thus no above-BV semiprime is captured by that asserted three-factor box. Its marked-cofactor application to composite moduli is separate. Theorem 1.1, a two-factor estimate with total maximal errors O_C(δπ(P)+P(loglog P)^2/log²P) per dyadic box, does not yield o(m) aggregated error across the O(log²P) boxes of a fixed positive-area region at fixed δ. This is failure of this direct aggregate argument, not a claim that no refinement of the theorem can help.

## 3. Exact support geometry for any k-fold well-factorable direct coefficient

Here is a sharper obstruction than merely citing a level or a large largest-prime. For Q>1, integer k≥2, take the usual full k-fold well-factorability: for **every** splitting Q=∏Q_i with Q_i>1 there are 1-bounded coefficient sequences supported at integers d_i≤Q_i such that λ is their Dirichlet convolution. The argument also holds with caps allowed equal to 1, and does not require coefficient boundedness for its necessity. 
For a squarefree semiprime d=pr, p<r, the necessary and sufficient condition that a k-fold well-factorable sequence of level Q can have λ_d≠0 is exactly

    Q ≥ max(r^k, p^k r).                                  (2)

Proof of necessity: If λ_d≠0, every cap splitting must admit an actual factorization of d within caps; otherwise the corresponding convolution coefficient is zero. The equal split forces r≤Q^(1/k). If Q<p^k r while this equality-split condition holds, take k−1 equal caps at a real value v just below p (>1), remaining cap Q/v^(k−1). By Q≥r^k, the last cap is ≥p and >1, while as v↑p it tends to Q/p^(k−1)<pr. Taking v sufficiently close, the last cap cannot contain both primes, and the others cannot contain even the smaller p. Contradiction.

Sufficiency: given any splitting, let M be its largest cap. Then M≥Q^(1/k)≥r. If M≥pr put both primes in that cap. Otherwise the product of the other k−1 caps is Q/M>Q/(pr)≥p^(k−1), so at least one other cap is ≥p; assign r to the largest, p to this other cap, and 1 elsewhere. This proves every split admits an integer factorization. For the exact sufficiency for *some sequence*, take λ=δ_d (one coefficient 1 at d, zero elsewhere); for each split use the delta sequences at the individual chosen factors. Do not infer sufficiency for a general multi-modulus coefficient supported on the allowed set.

Write θ=log_P Q. Then (2) is θ≥max(kt,ku+t). Since

    max(kt,ku+t) ≥ (k²/(2k−1))(u+t),

(by taking respective convex weights (k−1)/(2k−1), k/(2k−1)), all above-BV low pairs, s>1/2, require θ>k²/[2(2k−1)]. The optimum ratio is attained on ray t/u=k/(k−1). Thus every genuinely doubly well-factorable sequence at θ≤2/3 and every genuinely triply well-factorable sequence at θ≤9/10 vanishes at EVERY modulus in X. For k≥4 even θ=1 is insufficient for any modulus in X. This quantifier is exact at finite P, not an asymptotic main-term calculation.

The zero support is unchanged by arbitrary scalar linear combinations of such sequences, even signed, and by adding a BV-supported coefficient. Therefore the strictly positive coefficient (log_P p)(log_P r) on each X modulus cannot be decomposed into a BV-supported sequence plus such well-factorable sequences, regardless of the number of summands or cancellations on other moduli. This rules out a direct coefficient comparison/detection at these levels even if residue-uniformity were granted. The proof is specific to the semiprime raw coefficient; an unrelated upper bound from convolution or a different switching identity may still be useful.

Bibliographic mapping: Lichtman's Cor.1.5 extends triply well-factorable level to <66/107 with fixed residue; Pascadi Thm1.3(i) gives <5/8, still triply well-factorable. Both lie below .9. Maynard II's 3/5 is also triple, not merely double. A hypothetical ordinary double-factorable theorem at 3/5 still has zero support by (2), and the BFI double 4/7 is even smaller. Ordinary large-residue hypotheses are a separate hurdle for a=N~P^K, but relaxing them cannot cure the zero support. Theorem 1.7 of Lichtman treats variants with larger residues; this note does not reapply any of these distribution estimates, only their exact coefficient requirements. Pascadi part (ii) concerns particular upper-bound linear-sieve weights, not a new arbitrary-weight estimate.

## 4. Number of potentially covered low pairs even with ideal level 1

Under perfect distribution on every compatible modulus in (2) at θ=1, the maximum direct lower main contribution obtainable from that support (using no estimate on its complement) is bounded by the reciprocal-prime main measure of

    A_k={0<u<t≤.5, u+t>.5, kt≤1, ku+t≤1}.

Again this means the maximum certified coverage contribution by that direct main-term method, NOT an upper bound on actual X, nor an impossibility of deducing more using additional indirect inequalities. Weighted Mertens gives Lebesgue area in the unordered exponent domain. Exact areas:

For k=2: t∈(.25,.5], u ranges from .5−t to min(t,(1−t)/2). Thus

    area(A_2)=∫_{1/4}^{1/3}(2t−1/2) dt + ∫_{1/3}^{1/2} t/2 dt
             =1/24 ≈ .0416667.

For k=3: t∈(.25,1/3], u ranges from .5−t to (1−t)/3 and

    area(A_3)=∫_{1/4}^{1/3}(2t/3−1/6) dt =1/432≈.00231481.

At θ=1 with k≥4 no compatibility by (2). Even this unrealistically favorable direct perfect-coverage twofold theorem gives 1/24<.04911. More generally if an unrestricted maximum-residue theorem were to prove perfect main terms for all moduli ≤P^θ, then the available portion of X for 1/2≤θ≤1 is

    area(A ∩ {u+t≤θ})=1/16−(1−θ)^2/4.

The direct-coverage target requires θ≥1−sqrt(.05356)≈.76857. This comparison charges no cost for exceptional moduli or for large residues and is purely ideal. Perfect distribution on a lower-level support is *not* sufficient by this positive-term argument; actual X could exceed that portion because of the complement.

## 5. Coverage map and new hypothesis candidates (not certified)

- Smooth-modulus estimates of Zhang/Polymath/Stadlmann (Stadlmann Cor.2 80ω+(80/3)δ<1 giving MPZ, and Prop.2 with exponent .5253 to sufficiently smooth moduli) use highly restricted prime factors. Directly all semiprimes pr>sqrt P have r>P^1/4, hence none has all factors ≤P^δ for the smoothness in Cor.2 (δ<3/80). No estimate can be inferred solely from its larger total level.
- A recent manuscript attributed to Brice Pouly, [*Primes in arithmetic progressions with a choice of classes modulo a large factor*](https://hexagonmath.org/pdf/2612.09874v1), Thm1.1 pp.1–2, was found on Hexagon mirror. arXiv abs/pdf for identifier 2612.09874 were inaccessible this cycle; source/authenticity and proof not verified. **No unconditional use**. Its displayed claim: for 0<δ<1/19926, fixed closed I⊂[1/10+17δ/5,245/2442−1273δ/407], 0≤ν<inf I−4δ, sums of the prime AP absolute errors to qr≤P^(.5+δ), log_P r∈I, with for each q a set B_q of allowable classes mod q having |B_q/B_q|≤P^ν, are O(P/log^A P) for every A. In our dictionary choose q=the larger prime, r=the smaller, B_q={N mod q} for q∤N and empty otherwise; ν=0. With the stated error, reduced-residue condition is handled exactly as in section 2, but then use the genuine prime count, not ρ, and get conditional lower area δ|I| by the same weighted Mertens rectangles. The widest claimed interval width is 2(1−19926δ)/6105, yielding at most 1/(2·6105·19926)<4.111e−9 (max δ=1/(2·19926)); a tiny possible additional wedge, disjoint from section 2 by small-prime exponent >.1. This is a verified implication of the displayed claim only, not a verification of the claimed distribution theorem. Its proof would require independent audit of §§3–17 (especially four-translate moment and multiplicity control) and source provenance. No model agreement.
- Full arbitrary coefficients beyond BV, especially unrestricted common moving residue N on low semiprimes, remain the needed arithmetic transfer. No secondary input from Lemma Ω was used.

## 6. Verification and first remaining lock

Companion checker `sieve01-lowpair-wf-minorant-20270101.py` verifies all rational area constants, the ideal level threshold, exact finite nonzero-support criteria (explicit rational bad cap split when r^k≤Q<p^k r, exact equal split inequality otherwise), and finite eligible aggregate weighted support at actual prime P scales. It also samples rational cap splits for positive cases as a diagnostic (proof above covers all). These finite tests neither prove any distribution theorem nor certify Goldbach. Lean/lake unavailable. No paid API calls/reruns; no main/workflow change.

First remaining lock: an actual single-height inequality on the uncovered low-pair mass giving, together with honest direct terms, liminf X≥.04911, or an independent bridge from the necessary narrow-saturation six-defect conditions to a contradiction. The unconditional positive wedge does not settle this, and no generic mean or level label is extrapolated to pointwise.
