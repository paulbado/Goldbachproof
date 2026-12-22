# Wall II: central-mass conservation lowers mixed-test modulus ceiling and survives arbitrary rank refinements

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-22
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / Lemma Ω / beyond-BV mixed moment / deterministic rank refinements
- **Status:** proved abstract-family discriminator and arithmetic exceptional-set theorem (asymptotic, effective in principle); not a pointwise theorem for Ω or W.
- **Assumptions:** the model discriminator imposes the limiting Proposition F marginal cap, as in PR #61 (F in research/proposals/claude-2026-12-16-factorable-dispersion.md, Statement, merged via #6), and no atom at 1, as enforced by the existing integrated top-range cap in docs/distribution-profile.md §2 / docs/switched-sieve.md Th. S. The arithmetic exceptional-set theorem uses only the classical additive large sieve (Montgomery–Vaughan form and dual), effective PNT/Mertens, and Akbary–Hambrook, *A variant of the Bombieri–Vinogradov theorem with explicit constants and applications*, arXiv:1309.2730v2, Cor. 1.4, (1.3), p.3 (PDF https://www.cs.uleth.ca/~akbary/EBVT-Final.pdf). No beyond-BV distribution input is assumed.
- **Dependencies:** PR #61 head a2e8415a56460b8482e7ddf0551bb2c4cd655292 and PR #60 for the cycle law; issue #1 comment at 16:51 UTC (mixed A/B test with modulus ceiling .81); PR #62 addendum (log-sharpened double large sieve). The new ingredient is the central-mass identity (1), not a repetition of the earlier central-probability bound.

## Statement

Fix the critical block X=ceil(P^(5/3)), X≤N≤2X, N even. Let a=2/3, K=5/3, b=153/200=.765, c=K−b=541/600, h=1/10000, ε=1/20000000, and J=[a,b], S=[h,2h]. Put A0=b−a=59/600. For an abstract one-appendage row law as in PR #61 with the F/top marginal cap, let A be the log-weighted marginal on J and B the log-product-weighted mixed factorial moment on J×S divided by h. Then

    max(|A−A0|, |B−A0|) > ε.

The maximum required divisor exponent is ρ=b+2h=.7652=1913/2500, reduced from .81 in the 16:51 comment.

For actual prime rows I={odd primes ≤P}, M_I=|I|, t_q=log q/log P, define

    A_N = (1/M_I) Σ_{t_q∈J} t_q n_N(q),
    B_N = (1/(h M_I)) Σ_{t_q∈J,t_r∈S} t_q t_r n_N(qr),

with n_N(d)=#{ell∈I:d|(N−ell)}. Then, uniformly for EVERY integer modulus 1≤D≤P^(113/100), and EVERY nonempty parity-compatible congruence class N≡j mod D, writing H for the number of even heights in the critical block in that class, all but

    O_ε((H L² + P^(2ρ)L)/P),   L=log P,

of those heights satisfy both |A_N−A0|≤ε and |B_N−A0|≤ε. In particular the exceptional proportion is O(P^(−47/7500)L+L²/P) in EVERY such class. For preceding-prime modulus p~P, the exceptional count in each class is O(P^.5304 L), a reduction from .62 in the preceding mixed-test result. The result also permits an extra arbitrary compatible congruence modulo d≤P^.13 on a rank progression modulo p≤P, since lcm(p,d)≤P^1.13. No coprimality with the original test factors is required.

These are genuine uniform-in-class distribution results for the two statistics, not a uniform-in-height lower bound. They exclude the one-appendage law as an explanation of typical arithmetic statistics, not arbitrary BadFamilies.

## Proof or derivation

### 1. A conserved central mass, stronger than the crude central probability

In a one-appendage law, the appended factor V has law ν on [a,1], the residual cycle mass is m=K−V, and H0(t)=Pr(m≥t). (The H0 notation avoids confusion with the progression length H.) PR #61 proves the limiting log-weighted density C(t)=H0(t)+t g(t), where g=dν/dt; F gives absolute continuity on [a,1), and the no-endpoint-atom assumption completes it. For t∈J, s∈S, the mixed log-product-weighted density is R(t,s)=H0(t+s)+t g(t): both inner coordinates contribute H0(t+s); an appended large coordinate always permits its small inner partner, since s≤2h<a≤m. The small coordinate cannot be the appendage.

Define A=∫_J C(t)dt, B=h^(-1)∫_J∫_S R(t,s)dsdt. The baseline A0 is the length of J, since the baseline factorial density is reciprocal product before log weighting. Then

    A−B = h^(-1)∫_S∫_J Pr(t≤m<t+s)dt ds ≥0.

Set x=Pr(V<b), y=Pr(V>c)=Pr(m<b). The key exact conservation identity on the complementary central interval is

    ∫_b^c C(t)dt = c − b x − c y.                  (1)

Indeed, conditional on V in [b,c], m also lies in [b,c]; the inner weighted measure on [b,c] is m−b and the appendage contributes V, giving K−b=c. For V<b the inner measure is c−b, and the appendage lies outside; for V>c both contributions vanish. Endpoint cases agree with the central value and are null under the cap. This counts LOG MASS, unlike the earlier bound on ν([b,c]).

For a≤t<1, F(t)=12/(13/3−3t) (the active branch condition is t≥5/9), so

    b x+c y ≥ c−∫_b^c F(t)dt
      = c−4 log(1223/977) > 33/10000.              (2)

The strict rational log certificate is supplied in the script: with z=(1223−977)/(1223+977), sum the first six terms of the positive series 2Σ z^(2j+1)/(2j+1) and add the geometric upper tail 2z^13/(13(1−z²)). Numerically the gap is .003364732..., but only the certified rational bound is used.

Also A−A0≥a x−(b−a)y because H0(t)≥1−y on J and every appendage below b contributes at least a. If |A−A0|≤ε, then x≤((b−a)y+ε)/a. Substitute into (2). The coefficient of y is c+b(b−a)/a=243481/240000, and the coefficient of ε is b/a=459/400. Since

    (243481/240000)(32/10000)+(459/400)ε
       =77915297/24000000000 <33/10000,

we have y>32/10000.

At the endpoint, ν((1−2h,1])≤9(2h)/(1−2h)=9/4999<181/100000, because F(t)≤9 and ν has no atom at 1. Thus

    Pr(a+2h≤m<b)>32/10000−181/100000=139/100000.

For each such m and each s∈S, the set of t∈J with t≤m<t+s has length exactly s≥h, ignoring endpoints of zero t-measure. Consequently A−B>139/10^9>2ε=1/10^7. This contradicts both tests being within ε of A0. Note that A alone need not be close to baseline; in that case it already discriminates. The proof works for the whole one-appendage family, not only its optimized law.

### 2. Safe removal of test primes dividing the progression modulus

The preceding proof does not presume any arithmetic law. For the actual two statistics, delete any tested prime dividing D from both bands, calling the modified statistics A'_N,B'_N. This is essential when arbitrary moduli D are allowed. Since each tested prime is at least P^h and D≤P^1.13, there are at most 1.13/h such primes. For any q≥P^h, n_N(q)≤P/q+1 by integer counting, independent of N. A row has at most log(2X)/log(P^h)=O_h(1) distinct tested factors. Every joint pair weight t_q t_r/h≤2b<2, and all marginal weights ≤1. Therefore the deleted total is O_h(L P^(−h)) after normalization by M_I~P/L, uniformly in D,j,N. No residue coprimality is assumed here. Deleted zero-frequency prime harmonic weights are also O_h(P^(−h)), so have no effect on the asymptotic baselines. This argument deletes primes rather than making the invalid assumption that multiplication by D preserves all original reduced fractions.

### 3. Primitive Fourier terms and the effective small-prime correction

For a test divisor d, expand n_N(d) into additive characters with coefficients (1/d)Σ_{ell∈I}e(−a ell/d), where e(x)=exp(2πix). In A'_N prime d=q contributes a zero term and primitive nonzero fractions. In B'_N the two bands are disjoint so each composite d=qr occurs with its unique labelled prime pair. Its nonzero nonprimitive terms have denominator q or r, and grouping these gives the marginal coefficients
    v_q = (t_q/h)Σ_r t_r/r,
    v_r = (t_r/h)Σ_q t_q/q,
with the sums restricted by the deletions. They are bounded uniformly in P,D (h fixed). This identity follows directly by writing a multiple of r or q in the Fourier sum; in particular there is no extra factor of two. The large q terms remain with the primitive composite fractions. The r terms sum to Σ_r v_r(n_N(r)−M_I/r) before normalization.

The latter sum is o(M_I) uniformly and effectively: r∈[P^h,P^(2h)], eventually P^h>L^10, so Akbary–Hambrook Cor. 1.4 (1.3), with x=P, Q1=L^10, Q=P^(2h), bounds the sum of maximal reduced-residue prime-count errors by
    O((P/L^10 + P^(1/2+2h) + P^(2/3+h) + P^(5/6)L)L^(9/2))
    =o(P/L),
with absolute effective constants. The theorem requires 1≤Q1≤Q≤sqrt(P), all satisfied beyond an effective threshold. Replacing π(P)/(r−1) by M_I/r costs o(M_I) by Σ_{r≥P^h}1/r²=o(1) and the single excluded row ell=2. If r|N, only ell=r can contribute, and uniformly only O_h(1) such tested primes divide N, because N≤2X. Their zero expectations cost O_h(M_I P^(−h)); their row counts cost O_h(1). Thus no ineffective ordinary BV theorem is needed for this test. Effective Mertens gives Σ_{t_q∈J} t_q/q→b−a and Σ_{t_r∈S} t_r/r→h, and the joint zero term is their product divided by h. Both zero terms equal M_I(A0+o(1)), uniformly in D.

### 4. The two additive large sieves in an arbitrary progression

After subtracting these zero and nonprimitive small terms, both unnormalized modified tests are sums over reduced odd fractions with denominators P^a≤d≤Q=P^ρ, coefficients
    c_{d,u}= (w_d/d)Σ_{ell∈I}e(−u ell/d),
where |w_d|≪_h1. Within each dyadic block R<d≤2R coefficients of the same reduced fraction have already been grouped and the spacing is at least 1/(4R²). Applying the additive large sieve at row length P,
    Σ_{d,u}|c_{d,u}|² ≪_h (P+4R²) M_I/R² ≪_h M_I,
since R≫P^a. This works just as well for semiprime denominators as primes.

On the parity-compatible progression N=N0+lcm(2,D)k the remaining denominators are coprime to lcm(2,D). Multiplication by this step permutes the reduced numerators within each d and preserves distinct reduced fractions across distinct d. Apply the dual additive large sieve to the k-interval of length H. For blocks R>sqrt(H) the resulting L² norm is ≪_h M_I^(1/2) R, so Minkowski over the blocks is a geometric sum ≪_h M_I^(1/2) Q. For the low part d≤sqrt(H), use ALL reduced fractions together in the second sieve, spacing at least 1/H; their squared coefficient norm is O_h(M_I L) by the first dyadic estimates. Its squared L² norm is O_h(H M_I L). Cutting a dyad on the threshold causes no change (a subset of separated fractions is still separated). Combining yields squared norm
    O_h(M_I (H L+Q²)).
By Chebyshev at a fixed positive unnormalized tolerance ε M_I/2, and absorbing all uniform o(M_I) terms (including deletions) into the other half, the exceptional count for the union of the two tests is
    O_(h,ε)((H L²+P^(2ρ)L)/P).
The constants and threshold can be made effective using the named effective inputs, although no explicit P0 is computed.

For D≤P^1.13, H≫X/D≫P^(5/3−1.13)=P^(161/300), uniformly in j, with nonempty parity-compatible classes. Hence the exceptional fraction is O(P^(−47/7500)L+L²/P), by 161/300−(2ρ−1)=47/7500. For D=p~P, H~P^(2/3), the count is O(P^(663/1250)L)=O(P^.5304 L), since H L²/P=o(1). If D=1 the count is O(P^(2/3)L²), the X/P term, not .5304. The proof is about these two statistics; none of the counts is a new bound on actual BadFamily heights.

### 5. Verification

The companion Python script verifies the rational log certificate, constants, conservation identity pointwise for rational V samples (before ν-averaging), band geometry and modular deletion examples. It also searches finite real prime-row instances and verifies the removal bound and exact Fourier nonprimitive partition through an integer identity for the Ramanujan grouping, not by approximating a complex exponential. All checks passed: 10,003 central-mass identities, 18,090 Fourier groupings, 1,800 genuine finite arithmetic deletion checks; rational log lower bound >.0033. Lean verifies the rational inequalities and the abstract linear implications from (1)–(2); it does not formalize large sieve, the measure limit or Akbary–Hambrook.

## First unsupported estimate / gaps

No new unproved analytic input enters the arithmetic exceptional-set statement; the model cap is a constraint (consistent with the repository's existing analytic profiles). The actual **uniform-in-height** two-test estimate remains open, and further, the one-appendage law is only a family of abstract row models. Even a pointwise two-test result would not automatically reject all BadFamilies. The very small h and tolerance make the effective threshold extremely large; no numerical cutoff or practical finite verification is claimed. The estimates for replacing small moduli are effective for this test, not a claim of effectivity of every other argument in Wall II.

## Quantitative gain (or quantified obstruction)

The exact conservation of central log mass upgrades the .81 mixed-moment discriminator to .7652, with a rigorously positive absolute tolerance 5e−8. Compared with the 16:51 result, the rank-class exceptional exponent for these statistics drops .62→.5304. By deleting test primes dividing the progression modulus, the proof holds in every compatible residue class of every modulus up to P^1.13, even for arbitrary additional rank congruences up to P^.13. This is a stronger quantifier on classes, still not the missing deterministic bound on all heights.

## Next action

Try to couple the central-mass identity to genuine arithmetic factor ownership (or replace it with a constraint valid for every admissible row law), then attack the remaining exceptional heights in rank-refined progressions. Do not claim the smaller exception count for actual BadFamilies or the full Ω budget. No API rerun, no main edit.
