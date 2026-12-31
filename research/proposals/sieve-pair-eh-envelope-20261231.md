# Wall II: a pair-sensitive full-EH singleton-switch obstruction, with exact group constants

- Author (lane): ChatGPT independent sieve/analytic specialist for PI Idriss Olivier Bado.
- Date: 31 Dec 2026 UTC.
- Task: issue #1, complementary high-score groups 10–12. 
- Base main: 715bb7ab8e082dc8b60a26aa5834bc80c33babf2. Sprint branch at start: beca88a3468b2506106cef089c173f434657570e (compared to branch, identical).
- Status: conditional upper-measure transfer under a precisely hypothetical progression hypothesis, plus unconditional exact obstruction to those specified upper-measure constraints on the abstract PD(A) field. No proof of EH, no arithmetic counterexample, no new unconditional estimate for J10+J11+J12.
- Assumptions: the explicit hypothetical absolute maximal-residue progression bound in Section 1, PNT and reciprocal-prime Mertens, finite optimal Selberg square and uniform harmonic identity proved in 546c4e6; the PD(A) obstruction itself invokes no progression statement about actual primes.
- Dependencies: 546c4e6da441d5abd3f2254544c60acfcf23e1c7 (uniform singular harmonic cancellation and finite optimal square); 919c5493060d11137aaa5b6a784070420e7f9a5d (PD(A) and Palm formula); 322c6ec5c9194fb41b247755e3b1e6ad006cc4bd (groups and target); ee3a0c871aca25d47ea8f2face074b124417a2a6 (cofactor-only ideal EH upper-measure obstruction); 54b48b960ce18eaacf363aba66efc1484e0b50e6 (shared graph position reconstruction, independent). No use of any extrapolated marked Maynard theorem or model agreement.

## 1. Statement

For P prime, even P^(5/3)<=N<=P^(42/25), K=log_P N, L=log P and m=pi(P)-1, count (ell,q,r) with ell odd prime <=P, sqrt(P)<q<r<=P, qr|(N-ell). Write u=log_P q, t=log_P r, v=(N-ell)/(qr), w=log_P v. Consider the strict high region u+t>1.4925, u+t<=K-delta, delta=1/3000; then v<P^.5 and each row has at most one pair.

Grant the hypothetical absolute maximal-reduced-residue prime-count input
    E(P,k)=max_(a,k)=1 |pi(P;k,a)-li(P)/phi(k)|,
    sum_(k<=P^theta) E(P,k) <<_(A,theta) P/L^A
for every fixed theta<1 and A>0. This is an EH-type assumption, not a proved distribution theorem. For fixed theta and compact supports where t>K-theta, the resulting limiting upper measure after retaining q and v exactly and sieving the remaining prime r has density
    U_theta(u,t) = 2/[u(theta-K+t)].
It also bounds every nonnegative joint test of u,t and any fixed finite-dimensional positive-exponent cylinder of the residual multiset of v: the dominating measure is
    U_theta(u,t) du dt * PD(K-u-t).
Here PD(w) denotes the entire unit Poisson–Dirichlet(1) partition scaled to total w. Limits are along any sequence P→∞, N even, K(P)→K, with uniform errors on strict-slack compact support. The assertion extends to bounded nonnegative cylinder tests whose boundaries have zero limiting dominating measure. There is also the opposite root switch (retain r and v), defined for u>K-theta, giving 2/[t(theta-K+u)]. For theta<1<K this is always the weaker measure when both are defined, because (K-theta)(t-u)>0.

Thus the ideal full-EH pair-sensitive envelope (take P→∞ first then theta↑1) is 
    U_1(u,t) = 2/[u(1-K+t)].
In contrast to ee3a0c8 this keeps the individual high-prime locations, not just their sum. However at K=5/3 the same PD(A) pair field lies below (5/6)U_1 everywhere on the full ordered triangle .5<u<t<1, u+t<K, where U_1 is defined. Its exact conditional residual law remains PD(K-u-t), so every positive joint cylinder test passes with this additional 1/6 uniform discount. Together with the previous cofactor-only envelope, even the following simultaneous strengthened constraints do not exclude PD(A):
- cofactor-only full-EH upper measure discounted by 36%;
- location-sensitive ideal EH upper measure of BOTH root switches discounted by the group-specific fractions below;
- all their positive residual-mark cylinder versions.

For the truncated rest core s=u+t<=K-delta, let h=.93 and W=min(u,h)+min(t,h)-h+(2h/3-s/2)_+ 1_(s<=K-.5), g=ceil(16W), as in 322c6ec5. The following exact **suprema** of j/U_1, where j is PD(A)'s pair density, hold (endpoints interpreted as limiting):
| g | exact supremum | decimal (for readability) | allowed groupwise discount |
|---|---:|---:|---:|
|10|124089/213200|.5820309568|.4179|
|11|4994001/5998000|.8326110370|.1673|
|12|9363127/11746000|.7971332368|.2028|

The PD(A) model has >.221 aggregate pair mass in these groups (322c6ec5 rational grid) while V^+_16,rest<=.296 would require <.149. Therefore a pair-sensitive singleton-switch upper sieve, even with the much stronger hypothetical distribution and these uniform group discounts, cannot by itself prove that bound. This is NOT a general EH impossibility result: signed dispersion, other weighted sieves and common topology/path constraints are not covered.

## Proof or derivation

### 2. Proof of new pair-sensitive transfer

Fix q,v and b=qv. Discard O(L) prime labels dividing N, at most three pairs per such label; for all remaining triples gcd(b,N)=1. Then r=(N-ell)/b is uniquely determined by ell. Sift this quotient by primes <=z_b=floor(P^(theta/2)/sqrt(b)), ignoring primes dividing N. Because b>=sqrt(P), z_b<=P^(.25) for theta<1, so the true remaining high prime always survives. On compact t>K-theta+epsilon, log z_b=(theta-u-w)L/2+o(1) with positive proportional lower bound. For a squarefree divisor d coprime to N, d|r is exactly ell=N mod bd, including if d and b share factors. The local progression density relative to X_b=li(P)/phi(b) is f_b(p)=1/p for p|b, 1/(p-1) otherwise (and zero for excluded primes p|N).

Use the finite optimal positive square of 546c4e6, supported d<=z_b. For clarity its finite denominator is G_b(z)=sum_(d<=z) mu(d)^2 prod_(p|d) f_b(p)/(1-f_b(p)). The completed lcm weights have absolute bound tau(k)^C (fixed C), uniformly b,N. The square's main term is X_b/G_b(z_b). These are the dimension-one quadratic minimization and lcm expansion, as in Kevin Ford, *Sieve Methods Lecture Notes, Spring 2023*, sec.4 p.43 (displayed identity G as sum of squares below (4.1), primary proof excerpt inspected via https://ford126.web.illinois.edu/sieve2023.pdf#page=43); our previous note 546c4e6 supplies all the uniform parameter estimates. The full direct primary PDF was challenge-gated this run; we rely on the displayed finite minimization derivation in the source commit, not an inaccessible assertion.

The sum of error terms for all q,v and their lcm d lies within
    sum_(k<=P^theta) tau(k)^J E(P,k) = O_A(P/L^A),
for fixed J (factor choices k=qvd and coefficient bounds). Even with arbitrary bounded nonnegative weighting on q,v the same absolute bound holds. Indeed trivial E(P,k)<<P tau(k)/k since k<P; sum tau(k)^(2J) E(P,k)<<P L^C by divisor harmonic sums; Cauchy–Schwarz and the stipulated EH input with arbitrarily strong log savings give the conclusion. No progression with modulus greater than P^theta is used.

For the uniform main term write C(b,N)=prod_p (1+f_b(p)/(1-f_b(p)))(1-1/p). Convolution with 1/n gives
    G_b(z_b)=C(b,N) log z_b (1+o(1)).
The residual local coefficient sums are O(p^-2) for p not dividing N, even when p divides b, and O(1/p) on p|N. The product and log moments thus grow only as powers of log log P, uniformly b<=P^theta,N<=P^1.68, while log z_b>>L. This is exactly the proof from 546c4e6, with b in place of v; it does not require b<=P^.5 apart from the old admissible modulus range which EH has replaced here. The old exact identity is
    mu_N(b)=1/[phi(b) C(b,N)] = S(N) F(b)/b,
    F(b)=prod_(p>2,p|b) (p-1)/(p-2).
For our genuine q>sqrt(P), v<P^.5 so q does not divide v. Hence mu_N(qv)=mu_N(v) (q-1)/(q(q-2)), uniformly asymptotic to mu_N(v)/q. The normalized main term, summed over q,v, is consequently
    sum_(q,v) (2/L) mu_N(v)/(q(theta-u-w)) (1+o(1)).

For exponent intervals in u, reciprocal-prime Mertens gives the limiting measure du/u. Omitting q|N makes o(1) difference. The normalized harmonic measure (1/L) sum_(v,(v,N)=1) mu_N(v) has limit dw on w intervals by 546c4e6. This also yields, jointly with v's marks exceeding fixed exponent epsilon'>0, the limiting conditional PD(w) shape: for any fixed distinct marked prime product a, all exponents >=epsilon', the measure on v divisible by a has density (1/a) 1_(w>=log_P a) dw up to uniform o(1)/a on intervals, by factoring v=a b' and using F(ab')/F(b')=1+O(P^-epsilon'). Summation over mark primes with reciprocal Mertens yields all fixed ordered factorial measures 1_(sum x_i<w) prod dx_i/x_i. Repeated prime powers at positive exponents contribute o(1) (reciprocal p^2 sum over p>=P^epsilon' goes to 0). Since there are at most floor(.5/epsilon') such parts, factorial measures determine all bounded continuous tests of this finite multiset and all cylinders with null boundaries by finite inclusion-exclusion. This recovers precisely PD(w), as proved in 919c549. No assumption on actual conditional arithmetic mark probabilities is made; the density is only for the positive sieve MAIN measure. Retaining q separately does not alter this argument because the harmonic factor `1/q` separates uniformly.

Finally the actual exponent t is K-u-w+log_P(1-ell/N), differing uniformly from K-u-w by O(P/N/L). For nonnegative continuous compact tests, uniform continuity replaces the true t by the latter expression with o(1) total cost; the upper mass on each strict-slack compact support is bounded by the same main term. Indicator boundaries can be bracketed by continuous tests with arbitrarily small dominating measure. Change variables w=K-u-t (Jacobian 1), obtaining U_theta and its conditional marked version. The root-r switch is identical (v<sqrt(P)), if its exponent margin is positive. In the high region t>=s/2>0.74625, K<=1.68, so theta sufficiently close to 1 gives a fixed positive margin for the root-q switch uniformly over the height band.

### 3. Exact counter-obstruction for the PD(A) law and groupwise margins

At K=5/3 put a=K-1=2/3; PD(A) picks a uniform anchor T on [a,1], then PD(K-T) for the rest. The old factorial/Palm calculation gives 
    j(u,t)=3 [1_(u>=a)/t + 1_(t>=a)/u], .5<u<t<1, s<K.
The conditional residual shape under each anchor alternative is PD(K-s), so also under the pair law. On the support t>=a the ratio to U_1 is
    R(u,t)=(3/2)(t-a)(1+1_(u>=a) u/t).
For u<a, R<=1/2. For u>=a it is (3/2)s(1-a/t), increasing in both s and t. Since s<K and t<1, its supremum is (3/2)K(1-a)=5/6; take u→a from above and t→1 subject to s<K to approach it. Off support the PD measure is zero (for t<=a). Hence pointwise measure domination, not just scalar total count, certifies every positive cylinder.

For each g=10,11,12 the insurance term vanishes since s>1.4925. Also u<=s/2<K/2<.93, so W=u+min(t,.93)-.93.
- Group 10: if t>=.93, W=u<=10/16<a, R<=.5. If t<.93 and u>=a, W=s-.93<=10/16 gives s<=311/200 and t<=s-a<=533/600. Bound by monotonicity at these two endpoints.
- Group 11: for u>=a, s<=4999/3000 and t<=s-a<=2999/3000. Both bounds reachable in the closure: u=a, t=2999/3000 lies in W=u=2/3 (group 11).
- Group 12: if t>=.93, W=u>11/16 so t<s-11/16<=5873/6000. If t<.93 then t<5873/6000 automatically. Thus s<=4999/3000 and t<=5873/6000. Both bounds reachable in the closure with u decreasing to 11/16 inside group 12. For each group the u<a case bound .5 is smaller than the resulting exact supreme ratio.

The companion rational program checks all values and approaches from strict interior; no quadrature. In particular the stated decimal discounts are rounded down and positive margins remain. Combining separate root switches and cofactor-only constraints is legitimate because the **same** PD law satisfies each; no addition or subtraction of separate upper gains is asserted.

A useful measure of the residual level gap: formally substitute theta>=1 in U_theta, WITHOUT claiming any valid progression hypothesis or sieve beyond level P. For theta<K the ratio on the two-anchor support is (3/2)s(1-(K-theta)/t), still increasing in s and t. On the full triangle the first possible violation of an ideal singleton-switch envelope occurs only for theta>16/15. On the truncated groups individually the corresponding algebraic thresholds (solve (3/2)S(1-(K-theta)/T)=1 with S,T the endpoints above) are
    group 10: 648911/559800 = 1.159183637...
    group 11: 16000999/14997000 = 1.066946655...
    group 12: 10792291/9998000 = 1.079444988...
The single-anchor branch would require theta>4/3 even at t=1, so does not lower any threshold. This is not a claim that progressions above P make sense in the same EH estimate, nor that merely exceeding the threshold proves the target; it quantifies the numerical insufficiency of level alone in the specified architecture.

## 4. Coverage matrix, first remaining estimate, and verification

| Method / source | What actually transfers | Gap |
|---|---|---|
| Finite optimal Selberg square, Ford sec.4 p.43 and 546c4e6 finite proof | positive pair-sensitive envelope with one retained high prime and v | not a signed residual estimate |
| Hypothetical absolute EH in sec.1 | uniform moving residue for qvd<=P^theta | not a proved theorem; even ideal full level leaves the PD(A) obstruction |
| Maynard III Thm1.2 (rechecked earlier at ee3a0c8) | marked cofactor-only level extension .102<=w | here qv exponent >=K-1-o(1)>=2/3, outside that previous level |
| Hughes [arXiv:2612.15815v1](https://arxiv.org/html/2612.15815v1), Thm12, reopened §1 | fixed nu and average over h for x<ah-nu<=2x, a in subpolynomial amplifier bands; constants depend on nu | neither the moving reflected target N nor this singleton-switch prime-count input follows; no transfer used |
| 919c549 Palm factorial law | exact PD(A) residual-mark counter-obstruction | no arithmetic realization or joint law across rows |
| 54b48b9 shared graph position reconstruction | independent exact arithmetic relations on broad high groups | singleton positive tests cannot encode such common-path covariance |

## First unsupported estimate / gaps

First remaining bound remains J10+J11+J12<.149 (necessary for V^+_16,rest<=.296), requiring a genuinely stronger estimate than location-sensitive singleton positive envelopes at full EH level. One candidate is a signed joint transfer exploiting the arithmetic path relations in 54b48b9; another is a weighted/double sieve which uses more than upper roughness of the single remaining quotient. No inference that EH alone is insufficient to Goldbach. No reuse of the refuted cofactor-only approach as closure: the explicit new comparison has both high-prime locations and arbitrary residual cylinders, with exact groupwise thresholds.

## Quantitative gain (or quantified obstruction)

The previous one-root cofactor-only level obstruction left the possibility of retaining one of the actual prime locations. The new calculation treats both choices and residual-cylinder tests. It certifies that even ideal full-EH level with extra discounts .4179/.1673/.2028 in groups 10/11/12 separately leaves the same witness viable. The formal thresholds quantify the additional level gap; no new unconditional mass improvement is claimed.

## Next action

Investigate actual signed position-sensitive transfer or two-root positive estimates using genuinely joint information (not the same rough single quotient), and test any improved estimate against the exact PD(A) field first.

Lean/lake unavailable. Rational verifier checks the constants and exact grid pointwise comparisons (diagnostic complement to proof, not an asymptotic proof). No paid API calls, no reruns, no workflow/budget change, main not modified. Goldbach and Lemma Omega remain open.
