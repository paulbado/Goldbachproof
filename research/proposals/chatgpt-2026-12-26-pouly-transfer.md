# Mur II: transfer of Pouly's modular-fraction moments and a marked Richert lower bound on actual two-/three-prime labels

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / Lemma Ω / large moduli and actual 2–3-prime label correction
- **Status:** quantitative conditional transfer; the new external analytic input is a recent proposed proof, NOT independently certified. We prove the sieve and scalar consequences conditional on that precise input. No Wall II closure.
- **Assumptions:** Brice Pouly, *Moments of modular fractions and the Brun–Titchmarsh inequality for almost all moduli*, [Hexagon 2612.06898v1, 24 December 2026, Theorem 9.1, pp. 15–17](https://hexagonmath.org/pdf/2612.06898v1), only k=2 here. Its author explicitly states on p.19 that the analytic proofs are proposed and no part is claimed human-verified. Also PNT, Mertens, fixed-k divisor bounds, classical upper and lower dimension-one linear sieve with absolute remainders, and Iwaniec, *A new form of the error term in the linear sieve*, Acta Arith. 37 (1980), Th.1 (7)–(9), pp.308–309 ([DOI](https://doi.org/10.4064/aa-37-1-307-320)), for the factorable upper estimate in Part A. Sieve functions as in [Tao, linear sieve notes](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/). The Richert weight is elementary and its positivity/support argument is derived below; no invoked numerical almost-prime theorem.
- **Dependencies:** [#115](https://github.com/paulbado/Goldbachproof/pull/115), head 752cd1bf62bd8a0dcc635b82fcd62b98d9828ad6, its definitions, certified upper budget <3.098226, endpoint handling and conditional FA/F inputs; [#118](https://github.com/paulbado/Goldbachproof/pull/118) for the >1.96206 benchmark and sparse-character reduction; [#119](https://github.com/paulbado/Goldbachproof/pull/119), head b0e45de1c7a6b4bff78ed1eca04958cd0f5b5c9e, previously gave an unconditional lower for all rough composites on a patch, NOT specifically Ω=2 or 3. Part B requires Pouly only, not FA/F or #119.

## Statement

Keep P,L,N,K,t,Q,lambda(t),u(t)=2lambda(t)/7 and C(N)=C_2(N)+C_3(N) exactly as in #115, including full dyads in [P^(.5+.00001),P^(1−.00001)] and 5/3≤K≤1.667. C_j counts actual odd labels ell≤P with exactly j prime factors (multiplicity), all >P^u(t), with log q weight for q|N−ell. Take limits P→infinity.

**A. Stronger sufficient criterion.** Conditional on the same FA/F remainders as #115 AND Pouly Theorem 9.1, without changing the definition of C,

    Sigma_large(N) ≤ 3.082 P − C(N) + o(P).                       (A)

Thus C(N)≥1.916P uniformly on hypothetical BadFamilies suffices, instead of 1.94P. Failure requires C(N)≤(1.915334+o(1))P, i.e. a deficit >.0467P relative to the certified generic benchmark 1.96206P. The threshold is not proved.

**B. Positive actual two-/three-prime correction on a low strip.** Conditional on Pouly Theorem 9.1 alone, define C_low as C restricted to full dyads with t∈[.5001,.515] and labels with at least one prime factor in (P^.20,P^.245]. Uniformly at every admissible even N,

    liminf_(P→∞) inf_N C_low(N)/P > .00023.                      (B)

The bound is small but unlike #119 it counts genuine labels with Ω in {2,3} only. Neither ordinary Buchstab recursion at the unchanged level nor the lower sieve on all rough composites in #119 established this. If the external input fails, our implication does not give an unconditional bound. No assertion about a counterexample to the original conjecture follows.

## Proof or derivation

### 1. Exact usable input from the new preprint

Let e_q be the additive character modulo q and define

    R_q(d;a,y)=1_{(d,q)=1}(#{l≤y/d: dl≡a mod q}−y/(qd)).

Theorem 9.1 asserts, for Q≥P^(.5), k≥2, M≤(P^k/Q^(k+1))^(1/(k−1)) P^(−sigma), N0≤Q^(1/k), and any common |beta_n|≤1,

    sum_(q∼Q) max_(a unit mod q) sum_(m≤M)
       sup_(0≤y≤P, J interval in [1,N0])
       |sum_(n∈J) beta_n R_q(mn;a,y)| << P^(1−sigma/200).

Its statement permits subpolynomial coefficient factors after shrinking the saving. In particular the inner absolute values and max over a are in the right places. Set k=2; the allowable m-exponent before slack is 2−3t and n-exponent t/2. We use sigma=.0005, m-exponent 2−3t−.001 (or minus .0005 for Part A), and n-exponent t/2−.0005 for Part A. For all the Part A and B strips M,N0 are positive powers, less than Q. All uniform estimates are applications of the same fixed k,sigma statement across dyads, not a moving-order use of a pointwise asymptotic.

For an odd d and prime odd q coprime to a, the remainder for counting odd ell≤P divisible by d equals exactly

    R_q(d;a,P) − R_q(d;a inv_q(2),P/2).

This follows by putting ell=2l in the even part, since (2,d)=1. Real cutoffs cause no main-term rounding discrepancy. This works for d=mn with both factors odd (and also common primes between them). Thus the same conclusion holds for odd labels after two applications of the uniform maximum. Restrict to prime q; weights log q cost at most O(L). For q|N in the critical band there are O(1) such q in the entire dyadic range; the lost log weight for all odd labels is O(P L/Q+L) per q, o(P), and for prime labels even less. This proves exactly the parity and residue interface needed here.

The external paper's proof of Theorem 9.1 relies on its centered modular-fraction moment (Theorem 2.1), changing modulus inside the expanded moment and removing the zero frequency. I checked the theorem statement, parameter restrictions, the common-coefficient requirement and its own sieve application in §10. I have not independently reconstructed that analytic moment theorem, which is the first external open audit. Its Lean file only checks selected finite algebraic steps, not the analytic estimates (as the author explicitly notes). No credit is given to the result merely because it was AI-assisted.

### 2. Part A: same cutoff, higher sieve s on four disjoint strips

In #115, on a dyad with s=7/2, the upper sifted main coefficient (with scale P log(2)/L) is e^(−gamma)F(s)/u. Use the identical cutoff z=P^u, but on the following cells replace the sieve level by P^(2−2.5t−.001). This is the product MN0 from §1 with .0005 slack on each factor. The factorable upper-sieve theorem of Iwaniec with common coefficients independent of q,a at fixed sieve parameters applies exactly as in Pouly §10 (10.2),(10.4); the inner n coefficient may impose n|P(z), and the outer m coefficient has bounded size. For odd labels omit 2. The reference main term is P/(2q), density 1/d for odd d supported below z<q, and Mertens gives V(z)=(2e^(−gamma)+o(1))/(uL). Theorem 9.1 bounds each signed remainder by O(P^(1−c)) summed over q, hence also with log q weights. The finite number of coefficient families depends only on the fixed linear-sieve approximation parameter; take this parameter small after fixing the margins. There is no assertion of arbitrary absolute r_d control at the full product level.

| t cell | lower s at improved level | lower decrease of e^(−gamma)F(s) from s=3.5 |
|:---|---:|---:|
| [.5001,.524] | 4.75 | .034 |
| [.524,.547] | 4.5 | .032 |
| [.547,.568] | 4.25 | .029 |
| [.568,.585] | 4 | .024 |

All s comparisons follow from the affine inequalities 2−2.5t−.001 > s u(t), at both endpoints of each cell (the first branch of lambda is active). On 3≤s≤5, the delay equation gives

    e^(−gamma)F(s)=2(1+integral_0^(s−3) log(1+x)/(2+x) dx)/s,

since f(s−1) uses its elementary formula through argument 4. F is nonincreasing. The companion checks the differences with rigorous log enclosures and left/right rectangles; the integrand is increasing for x≤2 because (2+x)/(1+x)−log(1+x)>0 there. Since u(t)<.1496, the coefficient gain after the dyadic Riemann sum exceeds

    [(.524−.5001)*.034 + (.547−.524)*.032
      + (.568−.547)*.029 + (.585−.568)*.024]/.1496 > .017.

End dyads that intersect a fixed cell boundary may instead be estimated with the old sieve; O(1) such dyads cost o(P). The use of a higher level DOES NOT change z, hence does not change the sifted partition or any C_j label. Subtract exactly the same actual C(N) as in #115; on all remaining strips use its conditional FA/F and switched endpoint estimates. Its certified upper main, including endpoints, was <3.098226. Reducing it by >.017 gives <3.082; the other o(P) errors are uniform, including q|N. This proves (A), with strict room for the sieve approximation. The small label convention remains as in #115. The bad-family inequality follows from the same log mass argument in #115, Sigma_large≥(7/6−o(1))P. Since 3.082−1.916=1.166<7/6, the proposed threshold follows.

### 3. Part B: prime marks and a full absolute cofactor remainder

Take the following disjoint t strips, and mark primes p in the indicated exponent range v=log_P p:

| t range | v range | guaranteed weighted-sieve coefficient |
|---|---|---:|
| [.5001,.505] | [.20,.245] | .46 |
| [.505,.510] | [.20,.245] | .19 |
| [.510,.515] | [.225,.245] | .15 |

For each t and v strip let D=P^delta with delta=2−3t−.001. Use Theorem 9.1 with m=d≤D, n=p, and beta_n the fixed prime indicator on the indicated range; indeed .245<t/2. Unlike the usual product-level sieve this gives the full ABSOLUTE sum over d for the marked cofactor, simultaneously in every residue. Apply §1 odd restriction to the labels ell=pm with p odd and m odd. Let Z_q=P/(2q) sum_p 1/p. For d odd the marked cofactor divisibility count A_{q,d} on (p,m), pm≤P, pm≡N mod q, d|m, has main Z_q/d. For every fixed j,

    sum_(q∼Q prime,q∤N) log q sum_(d≤D, d odd)
             tau_j(d)|A_{q,d}−Z_q/d|=O(P^(1−c'))

for some c'>0. The theorem allows tau_j(d)=P^o(1), with c' decreased; no split assumption on d. The hyperbola pm≤P is exact via the free multiple in R_q. Restriction to any fixed subinterval of marked primes is allowed. The cofactor is bounded above by P^h with h=1−v_min. This is the new input to an ordinary weighted sieve, at cofactor level delta, not only to the unmarked prime upper bound.

### 4. Weighted sieve producing Ω(cofactor)≤2

Use z0=.15,w=.36, z=P^z0, y=P^w and eta=3−h/w>0. After lower-sieving the odd cofactor m by odd primes below z, attach the weight

    W(m)=1−eta^(-1) sum_(z≤r<y, r prime,r|m)(1−log(r)/(wL)).

For squarefree m with j≥3 prime factors, the sum over factors below y is at least j−log(m)/(wL)≥3−h/w=eta: all omitted terms are nonpositive. Consequently W(m)≤0 in that case, and always W(m)≤1. The positive weighted count bounds the count with 1≤Ω(m)≤2 from below, after removing m=1 and nonsquarefree m. These removals cost o(P) in log-q-weighted aggregate, even if weights are arbitrarily negative on removed terms (only positive contributions need subtracting). Indeed m=1 gives labels ≤P^.245. If m is not squarefree and has no prime below P^.15 then ell is divisible by a prime square r² with r≥P^.15, so the number of possible ell≤P is O(P^.85). Each ell has at most five marked p and at most three possible q>P^.5001 dividing the positive N−ell; multiplication by O(L) is harmless. Boundary primes exactly z may be included in the sieve by shifting endpoints by one or removed at cost O(P^(1−.15)L); all surviving label prime factors exceed the original u(t), which is strictly below .15 throughout.

The unweighted cofactor lower bound, divided by Z_q*2/L, has main coefficient

    B_- = 2/delta log(delta/z0−1),

because 2<delta/z0<4. The upper estimate for the term marked by r in the subtracted weight uses remaining divisor level delta−log_P r. For r in a fixed narrow exponent cell [b,b+epsilon], apply the upper sieve on its cofactor with cutoff min(z,P^((delta−b−epsilon−small slack)/2)), and level P^(delta−b−epsilon−small slack). The product of divisor r and each upper-sieve divisor is ≤D. Since delta−z0≤.35, the parameter is at most 3 and at least 2, yielding upper coefficient 2/(delta−b−epsilon−small slack). The main density of r is 1/r. All remainders summed over r can be charged to the full divisor bound of §3 with a fixed divisor-multiplicity weight: r divides the combined divisor and each remaining sieve coefficient is bounded by a fixed divisor power. This works even after summing the finite exponent cells; no individual r error is inferred from an aggregate signed estimate. Refine the cells and let the additional slack tend to zero after the uniform asymptotic limit. Thus the normalized upper weighted-prime contribution is at most

    I = integral_(z0)^w 2(1−r/w)/(r(delta−r)) dr
      = (2/delta)log(w/z0)
         +2(1/delta−1/w)log((delta−z0)/(delta−w)).

No zero denominator occurs since delta≥.454>w=.36. The resulting lower main coefficient for actual Ω(m)=1 or 2 is at least

    B(delta,h)=2/delta log(delta/z0−1) − I/(3−h/w).

This coefficient is smallest at the maximal t and the smallest v in each row: the lower term increases with delta (g'(s)>0 for s≤4), the nonnegative integral I decreases with delta, and eta increases as h decreases. The companion certifies the three corner coefficients >.46, >.19, >.15, respectively. This is an explicit Richert-weight lower estimate, not a black-box Greaves threshold. It is conditional on the absolute marked remainder, for which Pouly's theorem is the new essential input.

### 5. Remove marked multiplicities and sum the true incidences

After parity factors and log q weights the coefficient per dyad for the count of labelled pairs (p,m) is at least

    (P/L) w_Q B(delta,h) sum_p 1/p,

where w_Q=sum_(q∼Q,q∤N prime) log q/q=log 2+o(1). Mertens gives sum_p 1/p=log(v_max/v_min)+o(1). Each surviving ell=pm has Ω(ell)=2 or 3 and least factor>P^u(t), so is a term of C_low. Each such ell is counted by at most THREE marks, independently of q. Divide the lower bound by three. Sum full dyads, discarding O(1) boundary cells, with mesh log 2/L. The companion proves the strict lower certificate

    [(.505−.5001)*.46*log(.245/.20)
      +(.510−.505)*.19*log(.245/.20)
      +(.515−.510)*.15*log(.245/.225)]/3 > .00023.

All errors and the exclusions of m=1 and squared factors are uniform in N. This proves (B). The partition y and z here applies to the cofactor only. Using the increased upper cutoffs from Part A as though they were the #115 cutoff would change C and invalidate (B); we keep the original cutoff throughout.

## First unsupported estimate / gaps

Theorem 9.1 of a newly published proposed preprint is not an established independently verified analytic input. In particular its strong centered moment requires audit. The present transfer verifies the parameter interface, absolute remainders, parity, sieve weights and scalar consequences conditional on that input. Part A additionally grants the earlier FA/F research estimates, exactly as #115 did. Part B is not sufficient to establish the full 1.916P correction. No asymptotic formula for primes or Goldbach is inferred from these inequalities, no height exception is removed, no effective global P threshold is claimed. Lean and Lake not executable here; the companion checks constants and finite parity identities only. No paid model API invocation or rerun. Main unmodified.

## Quantitative gain (or quantified obstruction)

From the same C definition, the sufficient target decreases from 1.94P to 1.916P, with bad-family deficit at least .0467P relative to the certified generic benchmark. Separately, a positive uniform lower bound >.00023P is obtained for EXACT two-/three-prime labels on a real arithmetic strip, conditional on one new external input, rather than all rough composites. A simple transfer of Pouly's upper prime bound alone would not provide this exact composite lower bound. The preprint is stronger on this problem than the independent elementary reciprocal moments considered in #119; no priority claim regarding its result is made.

## Next action

Independently audit Pouly Theorem 2.1 (especially centered moment, change of modulus, local denominator contraction) and Theorem 9.1, then test extensions of the weighted cofactor estimate across k≥3 and factorable marked distributions. The first concrete global missing bound is C(N)≥1.916P on all BadFamilies (conditional criterion); the present .00023P strip is far from it.
