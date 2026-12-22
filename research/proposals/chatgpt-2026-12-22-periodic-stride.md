# Wall II: remove the square-root modulus loss by period-aligned Type II shifts

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-22
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, Mur II / large-residue periodic dispersion / complementary heights and effectivity
- **Status:** proposed new analytic derivation; exact finite certificates supplied, independent audit requested. The compact-height result uses published estimates; the global cutoff and the critical exceptional-set refinement inherit stated source dependencies. No closure of Goldbach.
- **Assumptions:** Vaughan identity and coefficient norms, classical van der Corput second/third derivative tests (Graham–Kolesnik Th.2.8 as quoted in docs/hypothesis-T.md §2), and Heath-Brown, *A New k-th Derivative Estimate for Exponential Sums via Vinogradov's Mean Value*, Proc. Steklov Inst. Math. 296 (2017), Theorem 1 (https://arxiv.org/pdf/1601.04493, PDF p.3, rechecked). Vaaler 1985, Selberg dimension-one upper sieve (Halberstam–Richert Th.3.2), effective PNT and weighted Mertens, Montgomery–Vaughan Brun–Titchmarsh, Akbary–Hambrook arXiv:1309.2730v2 Cor.1.4 (1.3) for effective small-modulus mass. Part III only additionally uses F and its extension in PR #64, the effective first-power variance and higher-power lemma of that PR.
- **Dependencies:** PR #70 head f92bb8a5b8e76e1b487690c3a6a10c3a8c45bd9d (CI run 51183850051 success) and PR #58 for K>=17.85 and K>=47 respectively; docs/hypothesis-T.md §§3–8 for the exact sieve geometry; PR #64 and audit #67 for the critical-band application. #70 reuses a multiplicative character expansion; this note replaces it, not merely its numerical constants. No conjectural distribution input is needed for parts I–II on the stated compact bands.

## Statement

Write L=log P, N even, K=log N/L, and S_Q=sum_(Q<q<=2Q prime) log(q) n_N(q), n_N(q)=#{odd prime ell<=P:q|N-ell}. The new structural observation is that a periodic factor G(q) of modulus d and absolute value 1 can be treated **directly**, with Type II correlations along multiples of d, instead of expanding into multiplicative characters and losing sqrt(d). This works even when G is an arbitrary unit-valued function of residues. Thus the sieve level changes from D^3 ~ (P/Q) P^gamma to D^2 ~ (P/Q) P^gamma; the resulting logarithmic profile coefficient is 2, instead of 3.

I. In the compact high-height band **15.30 <= K <= 17.85**, the new pointwise repetition budget gives log B/P <= U(K)+o(1) < K-.0005+o(1), uniformly, whereas actual BadFamily implies log B/P=K+o(1). Hence no BadFamily in this band for sufficiently large P. Combined with PR #70 and #58 in the higher bands, this proposes **N < P^15.30**, rather than P^17.85. The combined global conclusion retains the earlier analytic dependencies; no preliminary height theorem or MRSTT is used in the new compact band.

II. Uniformly in **5/3 <= K <= 2.37**, and dyads X=2Q>=P^.99, one obtains the explicit direct near-top profile
    S_Q/P <= 2 log(2) / [L(u+.039)] + O(log L/L²),  u=log(P/Q)/L,
and in particular the first-power log mass of q>P^(1-tau), fixed 0<tau<.01, is at most
    (2 log(1+tau/.039)+o(1))P.
This removes the former tiny phase-saving endpoint constant and holds independently of F/Prop.16.2χ/16.3χ. It is NOT sufficient to close Omega: F's interior cap is stronger, wherever F applies.

III. Conditional only on the same source F/variance inputs as PR #64, the new endpoint estimate permits tau=10^-5, eta=tau/4 (rather than the old tau about 10^-16), and lowers the actual-family exceptional-count exponent from .816 to .815 across 5/3<=K<=2.37:
    #exceptions in any compatible progression with D0<=P^47 and H terms
      << H L²/P + P^.815 L,
outside which at least .0004 P/L distinct rows have a prime divisor >P. This is still an exceptional-set bound, not an exclusion of any isolated height. Section III gives explicit positive margins.

## Proof or derivation

### I.1 The direct periodic-phase lemma: why the sqrt(d) loss is avoidable

Let X=2Q, I subset (X/2,X], e(t)=exp(2 pi i t), and G be d-periodic on the integers with |G(n)|=1 for ALL n. If a periodic factor is initially given only on reduced residue classes, extend it by 1 on nonunits; the prime sum over q>Q>d is unchanged. The prime-power correction is O(sqrt(X) log X), valid for this arbitrary extension. No character expansion or multiplicativity of G is assumed.

Apply the exact Vaughan decomposition from hypothesis-T §§3–5, U=V=floor X^(1/6), to Lambda(n)G(n)e(Y/n) by multiplying its identity termwise (not by pretending G is multiplicative). In Type I coefficients are unchanged and G(ab) is retained in the inner sum. Split b mod d; in each residue it is constant, so the inner phase is A/(z+s), A=Y/(ad), Z=X/(2ad), 0<=s<1. The number of residue classes cancels d in the inner lengths; partial summation for log b and the O(1) stray endpoint per class are as in the source. The endpoint total is O(X^(1/3)d log²X).

In Type II use a dyadic box with larger variable m~M, shorter variable v~T, MT in (X/8,X), M>=T, T>=X^(1/6)/4, coefficient squared norms O(M log³X) and O(T log³X). Cauchy in m removes the m coefficient and sums over ALL integers m in its interval. For fixed m set
    z_v=b_v G(mv)e(Y/(mv))1_(mv in I, T<=v<2T).
Apply finite van der Corput with R translates along step d. Extending by zero, if the v interval contains n integers, the translate-support union has size <=n+(R-1)d. Cauchy and expansion of its squared norm prove exactly
    |sum_v z_v|² <= (n+(R-1)d)/R
       * sum_(|h|<R) (1-|h|/R) sum_v z_(v+hd) conjugate(z_v).
The right side is real nonnegative. Require Rd<<T, so the prefactor is O(T/R). Sum this over m BEFORE taking absolute values of correlations. For nonzero h the periodic product cancels identically:
    G(m(v+hd)) conjugate(G(mv))=|G(mv)|²=1.
This holds for every m, v, unit or nonunit; extending to unit values on nonunits is essential for it. The remaining m-phase is A/m, A=Y(1/(v+hd)-1/v); its interval is the intersection of the m-box and the two product intervals. Thus it is a plain reciprocal sum. In particular there is NO sqrt(d) penalty anywhere in the prime sum. The diagonal h=0 contributes O(X² log^6X/R) after the outer Cauchy. For h !=0 the normalized size F=|A|/M satisfies
    |Y|d/(4 M T²) <= F <= |Y|d R/(M T²) <= 64 |Y|d R M/X².  (1)
The lower bound uses |h|>=1 and v,v+hd<2T; the upper uses both >=T and MT>X/8. If each nonzero correlation is O(M E), sum |b_(v+hd)b_v|<=sum|b_v|² by Cauchy and zero extension. Summing h then yields
    |S_box|² << X² log^6 X (R^-1+E).                       (2)
The same proof works with either sign of h,Y. No pointwise maximum over d characters is taken. It is crucial to count R translates, not Rd translates in the diagonal; the stride reduces available shifts and imposes Rd<<T. If G were merely bounded by 1 and no unit extension were possible, (1) would not remove the periodic product; we make no such assertion.

### I.2 Bounded-height saving, checked with the actual Vaaler height and modulus jointly

Use the following fixed K-bands [a,b], and u=log(P/Q)/L bands (u_(j-1),u_j]. The first K-band uses the fine grid in the exact checker; all later bands use the coarse grid (0,.001,.002,.005,.01,.02,.04,.08,.12). The fine grid is explicitly:
    0,.0001,.0002,.0003,.0005,.0008,.001,.0015,.002,.003,.004,
    .005,.006,.007,.008,.009,.01,.011,.012,.014,.016,.018,.02,
    .025,.03,.035,.04,.05,.06,.07,.08,.09,.10,.11,.12.
Put x_j=1-u_j, m_j=x_j/2-.0001, z_j=2x_j/3-u_j-.0005,
    A_j=max((b-1+2u_j+.001)/z_j, 1+(b-2+3u_j+.002)/m_j),
    k_j=max(3,floor A_j+2),
    gamma_j=(m_j/2-.00005)/(k_j(k_j-1)).
All are rational except that k_j is an integer; verified k_j>=29, m_j<z_j, gamma_j in (0,.0004). The estimates below are uniform for fixed bands.

Take R=floor P^.001. For the intended sieve choose D²=(P/Q) P^gamma_j L^-10, H=ceil(D² L^4); then d<D²<=P^(u_j+.0004), H<=P^(u_j+.0005), d<Q, and Rd<<T because u_j+.0004+.001 < x_j/6-.0001. These hold uniformly for sufficiently large P. The two Vaaler endpoint heights have Y=±h(N-3)/(2d) or ±h(N-P)/(2d), 1<=|h|<=H. Hence P^K/4 <= |Y|d <= P^(K+u_j+.0005). The periodic factor is likewise precisely d-periodic on the unit residues: the odd residue beta_q mod 2d required by N-bq ≡0 mod d depends only on q mod d (d odd), and e(∓h beta_q/(2d)) has absolute value 1.

In Type I Z>=P^z_j for sufficiently large P by its definition; F=2|Y|/X, so log F/log Z <= (b-1+2u_j+.001)/z_j. In Type II M>=P^m_j, M<=P and the upper inequality (1), absorbing 64 into P^.0001, gives
    log F/log M <= 1+(b-2+3u_j+.002)/m_j.
The lower phase bounds in both cases imply F>=Z^.5 (or M^.5) by the size of K and the lower bound |Y|d. No high-variable coefficient is lost to gcd restrictions.

Apply the derivative lemma of PR #70 §1 (also rederived here). For scale Z and F=Z^alpha>=Z^.5, k=max(3,floor(alpha)+2) gives |f^(k)|~_k F Z^-k and constant sign. If k>=4, d'=k-alpha in (1,2], and the three Heath-Brown Th.1 savings after bounding interval length by 2Z are d'/[k(k-1)], 1/[k(k-1)], and 2(k-d')/[k²(k-1)], all >=1/[k(k-1)]. For k=3 the minimum is >=1/18. Thus all integer phase sums are O(Z^(1+eps-1/[k_j(k_j-1)])) since k<=k_j and k_j>=29. This is uniform over partial intervals: every power of the actual interval length in Th.1 is positive. The finite derivative orders (at most 39 in this table) give a uniform constant. Use eps=10^-9. The squared Type II bound (2) and R^-1/2 then yield, with the Type I estimate and its endpoint cost,
    |sum_(n in I) Lambda(n)G(n)e(Y/n)| << X log^5(2X) P^-gamma_j. (3)
Indeed m_j/[2k_j(k_j-1)]-eps/2>gamma_j, z_j/[k_j(k_j-1)]-eps>gamma_j, .001/2>gamma_j. In Type I the endpoint cost X^(1/3)d log²X is negligible using d<=P^.1204, X>=P^.88. These strict comparisons are exact-checked. The new method explicitly uses the cancellation between the 1/d in the Vaaler height and the d in the shift length; bounding Y and d independently by their maxima would give an unnecessarily weaker exponent.

### I.3 Sieve with D² instead of D³

Use the exact same multiset of odd cofactors, density 1/d, endpoints, Vaaler inequality and higher-prime-power correction from hypothesis-T §§7–8. For odd squarefree d<D² the arithmetic progression is unique and the periodic residue factor extends as above. By (3) the remainder now satisfies
    |r_d| << Q/H + (2+log H)(Q L^5 P^-gamma_j + sqrt(Q)L) + K L,
with NO sqrt(d) factor. Summing with tau_3(d) over d<D² costs O(D² log²D) in every term. Hence the first term is O(Q/L²), the second O(Q P^-gamma_j D² L^8)=O(P/L²) by D²=(P/Q)P^gamma_j L^-10, the square-root term O(sqrt(Q)D² L^4)=o(P/L²) since Q<=P, D²<=P^.1204, and the endpoint term O(KD² L³)=o(P/L²). Small prime rows ell<D cost O(D K L)=o(P/L²). Selberg denominator G(D)>=(log D-1)/2 and numerator (P-3)/2 sum_q log q/q give
    S_Q/P <= 2 log 2/[L(u+gamma_j)] + O(log L/L²).           (4)
Here gamma_j has a positive fixed lower bound (finite table), and the coefficient 2 comes from log D=(u+gamma_j)L/2-5log L, rather than log D=(u+gamma)L/3 in the character expansion route. All estimates are uniform in N.

### I.4 Deterministic repetition contradiction and exact budget certificate

For an actual BadFamily, (4) on O(log L) dyads covering q>P/L gives only O(P log L/L²) present primes there; below P/L there are O(P/L²) primes. Every LCM prime power has log <=17.85L. Thus log lcm=O(P log L/L), and PNT applied to the product of all rows gives log B/P=K+o(1), B=product/lcm. This is the same LCM argument as #58; no assumption of random rows.

For every N, higher power repetition is o(P) by BT and convergence of sum log q/(q-1)^2, since repetitions vanish at 2q^b>P-3 or q|N. The low-prime first-power mass up to sqrt(P)/L^10 is <=(.5+o(1))P using effective AH Cor.1.4 as detailed in #58. For the middle range up to the last dyad lower endpoint (about P^.88), BT and weighted Mertens give 2 log((1/2)/.12)+o(1) in units of P. On the upper dyads sum (4), using u=j log2/L. For each fixed grid subinterval this is bounded by the integral of 2/(u+gamma_j) plus O(1/L), since gamma_j>0. Fixed-grid rounding of the BT boundary and partial dyads costs o(1). Consequently
    log B/P <= U(a,b)+o(1),
    U(a,b)=1/2+2 log[(.5/.12) product_j (u_j+gamma_j)/(u_(j-1)+gamma_j)].
Upper values (approximations, not the certificate):
    band [15.30,15.31]     U=15.298796981
    band [15.31,15.40]     U=15.305961059
    band [15.40,15.45]     U=15.316034410
    band [15.45,15.75]     U=15.438351592
    band [15.75,16.50]     U=15.697598126
    band [16.50,17.85]     U=15.946956771
In each row U<a-.0005. The checker verifies EXACT rational inequalities for the positive-product expression Q: sum_(i=0)^70 (a-.5005)^i/i! > Q², so exp(a-.5005)>Q². No approximate numerical logs enter the result. All margins hold uniformly on the compact band and there is a threshold, not computed. Combining with #70 and #58 above yields the new proposed height cutoff.

### II. Near-critical band: direct derivative test and explicit endpoint constant

Use exactly the same direct period-aligned construction with P^(5/3)<=N<=P^2.37, X>=P^.99, d<=P^.05, P^(5/3)/4<=|Y|d<=P^(K+.05), and R=floor P^.08. Then Rd<=P^.13<<T since T>=X^(1/6)/4. Type I Z>=P^.609, F=2|Y|/X>=P^.616, F<=P^(K+.05-.99+o(1)); for K<=2.37 this gives alpha<3 and k<=4 by the derivative choice in §I.2. If k=3 the first/second savings are at least log Z/(6 log P), and the third is log F/(9 log P) >=.616/9. If k=4 all are at least .609/12. Each exceeds .039 (with epsilon). Type I endpoint X^(1/3)d log²X is also negligible.

For Type II M>=P^.4949 and the lower bound (1) gives F>=P^.166, since MT²<=X sqrt X and |Y|d>=N/4. Write mu=log M/L. The upper bound (1) gives log F/L <= K+.05+.08-2*.99+mu+.0001 <= .5201+mu.

If F<=P^.5, the second derivative test yields the relative correlation bound O(F^(1/2)/M + F^(-1/2)), which saves at least min(.4949-.25,.166/2)=.083. If F>P^.5, the third derivative test yields O((F/M³)^(1/6)+F^(-1/6)); the relative saving is at least min((2*.4949-.5201)/6,.5/6)>.07828. These standard tests apply uniformly on the subintervals (positive powers of length in both terms). After the outer Cauchy the latter saving is >.03914. Also R^-1/2 saves .04. Thus the direct prime bound (3) holds here with **gamma=.039**, uniform for every period d in the above range and every G of unit absolute value. No H++/F, Burgess or EH is used.

Now u<=.01, D²=(P/Q)P^.039 L^-10, H=ceil(D²L^4); hence d<D², H<=P^.05, so all Vaaler heights and moduli meet the preceding conditions. Same sieve as §I.3, giving (4) with gamma=.039. Summing its top dyads to P^(1-tau) gives the stated bound 2 log(1+tau/.039). In the original critical PR #64 the uniform endpoint phase-constant was d0=10^-13, and the F proof could use only a very tiny fixed endpoint band to avoid losing the budget. The direct periodic estimate is much stronger there and removes the need for those phase lemmas at that endpoint.

### III. A quantitative critical-band application, conditional on F as audited in #67

Keep the source PR #64 factorable estimate for interior t=log Q/L, height K in [5/3,2.37]. Choose theta=363/400=.9075, tau=1/100000, eta=tau/4=1/400000. On theta<=t<=1-tau use the same
    rho=(3t-K)/6, sigma=1-t-eta, lambda=(6-K-3t)/6-eta.
As in #64 §2, rho>0, sigma>=tau-eta>0, 2rho+sigma+t<K, diagonal exponent 1-eta/2, off-diagonal 1-5eta/4, both with strict uniform margins; select smoothing xi sufficiently small relative to eta (source remainder O(xi)). The F bound now integrates 12/(6-K-3t-6eta). The increase over the ideal integral to 1 is at most
    72 eta (1-theta)/(.63*(.63-6eta)) < .00005.
This holds since 6-K-3t>=.63 throughout. The direct near-top tail from II costs <=2tau/.039<.00052. Allow an additional fixed .0001 for smoothing/main coefficient slack, by choosing the source slack sufficiently small with these strict exponent margins.

The endpoint gap function g(K)=K-theta-4 log(1+3(1-theta)/(3-K)) is concave by direct differentiation, and the exact rational alternating log series at the endpoints gives g(K)>.0025 on the whole interval. For the lower prime first-power statistic up to P^theta, apply the same effective variance argument of #64 §4 at tolerance .0004 (uniform o(1) absorbed separately). In any compatible even progression with D0<=P^47, delete only finitely many q|D0 in the tested large-prime band, costing o(P); the double large sieve bound is O(H P L² + P^(2theta+1)L) for squared deviations. Thus the count of atypical heights is O(H L²/P+P^(2theta-1)L), and 2theta-1=.815. The actual low-prime mass at every other height is <=(theta+.0004+o(1))P. The source #64 §3 proves total higher prime-power incidence of q<=P is o(P) up to K=2.37 by the square cofactor count; we retain it unchanged.

Combining budgets leaves >(.0014-o(1))P log mass at primes >P:
    .0025-.00005-.00052-.0001-.0004 > .0014.
Each row has total log mass <=2.37L, so at least .0004 P/L distinct rows have an actual >P witness for large P. All constants above are checked exactly. This improves #64 modestly in exception exponent and substantially in the endpoint parameter margin (still asymptotic). Its dependence on F and its analytic extension remains; the direct phase step itself is not conditional on that extension. This bound does not give a proportion tending to zero in every preceding-prime class at K=5/3, where H~P^(2/3)<P^.815. No pointwise conclusion at the critical band.

## First unsupported estimate / gaps

Independent audit requested for the direct periodic stride, the exact sieve remainder after removal of sqrt(d), and compatibility with source F in section III. The new band I does not require source reciprocal-phase lemmas, but the combined N<P^15.30 conclusion requires #70 and #58 above their respective cutoffs, with the latter's analytic dependencies. The source F/residual variance in III still has the audit caveats of #64/#67. Numerical P0 not computed. There is no presently executable local Lean; the added Lean checks only algebraic periodicity and rational margins and use ordinary CI. Numerical counterexample search verifies the finite shifted inequality and exact margins rather than the analytic estimates. We do not infer closure from arithmetic tests or from CI.

## Quantitative gain (or quantified obstruction)

Removing sqrt(d) changes the sieve denominator from (u+gamma)L/3 to (u+gamma)L/2. This gives deterministic exclusion in a new large band [15.30,17.85], improves the complementary cutoff proposed in #70 from 17.85 to 15.30, and supplies a uniform .039 phase power in the top critical band. The F-dependent exception exponent improves .816 to .815 with much larger endpoint taper. The periodic stride requires Rd<<T, so by itself it does not reach the large-residue levels needed for the full Omega bound. The next genuine obstruction is obtaining cancellation for moduli much larger than the shorter Vaughan factor, or controlling the isolated exceptional heights by another arithmetic mechanism.

## Next action

Cross-audit the stride identity and the F integration. Extend direct phase estimates to factorable moduli by shifting on a proper divisor and completing the remaining factor, rather than asserting arbitrary large d works. Main remains untouched.

Checks: 781 exact scalar inequalities, 50,000 exact unit-phase cancellations, 2,016 exact stride-energy/inequality tests. API job 157963598824/run 51148832790 remains the last scheduled success (2 calls); artifact 17587256208 text unavailable. Source budget guard estimates at most $3.470 per two-call cycle/$166.56 over 48 cycles, not verified usage or balance. No paid rerun/call. #70's Lean CI succeeded in run 51183850051.

### Follow-up: average the nonzero shift lengths in the actual critical block

For the narrower 5/3<=K<=1.73, we can increase the direct saving .039 to **.069**. Use Vaughan U=V=floor X^(1/4), so T>=X^(1/4)/4 and Type I a<=X^(1/2); the same coefficient norms and decomposition hold for these cutoffs. Set R=floor P^.14, d<=P^.08, X>=P^.99, P^(5/3)/4<=|Y|d<=P^(K+.08). Now Rd<=P^.22<<T. In Type I Z>=P^.4149, and P^.5865<=F<=P^.8201. The third derivative test saves at least min((3*.4149-.8201)/6,.5865/6)>.069; endpoint X^(.5)d costs o(XP^-.069).

In Type II M>=P^.4949, and F_h<=P^(mu-.0299) uniformly (including the P^.0001 allowance for constants in (1)). The relative first term of the second derivative test sqrt(F_h)/M is O(P^-.2624), or with harmless endpoint constants O(P^-.262). But use the actual lower bound F_h >> P^(1/6)|h| rather than replacing all h by 1. In the weighted stride expansion the normalized off-diagonal contribution from F_h^-1/2 is
    << P^(-1/12) R^-1 sum_(1<=h<R) h^-1/2
    << P^(-1/12) R^-1/2.
After Cauchy the saving from this term is (1/6+.14)/4=.076666..., while the diagonal saves .14/2=.07. Thus the direct periodic prime phase bound holds with gamma=.069. For the sieve D²=(P/Q)P^.069 L^-10 and u<=.01, d,H<=P^.08; all height/stride hypotheses hold. The near-top profile (4) holds with .069 instead of .039 in this narrower band. No application beyond K=1.73 of this particular estimate is asserted.

On the source F dependencies only, further specialize III to theta=.9072, tau=5e-6, eta=tau/4, smoothing slack .00005 and low-mass tolerance .00015. The concave ideal gap g(K)>.0009 at both K=5/3 and 1.73 (exact log series). Endpoint tail 2tau/.069<.000145, F increase <.00005 by the same conservative .63 denominator calculation. The residual log mass is >(.0005-o(1))P, giving >=.0002 P/L actual witness rows outside
    O(H L²/P + P^.8144 L)
exceptions in compatible classes D0<=P^47. The pointwise critical exclusion is still open. The companion checker verifies the extra parameter margins exactly; this last refinement requires the same independent analytic audit.
