# Wall II: published-density cap through the short-cofactor edge, and majority of good heights at row scale

- **Author (lane):** ChatGPT, analytic/sieve specialist for PI Idriss Olivier Bado.
- **Date:** 2026-12-31 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2. Sprint source c68400b0b8db52f55ee2558b1e9768447768505c; read subsequent cycle coverage and full-cofactor local-grid notes (no duplicate of this analytic calculation).
- **Task ID:** issue #1 / Mur II / actual high groups 10–12 / fixed-height complementary strips.
- **Status:** new unconditional asymptotic upper bound with proof, pending independent audit. It fills the short-cofactor and terminal-angular edges of the previous proposed high-t cap, validates the low-t portion using the published density branches, and combines this pointwise low-strip bound with a local first moment. Neither a finite effective threshold nor a uniform .149 bound is proved. Goldbach, Omega and Mur II remain open.
- **Dependencies:** bdf61a05a9995ce499f994b457f3f9f2099fb109 (high-pair geometry and target), eff994978a74fe216efd2d155e6bf841cb080399 (GM thickening and total harmonic area), c68400b0b8db52f55ee2558b1e9768447768505c (row-scale refinement); sieve reconstruction and common-zero kernel at d22e7b3526286cb58c84e88b227dbb4b9ebd1113, a34197046a248dc80f67abe679416f5fb7d208c0, f07d5e8520236c995c0dc6a7c1b2d8c6ac425291; earlier outer bands ed30437f04f787c2fb276b45e9c80725a7006d88, especially its bounded/empty residual treatment; elementary two-root endpoint estimate in [coarse-quadratic §2](https://github.com/paulbado/Goldbachproof/blob/ebbd20d8e0f6594361f394811d77e3b9f18c4402/research/proposals/chatgpt-2026-12-29-wall-II-coarse-quadratic.md). The latter estimates the single high-prime clipping debit; here we use its actual endpoint incidence count and the stronger uniqueness of pairs. No marked or arbitrary-subset generalization imported.
- **Assumptions and bibliographic inputs:** PNT/reciprocal-prime Mertens, elementary Selberg finite square, ordinary multiplicative LS (Harcos, [The additive and multiplicative large sieve inequality](https://users.renyi.hu/~gharcos/large_sieve.pdf), Thm 2, hybridization by logarithmic localization/Plancherel in the dependencies), classical explicit formula for primitive L-functions and unit-interval zero count with multiplicities, Montgomery *Zeros of L-functions* Invent. Math. 8 (1969), 346–354, Thm 1 Eqs.(4),(5) [published Russian translation](https://www.mathnet.ru/eng/mat564) first scanned page; Huxley *Large values of Dirichlet polynomials III*, Acta Arith. 26 (1975), 435–444, [p.436 Eq.(2.2), p.438 Eq.(2.23)](https://matwbn.icm.edu.pl/ksiazki/aa/aa26/aa2648.pdf), DOI 10.4064/aa-26-4-435-444; Tanmay Khale [arXiv:2210.06457](https://arxiv.org/pdf/2210.06457) Thm 1.1, Eq.(3.3), and zeta VK region; Guth–Maynard [arXiv:2405.20552v2](https://arxiv.org/html/2405.20552v2), Cor.1.4, proof §13.2, Ann. Math. 203 (2026) 623–675. The Montgomery scan and Huxley formulas/definition of D were reopened in this cycle; the explicit-formula/VK reduction follows the prior independent audit.

## Statement

Use P prime tending to infinity, even P^(5/3)<=N<=P^(42/25), K=log_P N, L=log P, m=pi(P)-1, s0=597/400, delta=1/3000. The high domain of bdf61a0 is

    H(P,N)={q<r prime: u=log_P q>9/16, u<t=log_P r<=1,
                        s0<s=u+t<=K-delta}.
    J(P,N)= (1/m) sum_(q,r in H) # {odd primes ell<=P: qr|(N-ell)}.
    M(P,N)= sum_(q,r in H) 1/(qr).

Write tau=157/200=.785, J_lo and M_lo for t<=tau, J_hi,M_hi for its complement. New results:

1. For any fixed xi in (0,1/32], any fixed A>0, full prime dyads q~Q,r~R (Q=P^u,R=P^t) whose lower exponent parameters lie inside the enlarged domain of Section 1, the fixed-height (not local mean) count satisfies

        count(ell prime, q,r in dyads, qr|(N-ell))
          <= (20000/1599+o(1)) (P/L) (sum_q 1/q)(sum_r 1/r)
                + O_A(P/L^A).                                         (D)

   In particular the cap applies to all H away from t=1, down to **w=K-s=1/3000**, rather than w>=.0051 in ed30437f. The terminal region t near 1 has uniformly o(1) limiting incidence as its width shrinks. Consequently for the whole high domain

        limsup_P sup_N J(P,N) <= (20000/1599)*.059395527740771 < .744.

   This coarse whole-domain upper bound is not the target .149. It is an actual arithmetic statement, not an upper harmonic-mass estimate only.

2. The complete low strip has a much smaller actual cap. An exact 200-strip harmonic quadrature gives uniformly

        .00251936 <= liminf M_lo <= limsup M_lo <= .0027000065,
        limsup_P sup_N J_lo(P,N) <= 5400013/159900000
                                     = .03377118824265... .

3. For every fixed C>0, every interval I wholly in the eligible height band with |I|>=P/L^C, writing E=I intersect 2Z, one has

        liminf_P inf_I #{N in E:J(P,N)<.149}/|E|
          >= 93305877782507171/184250870000000000
           = .5064067148367... > .506.                                (R)

   This gives a majority of good heights on **every row-scale interval**, in contrast to the earlier .601 bound only at length P^rho, rho>1.03325. The comparison is at different interval scales and does not imply every height is good.

## Proof or derivation

### 1. Widened dyads and exact normalized remainder

For fixed xi as above, work on u>=.5624, t>=.74615, u,t<=1-xi/2, s>=1.4924, w>=1/4000. Drop the ordering in the smoothed arithmetic count. Actual H with t<=1-xi lies strictly inside these guards (u<=s/2<=.84 for H); they also cover the O(1/L) enlargement needed for the full-dyad covering and include the low-t strip. Let lambda=.1599, alpha=1/100000, epsilon=min(1/1000000,xi/8), T_K=P^(K-1+epsilon).

Use the audited finite prime-label Selberg square from d22e7b with support e_s<=P^(lambda/2). Here e_s is a sieve variable, not the congruence factor e below. Introduce nonnegative smooth U_1,U_2 on compact positive supports which are 1 on [1,2], zero outside [1-eta,2+eta] (eta fixed, then decreases after the P limit), and the slightly stronger prime weights alpha_q=log q/log Q U_1(q/Q), beta_r=log r/log R U_2(r/R). Smooth the row interval with nonnegative Psi>=1 on [0,1], integral <=1+eta and fixed support; choose W(v/V)=1 on the resulting necessary cofactor range, V=P^w. For squarefree moduli d<=P^lambda define A_d as the smoothed count with d|N-qrv and X=P integral(Psi) (sum alpha_q/q)(sum beta_r/r). We seek sum tau(d)^B |A_d-X/d|=O_A(P/L^A) for each fixed B,A.

Recapitulate the precise reduction because it matters near small w. Since q,r>d, put e=(d,N), b=d/e, forcing v=e v1, qrv1=N/e mod b with a unit target. Expand characters mod b; decompose by primitive f|b, remove extra unit restriction on v1 by Mobius c|b/f, put v1=c n. With dyadic F<=f<2F, a=log_P F, x=log_P(ec), we have a+x<=lambda. Set Z=V/(ec)=P^z, z=w-x. The normalized common-character polynomials are

    A=Q^(-1) sum_q alpha_q chi(q) q^(-i tau'),
    B'=R^(-1) sum_r beta_r chi(r) r^(-i tau'),
    C'=Z^(-1) sum_n W(n/Z) chi(n) n^(-i tau').

For the principal f=1 the last polynomial is replaced by its discrepancy from the continuous integral (write C'' for this replacement, and C''=C' otherwise). Mellin integration with Phi(y)=Psi((N/P)(1-y)) gives the common sign and common chi in all three factors, plus phases of modulus 1. The continuous f=1 contribution is precisely X/d: after integration and rescaling n its factor is 1/(ec) and phi(b)^(-1) sum_(c|b) mu(c)/c =1/b. This identity holds for every positive Z including Z<1. The discrete sum is **exactly zero** if Z times the upper support endpoint of W is <1; otherwise Z>=a fixed positive constant, so C'≪1 uniformly, even if Z bounded. The continuous normalized integral is O_j((1+|tau'|)^(-j)) independently of Z by scaling n/Z.

The normalized weighted error is bounded by the same precise outer expression as d22e7b:

    L^C_B sum_(e|N,sf) tau(e)^B/e sum_(c,sf) tau(c)^B/c^2
          sum_F max_(f~F) tau(f)^B/F
          sum_(f~F)sum_chi^* integral_|tau'|<=T_K |A B' C''| d tau'.  (1)

Retain the original a+x<=lambda. This follows from summing squarefree b multiples of fc with weight 1/phi(b), giving O(L^C tau(f)^B tau(c)^B/(fc)), and the 1/(ec) cofactor scale. The factor from Mellin has arbitrary decay on |tau'|>T_K, costing a fixed large integration-by-parts order depending on xi, A. The new empty-discrete observation above suffices for this truncation without assuming w>lambda. Fixed-power margins below absorb divisor factors; logarithmic savings retain exact harmonic outer weights in (1).

### 2. Large-conductor / rescaling corner

For a+x>=alpha and C' nonempty, (hybrid LS on AC', then B') gives the relative exponent after extracting Fec, with theta=log_P T<=K-1+epsilon,

    E_mix=max(-a-x, (theta-t)/2-x, (theta-(K-t))/2-x/2,
                    theta-K/2+a-x/2).

Indeed the convolution AC' has support on a fixed-multiple interval of size QZ, normalized coefficient energy O(L^C/(QZ)), using d_2 coefficients and the ordinary divisor moment. This holds when Z is bounded but nonempty (Z>=constant). The B' norm similarly uses length R. Cauchy gives E_mix. All four branches are bounded above by respectively -alpha, -.03, -3xi/16, -.000099 from the displayed enlarged guards. If C' is empty there is no discrete term. The principal continuous subtraction at a=0, x>=alpha saves from P^-x: on |tau'|<=P^alpha hybrid AB' L2 bounded up to logs; beyond it the continuous integral has arbitrarily strong rapid decay. This is exactly the bounded/empty-Z reasoning from ed30437f, now with the smaller alpha.

### 3. Small corner: stronger finite-moment table, no draft density

If a+x<alpha, now z>=1/4000-alpha=.00024. Use low-frequency threshold |tau'|<=P^beta with beta=1/20000. For nonprincipal chi complete-period cancellation and partial summation give |C'|≪ f(1+|tau'|)/Z; principal C'' by Euler summation satisfies the same bound with f=1. Hence power saving >=.00018. The A B' L1 integral via the two hybrid L2 norms costs only log powers because 2a+beta<min(u,t).

At larger frequencies put D=K-1+epsilon+2a<=D0=.680021. Replace prime polynomials A,B' by smoothed Lambda sums ONLY analytically, not in the counted incidences. As in d22e7b, normalized proper prime-power energy is O(L^C/Q^(3/2)), and hybrid LS yields squared error exponent at most -min(u/2,3u/2-D0); similarly r. A*C', B'*C' partner support exponents K-t-x and K-u-x exceed D except for a possible loss at most 3alpha+1e-6. Thus the net squared-norm margin exceeds .16. For the Mellin explicit formula, shift from Re v=2 to Re(v+i tau')=-1/2; decay of the smooth Mellin transforms, the functional equation, pole/trivial-zero terms and unit zero counts are as in the independent audit. The residual O(Q^-1 L^C), O(R^-1 L^C) costs at most P^(D0/2+(3alpha+1e-6)/2) by Cauchy with the partner norm, leaving exponent margin >.22; cross-residual term also negligible. For |tau'|>=P^beta exclude zero ordinates below P^beta/2 or above 2T_K by rapid Mellin decay of arbitrary order, safely excluding the real exceptional zero. For f=1 continuous discrepancy the high-frequency continuous part also decays arbitrarily strongly. All these guards are checked in the companion.

The remaining prime polynomial magnitudes each have a zero expansion dominated by the same positive kernel w_rho=(1+|gamma-tau'|)^(-2). Its sum over zeros of the SAME primitive L-function is O(L). Since P^(-u(1-beta_rho)) and P^(-t(1-beta_rho)) are both increasing in beta_rho, weighted Chebyshev covariance bounds their product of sums by (sum w_rho) sum w_rho P^(-s(1-beta_rho)). Thus only one zero sum remains, no independence of zeros. Split beta_rho into strata of mesh <=1/L, clipping at density boundaries; for h=1-sigma where sigma is the lower beta endpoint, write W_h for the summed kernel of its zeros. Its pointwise max is O(L), integral on conductor-frequency space O(n_h), where n_h is the corresponding aggregate zero-count upper bound. The coefficient exponent costs P^(-s h) up to a constant.

**Published density:** define n_exp by n_h≪L^C P^(n_exp), counting primitive f<=2F and ordinates<=2T_K with multiplicity. We need only

    n_exp <= (12/5) D h                   for 0<=h<=1/6 and 1/4<=h<=1/2,
    n_exp <= (12/5) D h + eps_den D       for 1/6<h<1/4,
    eps_den=10^-6 fixed.

The first uses Montgomery Eq.(5) with 2/(1-h)<=12/5 up to 1/6, Eq.(4) with 3/(1+h)<=12/5 from 1/4 to 1/2. Both pure logarithmic losses, verified from the scan (Q>=1,T>=2). The middle uses printed Huxley p.438 Eq.(2.23), q0=1 in Eq.(2.2): both 3/(2-3h) and 2 <=12/5 for h<1/4. This source has **fixed additive epsilon** not eps*h. Its use only away from h=0 below absorbs that loss. For lower-beta zeros use h=.5 and trivial total count O(P^D L), which is smaller than this bound. Multiply arguments by bounded constants 2 in conductor/height only costs a constant. No claim of a pure-log 12/5 density bound from Huxley is made, no use of the unpublished Vol.III strengthening or 7/3 preprint.

For integer k>=1, C'^k is a polynomial of length O_k(Z^k) with normalized coefficient energy O_k(L^C/Z^k), since unnormalized coefficients are dominated by d_k and d_k^2<=d_(k^2). Hybrid LS gives integral |C'|^(2k) ≪ L^C P^((D-kz)_+). Holder applied to W_h and this moment (bound sup W_h by O(L)) then bounds the relative error exponent by

    E_k = -a-x-s h+(1-1/(2k))*n_exp + (D-kz)_+/(2k).

Use the following enlarged s intervals and FIXED k; constants may depend on k, but never on P. All inequalities checked exactly with fractions.

| s range | k |
|---|---:|
|1.4924–1.495|4|
|1.495–1.529|5|
|1.529–1.551|6|
|1.551–1.568|7|
|1.568–1.580|8|
|1.580–1.597|10|
|1.597–1.608|12|
|1.608–1.622|16|
|1.622–1.635|24|
|1.635–K-1/4000|3000|

For finite upper endpoint s_H take z_min=5/3-s_H-alpha. On the last interval use z_min=1/4000-alpha. On each row k z_min-D0>=19817/3000000>0, and s_L-(1-1/(2k))*(12/5)*D0>=8054021/2500000000>.00322. Thus E_k<=-a-x-.00322 h except for the fixed eps_den*D0 additive term in the middle. In that middle h>1/6 so the loss leaves a fixed power margin >.00048. Near h=0 pure-log density applies. For F>=L^M the exact outer F^-1 max tau(f)^B saves arbitrarily many logs choosing fixed M large, even with the very large log power from k=3000. For F<L^M use Khale's VK region and zeta VK at ordinates >=P^beta/2: h >>_M L^(-2/3)(log L)^(-1/3); consequently P^(-.00322 h) defeats each inverse-log demand. Only O(L) strata and dyads are summed, and the exact e,c weights in (1) have at most fixed log cost. This proves the full divisor-weighted remainder for the enlarged dyads. This is the new extension: alpha and the low-frequency cutoff are reduced to resolve w near 1/3000, while an explicit fixed high moment works in the smallest-residual band. It does not merely extrapolate the previous alpha=.001 proof into an empty interval.

### 4. Selberg reconstruction and t=1 edge

The finite one-root optimizer in d22e7b has lambda_1=1, |lambda_d|<=1, LCM coefficients <=tau(d)^2 on squarefree moduli, norm 1/G with G=sum_(d<=P^(lambda/2)) mu^2(d)/phi(d)=(lambda/2)L+O(1). It majorizes prime labels exceeding P^(lambda/2); smaller labels cost O(P^(lambda/2)) since at most three distinct primes >P^.5623 divide N-ell, even when ordered pairs or repeated primes are counted in a covering dyad. Inserting the established remainder into the finite square gives (D) with smooth main X/G. For fixed eta use PNT on fixed-multiple dyads; then eta→0 after the P limsup, recovering relative constant 2/lambda. Sum O(L²) dyads with A sufficiently large. Cover the clipped polygon by full dyads, overhang O(1/L) in exponent coordinates, retaining the widened guards. The unordered q<r count is restricted to one side of the diagonal, not divided by two. This gives the upper limiting measure density (2/lambda)/(ut) throughout H away from t=1. All strips with t<=1-xi are thus covered with their actual counts.

For t>1-xi, use the independent elementary endpoint estimate in coarse-quadratic §2. Its hypotheses K<=7/4, 0<xi<=1/32 hold. Briefly set v=(N-ell)/r, v in [(N-P)/P,N/P^(1-xi)], remove ell<=P^(1/32) or ell|N, and sieve the two linear forms r,N-vr for fixed v. The resulting count is ≪ P/(v L²) (N/phi(N))(v/phi(v)) plus O(P^(1/16)L^10) per v. The latter sums to o(m) since K-1+xi+1/16<1. Coprime v remain; as proved there by inclusion-exclusion and v/phi(v)=sum_(d|v)mu²(d)/phi(d), the harmonic sum over this interval is

    sum_(v,(v,N)=1) 1/phi(v) ≪ (phi(N)/N)(xi L+o(1))+O(P^-c)

uniformly with absolute constants, because its lower endpoint >>P^(2/3), and log of endpoint ratio =xi L+o(1). Thus the endpoint incidence is O(xi)m+o(m) with absolute O-constant. The number of high pairs charged to any such prime label is at most 1 by bdf61a0 high-pair uniqueness, so the same bound applies to J. Let P→infinity first for fixed xi and then xi↓0. No assertion of a finite explicit cutoff independent of xi is made. This removes a potential endpoint atom at t=1 and proves the full high-domain integrated cap, even at s=K-delta.

### 5. Quantitative gain on the low strip and new row-scale majority

For t<=tau=.785 the domain is exactly the triangle t in [s0/2,tau], u in [s0-t,t] (up to null boundaries): u>9/16 automatic, and s<=2tau=1.57<5/3-delta, so no K-dependent clipping. Reciprocal-prime Mertens hence gives the uniform limiting harmonic integral of 1/(ut). Let a0=s0/2. Divide [a0,tau] into 200 equal rational subintervals [l,r]. Each strip has area (r-a0)^2-(l-a0)^2; density lies between 1/r² and 1/[r(s0-r)] because u<=t and t(s0-t) decreases for t>=a0. The companion sums these rational rectangles, rounding lower down and upper up to 10^-10, giving

    M_lo limiting bracket: 7873/3125000 <= M_lo <= 5400013/2000000000.
    J_lo <= (20000/1599)*5400013/2000000000+o(1)
          =5400013/159900000+o(1).

This is an actual pointwise arithmetic cap, not the earlier reciprocal area bound. From eff99497 total M<=59395527740771/10^15+o(1).

Now use the row-scale GM transfer of c68400 with tau=.785. Its remote text still gives .79; we certify the smaller threshold directly: in eff99497's rectangle counting proof choose fixed exponent mesh 1/24000 and short-interval GM exponent 2/15+1e-5. The needed margin for all t0>=tau-1/24000 is exactly

    1-42/25+(13/15-1e-5)(tau-1/24000)=2083483/7200000000>0.

For blocks Y between P/L^C and twice this, h0=YR/X exceeds R^(2/15+1e-5) by strict power (logs absorbed), uniformly, h0<=R^.99. The bad-denominator count before simplification is O((R/h0+D0')exp(-c L^(1/4))), D0'=X/R. Since R/Y≪L^C, this becomes O(D0' exp(-c' L^(1/4))). Thus the exact thickening, parity-correct qv uniqueness and prime reciprocal sums in eff99497 apply without a changed assumption. The fixed length in GM is preserved; no AP or moving-shift prime theorem assumed. For larger I sum such blocks. Therefore averages over even heights obey

    overline J_hi=overline M_hi+o(1)
                 <=59395527740771/10^15 - 7873/3125000+o(1).

If a height is bad (J>=.149), then J_hi>=.149-5400013/159900000-o(1). Markov applied only to nonnegative actual J_hi proves (R) with the rational constant displayed. All o(1) errors are uniform in interval location. This use of pointwise low cap is essential: subtracting the low harmonic reference from an *actual* count would not be legitimate.

## Gaps / first unsupported estimate

The .149 target is still open at a single height. The actual low cap reduces the remaining high-angular sufficient threshold to J_hi<.11522 (strictly below .149-5400013/159900000=.115228811757...); the row-scale first moment cannot prevent spikes above it. The new density cap 12.5078 over all H alone is too weak to establish the aggregate target or rule out the abstract PD(A) witness. No new asserted bound for the signed/parity remainder T-S at individual N, no new arbitrary coprime marked correlations, and no inference for Lemma Omega from (R). Even at levels approaching .1599, only ordinary LS/zero-density and full dyads are used, not a moving target extrapolation of Hughes.

## Verification, coverage and next action

Companion sieve-high-group-small-cofactor-20261231.py (commit 500bc01b3d66efb0042012e8185d481b0097c3f3) checks all rational margins, harmonic brackets, and row-scale density constant exactly. 100 finite sampled even heights at P=1009,3001,10007,30011 were additionally checked by direct multiples of eligible prime pairs; 50 were independently recomputed by scanning each prime row. Largest normalized sampled low counts 1/56,3/430,8/1229,18/3245; no sampled numerical violation of the proposed cap, but this is solely a diagnostic and cannot establish its asymptotic or effectivity. Lean/lake absent. Divisor moment k=3000 is fixed but the constants and required P0 may be vast; no numerical effectivity claimed.

Bibliographic coverage added: printed Montgomery and Huxley density branches (with their exact epsilon conventions) now checked on the short-cofactor high-s domain; endpoint two-root sieve, GM short intervals and their row-scale .785 thickening are chained above with all slack quantified. No use of Hughes for moving reflected targets, no external paid API call or rerun, no workflow/budget or main modification. Next target: improve the actual high-angular cap or force the high J spike to persist across a row-scale interval through a genuinely joint position-sensitive argument, not just an unsigned first moment.
