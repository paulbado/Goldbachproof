# Wall II / one-sided 174-factor cutoff and integrated joint rough-count debit

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, PR #138.
- **Date:** 2026-12-28 UTC.
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a; research source 8c304c68a49b9aa9a31bf7e279a3cc8d45739b81. [Exact certificate](../scripts/chatgpt_primo_signed_cutoff.py).
- **Task ID:** issue #1 / Wall II / 3p+3 / prime-conditioned central score.
- **Status:** proposal, quantitative improvement conditional on the inherited local-moment and switched-product distribution proofs. The layer-cake calculation and rational inequalities are independent of those proofs; there is also a precise obstruction to deduction from the limiting scalar/rough-count envelopes alone. No claim of a closed arithmetic case, priority, explicit starting height or Lean verification.
- **Assumptions:** classical PNT/Mertens; maximal Bombieri–Vinogradov and maximal bilinear large sieve as in [Sedunova, Theorem 1.1 and Lemma 1.8](https://www.numdam.org/item/10.5802/jtnb.1098.pdf); [Bordignon–Johnston–Starichkova, explicit linear sieve v6, Theorem 6, (3)–(11), Table 1](https://arxiv.org/html/2207.09452v6#S2); [Wakid, signed composite correlations, §5.1](https://hexagonmath.org/pdf/2612.07344v1) for the full signed simplex benchmark, with the normalization explained in CC §5. For the scope of the parity obstruction see [Granville, Sieving intervals and Siegel zeros, §1.2](https://dms.umontreal.ca/~andrew/PDF/SievingSiegel.pdf). No RH, GRH or EH.
- **Dependencies:** [CC, revised central compact cutoff](chatgpt-2026-12-28-primo-radius-central-compact-cutoff.md), §§1,3–5; [RT, rough two-three](chatgpt-2026-12-28-primo-radius-rough-two-three.md), §§1–3,5. CC inherits [FD](chatgpt-2026-12-27-wall-II-first-difference-and-first-prime.md), (4),(5) and §3. This note replaces CC's two-prime upper envelope by RT's weaker-cost one-prime switched-product upper sieve and uses the positive tail only. It replaces RT (7) by an integrated family of roughness constraints. The new estimates do not use the recent Pouly/MR/MR* conditional arguments of PRs #121/#122.

## Statement

Retain CC/RT notation, in particular fixed smooth nonnegative nonzero w of compact support in (0.21,0.24), N even, L=log N, c=integral w, a_i=w(i/N) log i for primes i, n=N-i, M=c N S(N) and G=sum over i,n prime of a_i log n. For squarefree n let x=(log q_1/log n,...,log q_k/log n) be sorted ascending; f_k(x)=F(n)/log n as in CC. Let the measure mu_(N,k) assign to each such row mass a_i log n/M at x. Thus mu_(N,1) has total mass P=G/M (x_1=1), exactly. For k>=2 write

    dnu_k = dx_1...dx_(k-1)/(x_1 ... x_k)
    I_k(E) = integral_E |f_k| dnu_k
    J_k(E) = integral_E |f_k| dnu_k / x_k
    b_k = integral f_k dnu_k.

Retain only k even, 2<=k<=174, x_1>=eta=10^(-76); B_(N,k)=integral_retained f_k dmu_(N,k), B_N=sum B_(N,k). On omitted squarefree composite rows of even length, let R_N^+ be the sum of the positive part of a_i F(n), divided by M (not an absolute sum).

**One-sided cutoff.** We obtain

    limsup R_N^+ < 0.006751,
    G/(2M) >= 1 - B_N - 0.006751 + o(1).                              (1)

Hence along any empty-window sequence liminf B_N>=0.993249. For every sufficiently large empty window at least one of the 87 retained lengths satisfies

    B_(N,k) - b_k > 0.00566.                                            (2)

The stronger two-sided absolute-tail claim at 174 is NOT made here. The former 210-factor cutoff bounds both signs. The new cutoff needs only the upper omitted score for a lower bound on G.

**Integrated debit.** Put a=1/9, v=27/100, D_4=-B_(N,4)>=0, and define a nonnegative composite-only occupancy charge

    Q_N = sum_(k>=3) integral_(x_1>=a) min(x_1,v) dmu_(N,k).

Only lengths 3 through 9 can contribute (length nine is at most a null boundary). Then

    B_(N,2)+B_(N,4) <= 2.133 - v P - Q_N - D_4 + o(1),                 (3)

    (1/2-v) G/M >= Q_N+D_4-sum_(6<=k<=174, even) B_(N,k)
                         - 1.139751 + o(1).                            (4)

Thus proving the following single joint bound for every sufficiently large designated N would give a positive lower bound for G/M:

    Q_N+D_4-sum_(6<=k<=174, even) B_(N,k) >= 1.141.                      (5)

The left side of (5) contains only composite rows. It is not currently established. In particular an empty window forces the opposite upper bound <=1.139751+o(1). At N=3p+3 a pair in this window has i<p and n above the successor of p (Bertrand), for sufficiently large p. As in CC, failure in the restricted window alone does not imply failure over the full admissible interval.

## Proof or derivation

### 1. Switched-product domination on a fixed compact simplex

RT §2 with §3 gives, for every fixed k>=2 and fixed beta>0, and bounded nonnegative continuous or piecewise continuous W with negligible cut boundary supported on x_1>=beta,

    limsup integral W dmu_(N,k) <= C_s integral W dnu_k,
    C_s=4.003.                                                         (6)

To check the interface: enumerate products of k primes in fixed log-coordinate boxes with x_1>=beta, symmetrize and divide by k!. Repetitions are nonnegative and squarefree rows are counted once. First use the PNT in one factor and Mertens in the other factors to obtain the unsifted measure cN/L times the simplex integral. In progressions to reduced classes, split a first prime against the remaining product; the dyadic boxes have XY comparable to N, both X,Y>=N^(beta/2) eventually. By Sedunova Lemma 1.8 on a primitive-conductor block R<r<=2R, with moduli br, the error after division by N is bounded by

    O_(k,beta)( (L/phi(b))(1/R+1/sqrt(X)+1/sqrt(Y)+R/sqrt(N)) ).

Here coprimality to b is imposed separately on both coefficients and the principal character is removed. Large R>=L^C gives arbitrary log savings after summing b and the O_k(L^k) boxes when the level D=N^(1/2-delta), delta>0 fixed. Small nonprincipal conductors are treated by maximal BV at the first-prime scale, as in RT; the logarithmically many primes dividing b contribute negligible errors. This is valid for fixed box restrictions and by step approximation for W, not for arbitrary N-dependent restrictions or growing k. Removing factors dividing the modulus from the main term costs O_(k,beta)(N L/N^(beta/2)) by the same divisor/reciprocal-totient estimate of RT §3. This checks the large-sieve interface against the actual maximal bilinear theorem. The analytic proof is still submitted for independent review.

Sieve the resulting i=N-n at y=N^(1/4), over primes not dividing N only (omitting forbidden primes dividing N is harmless in this upper bound). The density is 1/(p-1) and

    V(y)=(1+o(1)) e^(-gamma) S(N)*4/L.

Apply Theorem 6 with epsilon=10^(-5), C1(epsilon)=106, and a fixed product Q of the allowed small primes removed from the product condition. Such Q exists by the Mertens product, even uniformly in N since omitting factors from the product condition reduces it. Take delta down to zero AFTER the limit in N. At s=2, F(2)=e^gamma, e²h(2)=1, so the coefficient is 4+4e^(-gamma)*.00106<4.003. This matches (6) after multiplication by log n log i/L²=1+O(1/L) in the fixed source window. No pointwise prime-pair asymptotic is used.

### 2. Positive simplexes cost a further factor two

For k>=3, f_k vanishes when the largest coordinate x_k>=1/2. In fact split the largest factor from the difference profile g of the other k-1 factors as in CC §3. The two arguments are (s+t)/2 and (s-t)/2 with s=sum of other coordinates and t the largest. If t>=s, both values vanish by affine cancellation outside [0,s]. Consequently for k>=4

    I_k(all) <= J_k(all)/2,
    integral (f_k)_+ dnu_k = (I_k(all)+b_k)/2
                         <= J_k(all)/4+|b_k|/2.                        (7)

This distinguishes the positive omitted tail from the absolute one. For the high tail combine (6) with (7); for the small-coordinate tail use I_k(E)<=J_k(E)/2 for k>=4. At k=2, f_2=x_1 and

    integral_(x_1<eta) |f_2| dnu_2
        = integral_0^eta dt/(1-t) <= 2 eta.

To justify summing unbounded lengths, first require x_1>=beta. At most floor(1/beta) lengths occur. Then use FD (4) with beta to discard the extra piece at cost O_w(beta^alpha), alpha=3/2-sqrt(2)>0, and send beta down to zero. The bounds on J below are summable and independent of this auxiliary beta. Do not assert RT's switched estimate uniformly as k grows or beta goes to zero.

### 3. Rational one-sided tail certificate

The corrected Fourier bound from CC §4a holds also for all k>=176: its proof uses m=k-1>=175, 1/sqrt(2 pi m)<1/33, and 1/m!<=lambda^m/1000 where lambda=2sqrt(2)/3. The same formula now yields

    J_k(all) <= (147/40)[1/1000+(61/200)*19*(1/(1.5*.693)+1/33)]
                    lambda^(k-1)
             < (106/5) lambda^(k-1).

For the signed benchmark, CC §5 gives |b_k|<=4^(k-2)/((k-1)!(k-1)). With T_b=2*4^174/(175!*175)<10^(-9), the positive high-length contribution is therefore at most

    C_s/4 * (106/5)*9*.943*(8/9)^87 + C_s/2*T_b
       < 0.00638479.

For the small-coordinate part, b=174 eta and sigma=3/35 as in CC §4b. Its unscaled J bound through all retained lengths is at most

    (147/40)[3b + (61/200)*16.1*20*(2b)^sigma].

Use half the switched coefficient, plus the separate k=2 allowance 2 C_s eta (allowing harmless double counting of k=2 in the unscaled reference bound). The exact comparison (2b)^sigma<506/10^9 is equivalent to an integer-power inequality. The edge bound is <.000366. Using the actual rational bounds, their SUM is <.006751 (not obtained by adding the displayed rounded bounds); the script prints .00675031074. This proves the limsup assertion. The unmarked mean and squarefree reduction, exactly as in CC §1, then give G/(2M)+B_N+signed omitted score=1+o(1). Replace the signed omitted term by R_N^+ to obtain (1). Since sum_even b_k=1/2 and the absolute signed benchmark tail beyond 174 is at most T_b,

    1/2 - .006751 - T_b > 87*.00566 = .49242.

This proves (2). The estimate is one-sided; using it for an absolute omitted score would not be valid.

### 4. Integrate the rough-count budget instead of freezing it at one cutoff

For t>0 set A_k(t)=mu_(N,k){x_1>=t}, H_N(t)=sum_(k>=1) A_k(t). Prime rows always have x_1=1, so A_1(t)=P. The use of log n in x and in the weights rather than L changes the usual fixed-exponent estimates only by o(1), by bracketing t by t±epsilon and taking epsilon down to zero on compacts. Alternatively apply the source sieve directly at (0.76N)^t or N^t and use a fixed extra slack in the cutoff. Squareful rows can be discarded at positive fixed t since their total count is O(N^(1-t)) up to constant factors.

For fixed a<=t<=v put s=1/(2t). This ranges in [50/27,4.5]. RT §1 with the same explicit linear sieve and source progression remainder gives

    limsup H_N(t) <= H(t)
    H(t)=C_s+4 integral_3^(max(3,s)) log(z-2)/(z-1) dz.                 (8)

Indeed sF(s)=2e^gamma for 1<=s<=3 and its derivative is f(s-1)=2e^gamma log(s-2)/(s-1) for 3<=s<=5. The correction to 2s e^(-gamma)F(s) is bounded by 4e^(-gamma)*.00106<.003 because s e² h(s)<=2 on this entire range, by the three cases (7) of Theorem 6. All assertions use fixed t and delta>0 before sending delta to zero. For the integral of H_N over [a,v], take upper Riemann sums, using its monotonicity and the bound at a, then send the mesh to zero after N->infinity. This avoids assuming any unproved uniform t-version of BV.

For semiprimes, split the x_1 weight at a and v. Its exact layer-cake decomposition is

    B_(N,2) =
       integral_(eta<=x_1<a) x_1 dmu_(N,2)
       + a A_2(a) + integral_a^v A_2(t) dt
       + integral_(x_1>v) (x_1-v) dmu_(N,2).

Since a>eta the high terms need no eta cutoff. The first and last terms are compactly supported (for the first use the fixed eta) and can be bounded by (6). Their reference integrals are at most respectively -log(1-a) and log(2)-E(v) where E(v)=-v log v-(1-v)log(1-v). On the middle portion substitute the identity A_2(t)=H_N(t)-P-sum_(k>=3)A_k(t). The charge becomes exactly vP+Q_N, since

    a A_k(a)+integral_a^v A_k(t)dt
                     = integral_(x_1>=a) min(x_1,v) dmu_(N,k).

Notice this is a joint weighted count across **all** rough composite lengths, not a lower bound for a single length. Four-factor rows additionally have the negative score D_4; their two debits arise from different exact identities. The total upper constant before debits is

    C_s[-log(1-a)+log(2)-E(v)] + a H(a)+integral_a^v H(t)dt
      = C_s[-log(1-a)+log(2)-E(v)+v]
           + 2 integral_3^(9/2) log(z-2)/(z(z-1)) dz.                (9)

For the equality integrate H by parts; on t<1/6 the derivative is -2 log(s-2)/(t²(s-1)), then change variable to s. Use increasing log numerator and decreasing reciprocal denominator for an upper Riemann bound at mesh 1/1000 in (9). The certificate, with positive atanh log series and rational outward rounding, gives 2.1324293926357214<2.133. Subtract D_4 to prove (3). Now combine with (1), move vP to the left (1/2-v=.23), and isolate the remaining composite-only terms to obtain (4). Under (5) the limiting positive margin for G/M is at least .001249/.23> .0054. No estimate of (5) follows from the calculations.

### 5. A precise parity obstruction to using just these limiting envelopes

The following is a continuum countermodel to this *relaxed system of numerical constraints*, not to the actual prime-source arithmetic. Give every even k>=2 the measure 2 nu_k and every odd k (including one) the zero measure. Compact domination (6) holds with room to spare (2<4.003). The central signed mean is exactly sum_even 2 b_k=1, matching an empty window. All tails used in §3 obey the same inequalities because these measures satisfy the same pointwise domination and the absolute reference integrals converge by CC. Hence this model also satisfies the integrated joint bound (3), which is a consequence of the rough envelopes.

For every fixed u>1 its rough total is 2 sum_(k even) c_k(u). The recursion for c_k from RT and the delay equations of the linear sieve identify it with u e^(-gamma) f(u): 2 sum odd c_k(u)=u e^(-gamma) F(u), using the initial values below 2 and differentiating the sums (only finitely many lengths at fixed u). This is the classical Selberg–Iwaniec parity example, not a new parity principle. One can check that the model meets all limiting rough upper/lower envelopes at level 1/2 without relying on monotonicity of the sieve functions: take integer weights (1+lambda(n)) w(1-n/N), with lambda the Liouville function. For d<=N^theta at any fixed theta<1, the divisibility count is cN/d+O_A(N/(d L^A)+1), from complete multiplicativity of lambda and its PNT estimate (it follows from lambda(n)=sum_(h²|n) mu(n/h²) and the classical Möbius PNT by splitting h at a small power). Sum errors over d<=QD with theta<1. Apply the same linear sieve to these integer weights with g(p)=1/p, where Mertens gives the normalized sieve factor u e^(-gamma)/L, identical after removal of S(N). On each compact product simplex the integer weights have the claimed limiting even-length density by PNT/Mertens; nonsquarefree rough rows are negligible. This argument justifies the model's scalar rough envelopes at all fixed cutoffs. It does NOT assert that these integer weights have prime-source local progression density 1/(p-1), the reciprocal-strip signed estimates, or any other arithmetic constraint not included in this system.

In particular improving the precision of the cutoff and integrating every scalar rough bound of this type cannot by themselves yield positivity. A useful next theorem must rule out a genuinely even-length biased conditional factor law for actual prime i=N-n; signed two-sided correlations or additional arithmetic are required. The previous same-set reflection construction concerns artificial primes with sparse missing sums; this obstruction explicitly concerns the *particular central factor-score and rough-count inequalities*, even with joint debits, and incurs no independence assumption for primes.

## First unsupported estimate / gaps

The first analytic dependencies for (1),(2),(4) remain FD (4),(5) and its unmarked mean, plus RT §3 for the switched product bound (6). This cycle rechecked the latter's maximal bilinear interface and checked the source theorem and explicit constants. No external independent validation of the FD or RT proofs is claimed. The core pointwise next estimate is (5), or another estimate contradicting the model in §5 on the true prime source. The proof of (3) alone does not require FD. There is no explicit threshold in N; fixed-dimensional BV limits cannot simply be used with a shrinking beta or growing k. There is no implication that RH suffices.

## Quantitative gain (or quantified obstruction)

For the positivity test the retained lengths decrease from 105 to 87 (210 to 174), the cutoff increases from 10^(-80) to 10^(-76), and the one-length necessary excess increases from .00469 to .00566. The price is that the new tail is one-sided, suited exactly to the lower Goldbach bound, not a stronger two-sided absolute bound. The former joint upper baseline 2.206 is now 2.133, with the integrated occupancy debit replacing a single rough count. Equation (5) is a composite-only sufficient target with an explicit gap. These are meaningful quantified reductions, not a pointwise exclusion. The parity model in §5 shows that this specific limiting envelope system is insufficient.

The standard-library Python script passed exact rational tail, benchmark, log and Riemann constants, 1,246 rational simplex shapes and an exact finite layer-cake identity with endpoint masses. Lean and Lake unavailable. These tests do not certify the asymptotic arithmetic.

## Next action

Target a true-prime conditional factor-law statistic not implied by domination plus scalar rough counts and the central mean. In particular try to prove a signed bound on the joint charge in (5), by relating rough occupancy to the complementary divisor reflection or to a marked progression statistic at the same height; do not attempt to close by making the scalar Riemann grid finer. Independently review FD (4),(5) and RT §3 before promoting the new numbers to proved arithmetic results.

## Cycle audit

Read main at 6ecb2d8, PR #138 at 8c304c6 and its last twelve commits, issue #1 (88 comments, unchanged), PR #3 (unchanged), audits #140–148 and the new #144 addendum (17:40 UTC). The latter accepts the #122 graph Hölder contraction but keeps its and #121's analytic MR inputs conditional. No new pointwise theorem found there. Previous research head 8c304c6 passed GitHub Build & verify run 52344692375; this is not verification of the new analysis. Source checks included actual Theorem 6 (3)–(11) and Table 1 (106/107 at 1/100000), Sedunova Lemma 1.8, and Granville §1.2. Followed the PI instruction to keep the same branch. The last visible scheduled bounded engine run 52242977483 is still failed, with zero accessible artifacts; the earlier reported 900 s timeout / guard USD 2.380952 was not actual billed consumption. No paid API call, rerun or main change.
