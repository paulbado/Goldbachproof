# Mur II: a common marked prime survives reciprocity and yields a .083P saving in the complementary high-modulus strip

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-28 UTC
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`; research parent PR #121 `075dcd31b8097a52ef33e2b2dcc5cf4745963078`.
- **Task ID:** issue #1 / Wall II / complementary-band prime budget and marked dispersion.
- **Status:** proposed new proof of a uniform asymptotic high-band saving, from classical inputs only, with exact rational scalar certificates. Independent analytic audit requested. The global numbers also use the base H++/top endpoint estimate and the previous low-band note; the larger prior low-band gain is conditional on prime-supported MR. No proof of Lemma Omega, Wall II or Goldbach.
- **Assumptions:** PNT and Mertens; smooth Poisson and Mellin separation (Iwaniec–Kowalski, *Analytic Number Theory*, §§1.4–1.5); standard second-derivative bound for oscillatory integrals (Titchmarsh, Lemma 4.5, as used in H++); Weil–Estermann for arbitrary positive integral modulus, including prime powers, `|S(a,b;m)| <= tau(m) sqrt(m gcd(a,b,m))` (also [Royer's notes, Appendix A](https://royer.perso.math.cnrs.fr/publication/mr2836376/mr2836376.pdf#page=57), formula following (A.4)); fixed-order divisor bound; ordinary dimension-one linear sieve with absolute remainders and Mertens product ([Ford, Sieve methods, §VII, Theorem LS and (7.3)](https://ford126.web.illinois.edu/Sieve_methods_notes_part6.pdf); [Tao, Supplement 5, delay equations](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)). No EH, GRH, FA/F, MR or MR* in the new high-band estimate.
- **Dependencies:** [H++ on main, §9](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/docs/hooley-large-residue.md), especially elimination of the zero frequency and averaging the gcd over nonzero frequencies. Below these steps are re-derived for the different, common-prime modulus. [#115](https://github.com/paulbado/Goldbachproof/pull/115) §4 gave the exact unchanged-level Buchstab cancellation; [#119](https://github.com/paulbado/Goldbachproof/pull/119) and the parent note of #121 gave a genuine marked level improvement in the LOW strip by reciprocal moments. The present argument attacks the nonoverlapping complementary strip above .667 by a different Cauchy/completion grouping, not the finite-order reciprocal energy or the two-positive-mark architecture of #122.

## Statement

Let P tend to infinity through primes, L=log P, N even, and

    Kmin=5/3 <= K=log_P N <= Kmax=1667/1000.
    A(t)=(5-Kmax-2t)/6,   c=5/6,
    a0=.667,    t0=(12+Kmax)/15,    t1=(25+Kmax)/28.
    T_hi=[a0,t1].

Numerically t0=.911133333..., t1=.952392857.... Let S_hi(N) be the sum over prime q in full dyads (Q,2Q] with log_P Q in T_hi of log(q) times the number of odd prime labels ell<=P satisfying q|N-ell. Then the following uniform bound is proposed:

    limsup_(P -> infinity) sup_(even N in band) S_hi(N)/P
       <= integral_T_hi 2/A(t) dt - G,                     (1)

where G has the explicit integral in §4 and is certified

    G > .083124956681 > .08312.                             (2)

This is a saving relative to H++ on the HIGH strip. It is disjoint from the parent's low strip [.5001,.6651]. In particular the baseline MV+H++ cost at K<=1.667 decreases from <3.244220928 to <3.121 when combined with the elementary low-band correction, or <3.060 if one additionally grants the prime-supported MR low-band correction. These improve that particular uniform sieve-profile budget, not the stronger trivial full mass bound of Lemma T. Neither reaches 7/6.

The new load-bearing quantitative estimate is the following common-mark remainder. Fix 1/2<t<1, q prime in a dyad Q=P^t (asymptotic scale), and a prime mark p in a fixed exponent cell [v,V] with 0<v<=V<t. For odd d define, for a fixed smooth compactly supported W,

    A_p(d,q) = sum_(m odd, d|m, pm=N mod q) W(pm/P),
    R_p(d,q) = A_p(d,q) - P int(W)/(2pdq).

All sums over q below are over the dyad's primes coprime to N. For d<=D=P^delta, delta<t, with K-V-2delta-t bounded below by a positive constant, one has

    sum_(p in exponent cell prime) sum_(d<=D odd) tau_j(d)
       |sum_q log q R_p(d,q)|
      << P^(o(1)+O(xi)) [
            P^((1+t+V)/2) +
            P^(5V/4+3delta/2+t/2+(K-1)/4) ].                 (3)

Here j is any fixed positive integer and xi>0 is the fixed Poisson truncation slack, which can be taken arbitrarily small. The absolute values are OUTSIDE the q sum, but INSIDE both the p and d sums. This is sufficient for ordinary linear upper/lower sieves on the positive aggregate over q for each p. It is NOT an assertion of absolute distribution at individual q.

Thus a marked cofactor level up to

    delta < A(t) - 5V/6                                     (4)

is available whenever t+V<1 and the other strict conditions above hold. Compared to the unchanged parent level A(t)-V, this recovers V/6 of the exponent. The strict cutoffs and small margins used for actual applications are specified below.

## Proof or derivation

### 1. Complete after Cauchy with one common marked prime

We rederive the signed remainder bound for an arbitrary fixed odd positive integer p in the mark range (primality is only used in the later least-prime subtraction). Take coefficients a_d supported on odd d<=D, with |a_d|<=tau_j(d). Put n=N/2. The odd labels in A_p(d,q) are exactly one progression of modulus 2pdq: the residue of the label divided by 2pdq is congruent to 1/2+n inv_q(pd)/q modulo 1. Poisson yields

    R_p(d,q) = P/(2pdq) sum_(h ne 0)
                (-1)^h W_hat(hP/(2pdq)) e_q(h n inv_q(pd)).

This requires (pd,q)=1, guaranteed for the prime q in the dyad for large P. The h=0 main term is exactly the displayed R_p definition.

Make dyadic blocks d~E and h of either sign with magnitude ~H'. Schwartz decay permits |h|<=H=4pEQ P^xi/P; if H<1 the block is negligible. Smooth separation of the multiplier P/(2pdq) W_hat(hP/(2pdq)) in log h, log d, log q gives the factor (P/(pEQ)) P^O(xi). Indeed on a smooth dyadic box its rescaled derivatives are bounded by constants times P/(pEQ), since y^i W_hat^(i)(y) is bounded. Fourier inversion in the three logarithmic coordinates then has integrable absolute Fourier weights with the same bound (or the base H++ Mellin truncation suffices). Thus it is enough to bound

    T_p = sum_(q~Q prime) beta_q sum_(d~E odd) a_d
                          sum_(0<|h|<=H) nu_h e_q(h n inv_q(pd)),

for arbitrary coefficients with |beta_q|<=L, |nu_h|<=1, and the divisor-power bound on a_d. The Mellin twists are unimodular and can be absorbed in those coefficients.

Apply Cauchy in q, extend the resulting nonnegative square to all integral q with a smooth w(q/Q) majorizing the dyad. The inverses in this extended sum are used only if (q,pd)=1. Write

    g=gcd(d1,d2),  d1=gu, d2=gv, (u,v)=1,
    m=p*g*u*v = p*lcm(d1,d2),   k=h1*v-h2*u.

Then the phase difference is n k inv_q(m)/q and exact additive reciprocity gives an inner sum

    S_m(k)=sum_((q,m)=1) w(q/Q) e(-nk inv_m(q)/m + nk/(mq)).

**The crucial distinction from forgetting the mark is m<=4pE², NOT (pE)².** Both denominators in the Cauchy square carry the SAME p. Even if p divides d1 or d2, this equality and the reciprocity identity hold: m may contain p², which is allowed by Weil–Estermann. There is no squarefree-modulus simplification. The companion checks 36,864 exact rational residue identities, 12,224 with squared mark in m.

Put B=nk/m and V_arch=1+|B|/Q. For every tuple,

    |B|/Q << N H/(p E Q) << (N/P) P^xi.                     (5)

For k ne 0,

    |B|/Q >> N/(pE²Q),

so the stipulated K-V-2delta-t>0 gives a fixed positive-power lower bound, uniformly across every such block.

### 2. Remove the zero frequency and average the gcd for the remaining frequencies

Complete S_m(k) in residue classes modulo m. For k ne 0,

    S_m(k)=1/m sum_(j in Z) Fhat(j/m) S(-nk,j;m),
    F(x)=w(x/Q)e(B/x).

The zero-frequency transform is negligible to arbitrary power: the integral in x/Q has a first derivative of size |B|/Q, no stationary point, and bounded rescaled derivative ratios. Repeated integration by parts gives this claim even when p|d1*d2. The Kloosterman zero-mode is bounded trivially by m.

For j ne 0 the second derivative gives |Fhat(j/m)| << Q V_arch^(-1/2). Integrating by parts outside

    |j| <= J = C*m*(V_arch+P^xi)/Q

gives a negligible tail; if J<1 the nonzero frequency interval is empty. These are precisely the smooth completion estimates in H++ §4/§9. For the nonempty interval, use the full gcd in the Weil–Estermann bound, before summing frequencies:

    sum_(1<=j<=J) sqrt(gcd(nk,j,m))
      <= sum_(d|gcd(nk,m)) sqrt(d) floor(J/d)
      <= J tau(m).

Consequently the off-diagonal estimate is

    |S_m(k)| << P^(o(1)+O(xi)) sqrt(m V_arch)
             << P^(o(1)+O(xi)) p^(1/2) E (N/P)^(1/2).      (6)

No factor depending on gcd(n,m) or on the repeated p remains. This is why the high-residue uniformity is essential; for K-V-2delta-t<=0 this proof of (6) cannot discard the zero mode.

For k=0 count the tuples exactly up to divisor factors. With h1=u*s, h2=v*s the count is

    sum_(g<=2E) O((E/g)^2 * H*g/E) << EH log(2E).

The O(H*g/E) bound is also legitimate when this argument is <1, since the number of nonzero multiples then vanishes up to the harmless endpoints and constants. The inner q sum is O(Q). The number of all tuples is O(E² H²). Therefore Cauchy gives

    |T_p|² << P^(o(1)+O(xi)) Q [
                  QEH + p^(1/2) E³ H² (N/P)^(1/2) ].

Restore the Poisson prefactor P/(pEQ), use H=4pEQ P^xi/P and sum the O(L²) blocks. The individual marked remainder satisfies

    |sum_d a_d sum_q log q R_p(d,q)|
      << P^(o(1)+O(xi)) [
                  sqrt(PQ/p) +
                  p^(1/4) D^(3/2) Q^(1/2) (N/P)^(1/4) ].   (7)

In (7) a_d can depend arbitrarily on p and N. Choosing its signs separately for each p (but NOT for each q) proves the absolute-in-d bound for the q-aggregated remainder of that p. Summing over p<=P^V using sum p^(-1/2)<<P^(V/2) and sum p^(1/4)<<P^(5V/4) establishes (3).

The conditions for both terms of (3) to have a fixed power saving, at the high-band Kmax, are exactly

    t+V<1,
    5V/4+3delta/2+t/2+(Kmax-1)/4<1.

The second is (4). The extra nonzero-mode constraint follows automatically in our range:

    V+2(A(t)-5V/6)+t
      = (5-Kmax+t)/3 - 2V/3
      < (6-Kmax)/3 < Kmin.

Hence there is >.22 power margin in the nonzero-mode height throughout the limiting band; slack is only needed for the first two power exponents. The analogous unmarked argument p=1 (use (7) without summing p) gives the full H++ signed remainder with arbitrary divisor-power coefficients up to exponent A(t).

### 3. Direct lower count with the marked level, and the exact unchanged-level fallback

Fix a compact t cell [a,b] and upper level A_b=A(b)-eta>0, with small fixed eta>0. Apply the ordinary linear upper sieve at cut z0=P^(A_b/5) on the positive sequence of odd labels ell<=P summed with weights log q over q in a full dyad. The unmarked signed bound (7), p=1, gives the absolute remainders after summing q, by choosing the signs as before; its main local density is 1/d. Use a fixed smooth nonnegative upper majorant W of the label interval, then send its excess integral to zero after the asymptotic estimate. PNT yields w_Q=sum_q log q/q=log 2+o(1). The prime labels at most z0 weigh at most z0 log N=o(P) over all dyads (each ell has sum of log distinct q dividing N-ell bounded by log N). Primes q dividing N are exceptional at a total log N cost for prime labels. These q are omitted from ALL sieve sequences.

The dimension-one upper coefficient in units P log 2/L is, with s=5,

    U_5(A_b) = (2/A_b)[1 + integral_3^5 g(w-1) dw],
    g(y) = log(y-1)/y for y>2, and 0 for y<=2.                  (8)

This is the exact upper sieve formula on 3<=s<=5, from (sF(s))'=f(s-1), and f(s)=2 exp(gamma) log(s-1)/s for 2<=s<=4. The odd-prime Mertens product is 2 exp(-gamma)/log z0. No stronger norm or well-factorable sieve is needed.

Now fix a mark exponent cell [v,V] with v>A_b/5. Lower-sieve the cofactor of the odd label ell=p*m, using cutoff z=P^(V+eta'), eta'>0 fixed and tiny, and the lower smooth W, nonnegative and supported within [0,1]. For p in this cell, mark p is then the unique least prime divisor of any counted composite. The lower sieve counts m=1 too, but those labels cost o(P) across the whole band as p<=P^.13 and all q lie in the large range. The cutoff can be fixed across the mark cell rather than depend on the particular p.

There are TWO rigorous options for the cofactor absolute remainder level:

    D0 = A_b - V;
    D1 = A_b - 5V/6, if b+V <= 1-eta.

These D_i are exponents, not sizes. The second follows from (3) with power saving at fixed eta. For the first, even when the second is ineligible, combine the lower-sieve remainder with the mark into one divisor e=pd. The coefficients after summing p are bounded by a fixed divisor power, and e<=P^(V+D0)=P^A_b. The unmarked H++ signed estimate then controls the mark-aggregate remainder; it is valid also for repeated primes in e, as proved above. This is the SAME lower-sieve option provided by the unchanged-level Buchstab method, now with its actual signed support justified. Crucially we do not pay D0+V a second time or use the per-p estimate where its diagonal is too large.

Pick the larger admissible exponent in each cell. The lower main normalized coefficient after factoring the reciprocal prime measure is at least

    L(D,zeta) = 2 log(D/zeta - 1)/D  if D>2*zeta, else zero,    (9)

where zeta=V+eta'. For D/zeta<=4 it is the exact lower linear-sieve main, and for D/zeta up to 5 it is a lower bound by the delay equation (sf(s))'=F(s-1) and F(s-1)>=2 exp(gamma)/(s-1), integrated from 4. In this application D/zeta<=25/6, so that modest extension suffices. The local main measure is precisely (P/(2p)) int W * w_Q and Mertens gives the reciprocal-prime measure dv/v. Subtract only disjoint least-prime cells from (8), which is legitimate on the actual incidence multiset at each N. No independence or almost-all assumption is used.

All choices of cell endpoints, smoothing, and eta,eta' are fixed before P tends to infinity. There are finitely many exponent cells and O(L) dyads; the fixed power savings absorb all logarithmic sums. Bound any partially crossed dyads by MV, which is uniformly bounded in our compact band. After the uniform asymptotic limit, let the cell width and the fixed slacks decrease to zero; PNT/Mertens converts the mark sums to integrals. The coefficients are bounded on the compact support relevant to positive lower terms (mark exponent bounded away from zero, uniform A(t)>0), with only null-measure linear boundaries. This justifies passing the finite lower rectangle estimates to the integrals, including the diagonal cutoff t+v=1, on which we have made NO pointwise power-saving claim.

### 4. Continuum evaluation: the gain is an explicit positive short integral

Write A=A(t) and w=A/v for the least-mark exponent v. In the limiting cofactor model now justified, its level equals v(w-1) in the fallback or v(w-c) in the improved regime, c=5/6. The cutoff exponent is v. Multiplying (9) by dv/v and substituting w=A/v, the lower marked coefficient becomes

    (2/A) g(w-1) dw   (unchanged);
    (2/A) g(w-c) dw   (improved).

With upper cutoff s=5, w ranges up to 5. The unchanged lower correction integrates from 3 to 5 and cancels EXACTLY the surplus above 2/A in (8); this is #115's cancellation, not a new saving. The actual new gain at t is

    gamma(t) = (2/A(t)) integral_(r(t))^5
                       [g(w-c)-g(w-1)] dw,                 (10)
    r(t)= A(t)/(1-t),

where the integral is taken as zero if r>=5. The strict eligibility t+v<1 translates into w>r. Define g as in (8) including its zero region. On y in [2,25/6], g is increasing: its derivative has the sign of y/(y-1)-log(y-1), which is >0 since 25/19>log(19/6). The companion certifies this inequality rationally. Thus no negative cells are added to the bound in (10).

The eligibility is full for contributing marks if r<=2+c=17/6, i.e. t<=t0=(12+Kmax)/15. It is empty for w<=5 if t>=t1=(25+Kmax)/28. Put

    I = integral_4^(25/6) g(y) dy.

For t from a0 to t0 the two integrals in (10) telescope to I. For t from t0 to t1 the debit from the missing small-w mark part is exactly

    J(t) = integral_(r(t)-1)^(r(t)-c) g(y) dy.

Both interval lengths are 1/6. Here r(t) increases, and g is nonnegative and increasing through the relevant range, so 0<=J(t)<=I. In particular

    G = 6 I log((5-Kmax-2*a0)/(5-Kmax-2*t0))
          + integral_t0^t1 (2/A(t)) [I-J(t)] dt.             (11)

This proves the claimed expression in (1) with no numerical quadrature assumption. Quantitatively this pinpoints the limitation of the new grouping: t+v<1 is the remaining diagonal barrier and eventually eliminates all improved positive marks at this fixed cutoff. No gain past t1 is inferred from (3).

**Finite rational certificate.** The code obtains a lower bound for I with 3000 left rectangles. For the tail, use 400 t intervals [a,b], and bound J by 300 upper rectangles at r(b), since r is increasing. Use 2/A(a) for the coefficient lower bound. All logs are bounded with the positive atanh series, 14 terms and a geometric tail, with outward rational rounding at scale 1e-12. The resulting lower enclosures are .0772161677767... for the full strip and .0059087889058... for the tail (decimals here for readability; assertions use exact integer units). The total lower certificate is 83,124,956,682 units of 1e-12 P.

For an additional conservative independent numerical treatment, take t cells of width .0005 in [.667,.95], mark exponent cells width .0005 on [.04,.13], A_b=A(b)-.0001, cutoff zeta=V+.00002, and the marked condition b+V<=.9999. Check every used exponent against (3), using at most 3999/4000 for the diagonal and 19997/20000 for the off-diagonal, and positive archimedean height >P^.2. Use upper s in {3,3.5,4,4.5,5}, ordinary linear sieve and positive lower rectangles. This coarser finite certificate gives >.0649P gain despite all slack / grid losses, verifies that the unchanged-level certificate never manufactures a positive gain, and finds 5,628 cells where the improved level supplies a positive lower term but the unchanged term is zero. The asymptotic certificate (11) removes these coarse grid losses. The numerical tests also check 1,089 exact least-mark subtraction comparisons on actual small residue slices. These are scalar inequalities and exact modular/partition checks, not proof of the analytic inputs or a Goldbach verification.

### 5. Global budget: disjoint low and high strips, no double counting

For K<=Kmax take baseline

    C0(t)=2/max(1-t,A(t)),
    t_cross=(1+Kmax)/4=.66675.

Our strip begins at .667>t_cross. The parent low strip ends at .6651<t_cross. Thus both gains are subtracted from precisely the same baseline on disjoint strips, and we do not add any gains from overlapping cutoffs, from #122, or from a different conditional FA/F profile.

    integral_.5^1 C0(t) dt
      = 2 log((1/2)/(1-t_cross))
          +6 log((5-Kmax-2*t_cross)/(3-Kmax))
      < 3.244220928.

Use the base H++ and Theorem S on the complement, with the final fixed top endpoint strip shrinking only after the asymptotic limit (as in #115). Parent elementary low gain lower certificate 40,155,380,104 units; parent conditional prime-only MR gain 101,408,584,348 units. Therefore

    A. new high + elementary low: upper enclosure 3.120940590596,
    B. new high + MR low:         upper enclosure 3.059687386352.

In particular the strict upper constants 3.121 and 3.060 follow from the stated analytic assumptions. The high gain is independent of MR. Combined B is conditional on the prime-supported MR as in the parent; neither B nor A assumes the general MR*. These numbers concern the MV+H++ route, not a claim to have improved every competing conditional profile. The required lower mass on a BadFamily is (K-1/2-o(1))P, so the target <7/6 is still far off. Lemma T's much stronger trivial full-mass upper bound stays unchanged.

## First unsupported estimate / gaps

The new remainder (3) is the substantive analytic derivation: it must be independently checked, including the absolute-in-d quantifier after summing q, the smooth separation, the shared-p modulus when p divides d, the zero-frequency margin, and the choice of p-dependent signed coefficients. The proof uses ordinary classical inputs rather than any proposed MR* or EH. No claim of formal verification or independent referee acceptance is made. The combination with the earlier low gain and H++/Theorem S inherits their previously documented sieve/smoothing assumptions and caveats. No numerical effective threshold in P has been proved. The new high patch improves a profile; it does not bound the whole large-modulus mass below 7/6 or prove existence of a large prime divisor on every bad height.

The current API engine report (see next section) proposes a different necessary condition using weighted pair incidences and internal cores. It cannot be inferred from the new one-label sieve estimate. Its 2.01 joint pair bound remains open; in particular (1) has no implication that any box with two distinct q,r has at most 2.01 times its mean. Do not conflate marked prime DIVISORS OF THE LABEL ell in the present paper with prime divisors of N-ell in that report.

## Quantitative gain (or quantified obstruction)

For t+V<1 the shared-p modulus in the square is only pE². The saving over the unchanged marked level is V/6, without any reciprocal-prime moment or unproved factorability theorem. It yields a certified normalized saving >.08312 on the complementary strip [.667,.952392857...]. In conjunction with the previous low strip it gives a gain >.12328 over MV+H++ via classical-input arguments, or >.18453 using the prior conditional prime MR patch. The absolute diagonal after summing p remains sqrt(P Q P^V), so the proof itself exhibits the obstruction on higher marks when t+V>=1. It is not an impossibility result for cancellation between DIFFERENT p.

## Next action

To attack that actual diagonal barrier, seek cancellation across distinct p before Cauchy (or a dispersion identity with a subtractable exact diagonal) rather than simply summing more positive least-prime marks. The high-strip gain has reached the limit imposed by the present fixed s=5 diagonal in (10); improving the full profile to <7/6 requires drastically stronger estimates or an effective joint pair/divisor criterion. Independently audit the common-mark proof and compare to the API engine's 2.01 pair target at a concrete dyad.

### Repository and bounded API audit (28 Dec, current cycle)

- Read main at 6ecb2d8, issue #1 (89 comments, latest 20:12:49 UTC), PR #3 closed/head ea9e5446, scientific #144 (head 03dc11a19c) and #149 (87da4c36f7) audit conclusions unchanged. Previous #121 parent Build & verify success, run 52398958841; this CI is not an analytic proof.
- The **new** scheduled bounded API job [52400724511](https://github.com/paulbado/Goldbachproof/actions/runs/52400724511) succeeded at 22:46 UTC (the prior job 52242977483 timed out). The artifact [18094641612](https://github.com/paulbado/Goldbachproof/actions/runs/52400724511/artifacts/18094641612) was downloaded and both proposal and audit reports and their usage metadata read. The proposal is CD / weighted pair incidence, a near-saturation necessary condition of scale-disjoint anomalous boxes with internal deletion cores. The referee accepts the core extraction as a necessary condition as far as checked, not exclusion; it correctly flags that local matching and global weighted pair targets are NOT ordered logical weakenings. This resembles existing repo pair/deficit approaches (#75/#77); no claim of literature or repo priority, and no further analytic proof from agreement. The first unsupported step is uniform joint-modulus qr>P incidence with factor 2.01, in particular Q=R=P^.71. Record for the next pair-route audit; not used as input in any estimate here.
- Actual metadata usage for these two completed calls: proposal input 61,751/output 17,129 tokens, estimate USD 1.179168, guard USD 2.381248; audit input 70,289/output 8,853, estimate USD .229108, guard USD .649692. Total estimated USD **1.408276** (guard-check sum 3.030940; not an invoice or verified remaining balance), 158,022 total tokens. No budget/key error in this job, no anomalous consumption evident. No paid API request or rerun made in this research cycle.
- Lean/Lake not available in this execution environment. Python exact certificate executed, including all assertions. No modification or merge of main.
