# Mur II: bounded fractional-incidence parity transport realizes every common-factor H++ remainder at the Omega saturation threshold

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-29 UTC
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`; research parent PR #121 `f91ccbb0a6b34b3ae2d97938a61df00847dd3abb`; Claude audit PR #150 `b196d40999d12e4712f275b86277fd751a7621c6`.
- **Task ID:** issue #1 / Mur II / limitations of common-factor uniform signed sieve and first joint obstruction.
- **Status:** proposed proved countermodel for a precisely specified *fractional relaxation*, using classical inputs and exact finite moment transport. Scalar constants and toy finite transport verified; proof awaits independent audit. This is **not** a counterexample to the arithmetic Lemma Omega, nor to any method that also uses the full joint divisibility structure. In fact the model violates an explicit known clique constraint on composite rows, identified in §7. No claim of novelty of the classical parity example itself; the contribution is bounded transport to the actual label scale, exact moment correction, the power-saving common-factor norm, and the quantitative global mass and prime budgets.
- **Assumptions:** PNT, classical zero-free-region PNT for the Mobius sum (for each fixed A, M(x) <<_A x/log^A(2x)), elementary convolution to obtain the corresponding Liouville bound, and the classical prime number theorem in short intervals of Huxley (1972) at length >= x^(7/12+epsilon), uniformly as x -> infinity. See Huxley, [*On the difference between consecutive primes*, Invent. Math. 15 (1972), 164–170](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0015/PPN356556735_0015.pdf#page=173), zero-density estimate (1.7), and the explicit formulation of the resulting short-interval PNT in [Matomaki, *What about primes in short intervals?*, p. 11](https://math.mit.edu/~drew/MITNT/KaisaMatomakiSlides.pdf#page=11). Only the weaker exponent 3/5 is used here with positive power slack. No RH, EH, MR or MR*. Standard divisor-function bounds, finite Mobius inversion, elementary calculus.
- **Dependencies:** #121 [common-factor completion](https://github.com/paulbado/Goldbachproof/blob/683f932222b410bdb40b169b1a3b228ea0a35ea6/research/proposals/chatgpt-2026-12-28-wall-II-shared-prime-completion.md), especially (3),(7); #121 [signed negative double-mark switch](https://github.com/paulbado/Goldbachproof/blob/f91ccbb0a6b34b3ae2d97938a61df00847dd3abb/research/proposals/chatgpt-2026-12-29-wall-II-negative-double-mark.md), (2),(6). Base [Lemma T / Omega](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/docs/residual-region.md#711-the-missing-lemma). #138's 5a97a45 parity realization is a distinct lower-sieve model for the 3p+3 signed route, not this high-modulus norm. The model below does not assume the analytic correctness of the previous H++ estimates; it meets their numerical upper bounds in the stated relaxation.

## Statement

Fix Kmin=5/3, Kmax=1.667, P large, N even in the band, L=log P. Partition sqrt(P)<q<=P into dyads (Q,2Q] (truncating at the endpoints), q prime and q not dividing N; t=log_P Q. Let

    w_Q = sum_(q in dyad) log(q)/q = log(2)+o(1) on full dyads,
    A(t) = (5-Kmin-2t)/6,
    B(t) = A(t)+(1-t)/6 = 13/18-t/2,
    R(t) = B(t)+.01,
    a=.667, b=.99, kappa=.19.

For any fixed 0<sigma<1, construct nonnegative real incidence numbers f(q,ell) for actual odd integer labels ell in [1,P] and actual prime q in the stated dyads. They are **not** required to vanish unless ell=N mod q and are **not** 0-1 variables. Let v_Q(ell)=sum_q log(q) f(q,ell). For large P, these have the following five properties, uniformly in N:

1. On a high-strip dyad a<=t<=b, for every odd e<=P^B(t), and every fixed smooth compactly supported W (extended to the real line as explained in §4),

       sum_(ell odd, e|ell) v_Q(ell) W(ell/P)
         = (P w_Q/(2e)) int(W) + O_W(P^.81/e+1).          (1)

   The model can be extended by constant v_Q=w_Q on odd labels outside [1,P] for this smooth identity. Off the strip the constant model has error O_W(1). In particular the full hierarchy of power-saving common-mark H++ norms of #121, including composite C=pr and all their divisor-power signed coefficients, holds; see §5 for the exact comparison.

2. 0<=f(q,ell)<=1; a single dyad satisfies v_Q(ell)<=t L for every odd ell in [1,P] and large P. This is stronger than the naive per-dyad mass cap log(N-ell). The per-q upper Brun–Titchmarsh numerical bound for the number of prime labels also holds (even though the model is not a genuine residue class).

3. On **all** odd labels ell<=P the total high-modulus mass satisfies

       sum_Q v_Q(ell) <= (1.612+o(1)) L < Kmin L.          (2)

   On prime labels it satisfies the stronger uniform cap

       sum_Q v_Q(ell) <= (7/6 - 2sigma/3 + o(1)) L.       (3)

   Hence the prime rows even have room for the BV-scale small-modulus mass .5 L, with total <= Kmin L. This is a scalar capacity assertion, not assignment of actual small divisors.

4. Despite all the above,

       (1/P) sum_Q sum_(ell prime, 3<=ell<=P) v_Q(ell)
             --> 7/6 - 2sigma/3.                         (4)

   The supremum over these relaxations is therefore at least 7/6. It is not possible to deduce a fixed saving eta>0 below K-1/2 at K=5/3 just from these remainder inequalities, per-dyad mass bounds, numerical Brun–Titchmarsh and the two scalar mass caps; choose sigma<3eta/2. This already includes the information used to derive the positive and negative common-factor Buchstab corrections, rather than just the unmarked level A(t).

5. The obstruction **does not** persist on the full set of known row constraints: for suitable composite labels the model has sum_(q>P^(K/2)) f(q,ell)>1. An explicit value >1.27 for sigma<=.01 is proved in §7. Actual incidence indicators satisfy the opposite inequality, since two such distinct primes have product>N. Thus retaining actual joint residue/occupancy information is a concrete next target; the model is not an obstruction to a proof which genuinely uses that information.

## Proof or derivation

### 1. Select the parity intensity and exact budget

For t in [a,b], let

    I = integral_a^b dt/(1-R(t))
      = 2 log((1-R(b))/(1-R(a))),
    J = integral_a^b (2/R(t)-1)/(1-R(t)) dt
      = 4 log(R(a)/R(b))+I,
    c* = (2/3)/J,     c=(1-sigma)c*,
    alpha(t)=c/(1-R(t)).
    C(t)=1-alpha(t)+2 alpha(t)/R(t) = 1+alpha(t)(2/R(t)-1).

Take alpha=0 and C=1 off this strip. The exact constants satisfy

    R(a)=.398722222..., R(b)=.237222222...,
    I=.475819440933740..., J=2.552890005763347...,
    .26114 < c* < .26115,
    alpha(t)<.44,
    .5 - c* I + 2 c* log(2)/(1-2^(-1/2)) < 1.6118.      (5)

The total required prime-profile mass is exactly integral_(.5)^1 C(t)dt=.5+cJ=7/6-2sigma/3. The final bound in (5) is increasing as a function of c (after replacing c* by c), so the same upper bound works for all sigma. The companion encloses the logs by the positive atanh series with its geometric tail and uses the rational upper bound .707107 for 2^(-1/2). All claimed strict numerical inequalities use rational arithmetic.

### 2. Compress the parity example, then transport it without unbounded weights

On a strip dyad fix D=floor(P^B), X=P^R (real; summation n<=X is over integers), so D/X<=P^(-.01). Let J_P=ceil(P^kappa), partition [0,P] into J_P equal real half-open bins of length H=P/J_P ~ P^.81. On odd labels in the first bin use the constant weight w_Q. In every subsequent bin U=(u,u+H], u>=H, start with the base weight (1-alpha) w_Q on every odd integer label.

Consider the following virtual nonnegative masses indexed by odd n<=X:

    m(n)=alpha w_Q (H/X)(1-lambda(n)).                   (6)

Here lambda is the completely multiplicative Liouville function (-1)^Omega, and lambda(1)=1. Each mass is either 0 or 2 alpha w_Q H/X. Their total is approximately alpha w_Q H/2. Transport these masses to actual integer labels in U as follows:

- For an artificial prime n>D (necessarily n<=X), pool all those masses and distribute them equally over the actual primes in U. Every label in that prime pool exceeds D, so every divisor test e<=D agrees with the original test on n (only e=1 can divide it).
- For every other n with nonzero mass, distribute m(n) equally over the carrier class

       T_n(U) = {ell=n*r in U : r prime, r>X}.             (7)

Every d<=D is coprime to r, so d|ell iff d|n. Different carrier classes are disjoint: r>X>=n forces r to be the unique largest prime factor of ell. Also n=1 has zero mass, so these carriers are composite and disjoint from the actual-prime pool.

For every n<=X, r in (u/n,(u+H)/n] exceeds X, since H/X>>X by .81-2R(a)>.01. The interval lengths H/n satisfy the short-interval PNT uniformly: if x0=(u+H)/n, then H/n >= x0^(3/5+epsilon0) for some fixed epsilon0>0, by

    (1-R(a))*2/5 - .19 > .05.

All x0 tend to infinity uniformly, and u>=H makes upper/lower scales comparable (factor at most two). Consequently

    #T_n(U) = (1+o(1)) H/(n log((u+H)/n)),               (8)

uniformly in t,n,U,N. The same PNT with n=1 counts the actual primes in U. The mass on a single carrier in (7) is therefore at most

    (1+o(1)) 2 alpha w_Q (n/X) log(P/n)
     <= (1+o(1)) 2 alpha w_Q(1-R)L
     = (1+o(1)) 2 c w_Q L.

The inequality uses monotonicity of n log(P/n) on n<=X<<P/e. By (5), the coefficient 2 c* log 2 is <.363, far below a=.667. Thus the large parity intensity on virtual labels does not lead to large weights concentrated on a few actual labels. This bounded transport is important: simply multiplying the parity model at length X by P/X on those same integers would violate the dyad cap.

### 3. Restore all the divisor moments EXACTLY, by a small reserve on actual carrier classes

For every odd e<=D, the target bin mass on multiples of e is T_e=w_Q H/(2e). Before correction, the base part is (1-alpha)w_Q(H/(2e)+O(1)), and the virtual part is exactly

    alpha w_Q H/X sum_(n<=X odd, e|n) (1-lambda(n))
     = alpha w_Q H/(2e)
          + O_A(H/X + H/(e L^A)).                       (9)

The last estimate follows from complete multiplicativity of lambda, X/e>=P^.01, and for every fixed A the bound sum_(m<=Y odd) lambda(m) <<_A Y/log^A(2Y). For completeness: lambda(n)=sum_(h²|n) mu(n/h²); split h<=Y^1/4 and the complement, applying the stated classical Mobius bound in the first and bounding the second by O(Y^3/4). The odd restriction follows from L_odd(Y)=L_all(Y)+L_all(Y/2).

Write E_e=T_e-(uncorrected mass on e). With A=10, uniformly,

    |E_e| << 1 + H/X + H/(e L^10).

Set, on odd e<=D,

    Delta_e = sum_(k<=D/e, k odd) mu(k) E_(ek).           (10)

Then sum_(d<=D, e|d) Delta_d=E_e identically by the ordinary finite divisor identity sum_(k|m)mu(k)=1_(m=1). Distribute the signed mass Delta_e equally over T_e(U) from (7); the label e*r has e as its precise small part, so all tested divisor moments are corrected in exactly the amounts prescribed by the inversion. For e=1 the carriers are actual primes in U, and the correction is compatible with the pooled prime mass. Repeated small prime factors in e are allowed, and (10) controls every odd e, not just squarefree ones.

The entire correction is small in the **pointwise** norm, not just on average. Indeed

    |Delta_e| << D/e + HD/(Xe) + H/(e L^9).

Divide by (8), which is >>H/(e L), to obtain at most

    O(L D/H + L D/X + L^(-8)) = o(1)                    (11)

on any single carrier label, uniformly over all parameters. The carrier classes for e<=D are mutually disjoint. Their original base weights (1-alpha)w_Q>=.56(log 2+o(1)) give a positive reserve; thus no total weight becomes negative even for negative Delta_e. This completes exact simultaneous moment matching at polynomially many moduli inside each bin using actual label integers, with no need for Liouville power cancellation. The power saving in (1) will come from the bin size and this exact correction.

### 4. Power-saving smooth interface and per-q relaxation

For bins after the first, the exact moment mass is w_Q H/(2e). For the first it has error O(1) (constant weights on odds). Replace W by a fixed representative value on every bin. The oscillation in the bin is at most ||W'||_infty H/P, and the weights are nonnegative. Summing the moment masses bounds the replacement error by O_W(H/e+1). The corresponding integral Riemann-sum error has the same bound; hence (1). All fixed smooth W are handled by the SAME sequence of weights, not by a W-dependent correction. For W supported beyond [0,1], extend v_Q=w_Q outside the label interval; the ordinary Riemann sum on each odd progression outside the interval differs from its integral by O_W(1). Off [a,b] use constant weights everywhere.

For q in the dyad define

    f(q,ell)=v_Q(ell)/(w_Q q).                            (12)

Then sum_q log(q) f(q,ell)=v_Q(ell) exactly. Put f=0 for q dividing N, as in the analytic sequence. For any beta_q with |beta_q|<=log q, the signed q-aggregate is changed from (1) by the multiplier sum_q beta_q/q divided by w_Q (modulus <=1). Thus one even obtains the arbitrary separated q-coefficient quantifier, not only the beta_q=log q case. Since v_Q=O(L) and q>=sqrt P, the fractions are in [0,1] for large P. No support-on-residue or integrality condition is imposed in (12).

### 5. It meets the actual full common-factor quantitative interface

Set e=C d with C odd. For a fixed C and d<=D' with C D'<=P^B, (1) yields the absolute-divisor-power norm

    sum_(d<=D',odd) tau_j(d) |sum_q beta_q R_C^model(d,q)|
      <<_(W,j) (P^.81/C + D') (1+L)^j.                 (13)

Here the model remainder is sum over odd ell multiple of C d of f(q,ell) W(ell/P) minus P int(W)/(2 C d q). This is exactly the main term and divisor condition of the parent A_C(d,q) on ell=C*m. (13) is smaller by a fixed power than sqrt(PQ/C), since .81 < (1+a)/2=.8335 and D'<=P^.389/C. This even holds for arbitrary fixed C-dependent signed sieve coefficients and repeated factors of C,d, with smooth W in any fixed bounded C^1 family.

At every usable common-factor level in the parent with C<=P^V and t+V<1, delta<=A(t)-(5/6)V, one has

    C D' <= P^(V+delta) <= P^(A(t)+V/6) <= P^B.

The actual A based on K>=Kmin is no larger. This includes every eligible positive mark and all four negative-term placements in the preceding note; all divisor products for the other marks are paid in the same budget. Unmarked H++ is C=1. Summing (13) over C and over the usual finite cells or fixed divisor-power multiplicities preserves the parent's first-term exponent (indeed is much smaller). In particular simply improving cutoffs, choosing more negative switches, or optimizing ordinary upper/lower linear sieve functions using only this interface cannot invalidate this model.

For completeness even the non-power-saving parts of the full per-C estimate (7) in the parent are compatible on its stated supports (in particular C,d<q). With the pointwise O(L) weight bound the crude norm at arbitrary D' is <=(P/C+D')P^o(1). If log_P C+t>=1, the diagonal sqrt(PQ/C) covers P/C; if log_P C+t<1 but C D'>P^B, then D' has exponent >B-log_P C >= A(t)-(5/6)log_P C. The parent's second term C^(1/4)(D')^(3/2) Q^(1/2)(N/P)^(1/4) is then >=P/C (using K>=Kmin). In both cases the second term also covers D'. The corresponding off-strip constant model has at most O_W(1) error per divisor. Hence the quantitative power-saving model is not evading the diagonal or off-diagonal numerical upper estimate by exploiting a larger unusable divisor cutoff. It does not assert any of the underlying exponential-sum estimates on the actual reciprocity phases as model identities.

### 6. Prime budget, Brun–Titchmarsh, and global scalar capacities

In each noninitial bin U, the pooled artificial primes have mass

    2 alpha w_Q (H/X)(pi(X)-pi(D))
       = (2 alpha/R + o(1)) w_Q H/L

uniformly in t. The corrections on actual primes in (11) are o(1) per prime and there are no other synthetic prime terms. Summing bins, the base plus transfer therefore gives

    sum_(ell prime<=P) v_Q(ell)
           = (C(t)+o(1)) w_Q P/L                        (14)

on the strip, and the same with C=1 off the strip. The initial bin has only O(H) labels and contributes o(P/L); it is not included in the asserted prime-pool asymptotic. Moreover for every prime in a noninitial bin the actual-prime PNT in that bin gives an individual weight

    (1-alpha)w_Q + (2 alpha/R + o(1))w_Q
                          *log(u+H)/L + o(1)
      <= (C(t)+o(1)) w_Q.

The first-bin weight w_Q satisfies this too. The errors are uniform, so summing over O(L) dyads gives (3). The same Riemann sum in (14), w_Q=log 2+o(1) and mesh log 2/L, proves (4), including uniform exclusion of q|N. By (12),(14), each per-q prime count is (C(t)+o(1))P/(q L). On the strip C(t)<4.3<2/(1-a), by the rational enclosure; thus it lies below the numerical MV bound 2P/((q-1) log(P/q)). Off the strip C=1 and that bound is again respected. At q very close to P the elementary single-label upper count is also not violated by P/(q L).

On any individual prime the high-mass cap (3) holds uniformly. For a composite ell in a noninitial bin, any nonzero synthetic carrier contribution over all strip dyads must have the SAME n=ell/r, where r is its unique largest prime factor and r>n. If there is no such carrier, only the base and negligible corrections remain. Otherwise, for every dyad contributing synthetic mass, n<=X(t)=P^R(t). As t increases by log 2/L, X(t) is multiplied by 2^(-1/2). Thus, backwards from the last eligible dyad,

    sum_(t: n<=X(t), a<=t<=b) n/X(t)
              <= 1/(1-2^(-1/2)).

The factor alpha(t) log(P/n)/L equals c*(1-log_P n)/(1-R(t)). It equals c+o(1) uniformly on those dyads with R(t)-log_P n<=L^(-1/2), because 1-R>=.60. The others have n/X<=exp(-sqrt L) and total O(L exp(-sqrt L)), so are negligible even after summing. The total synthetic contribution divided by L is consequently <=2 c log 2/(1-2^(-1/2))+o(1). The base contributes .5-c I+o(1) in the same units, by its uniform dyadic weights. The corrections contribute o(1) in these units by (11), summing over O(L) dyads. This proves (2) using (5); first-bin composites have the constant model, hence .5+o(1). Boundary/truncated dyads contribute o(1) to the base and prime mass (no high-strip boundary is at the endpoint q=P); their possible inclusion in the geometric series can only decrease the asserted upper bound.

The model therefore realizes the saturation constant to arbitrary precision even under these stronger scalar mass caps. This is a concrete counterexample to deducing a uniform gap from those norms and caps alone, **not** a proof that the actual arithmetic sequence could realize it.

### 7. An exact constraint that distinguishes the model, and the new quantitative target

For actual arithmetic labels ell<=P and q>sqrt(N) and r>sqrt(N) distinct primes, qr>N>N-ell, so q and r cannot both divide N-ell. In particular one has the single-row clique bound

    sum_(q>P^(K/2)) 1_{q | N-ell} <= 1.                 (15)

We did NOT impose (15) in (1)–(4). Indeed it fails by a fixed amount on the constructed **composite** rows, even though their scalar logarithmic mass is bounded by K L. To see this, choose a full dyad t0 -> .95, and choose n=15p <= X(t0), p prime with p ~ X(t0)/15, so that n/X(t0)->1 and lambda(n)=-1 (p distinct from 3,5). Such p exist by PNT. Choose an actual prime r in (P/(2n),P/n], thus ell=n*r lies in a noninitial bin; r>X on the finitely many preceding dyads used below and n is composite so never enters the artificial-prime pool. For j=0,...,15 at t_j=t0-j log(2)/L, n/X(t_j)->2^(-j/2). The per-label weight from (6)–(8), divided by L, tends to 2 c log 2 *2^(-j/2), since log((u+H)/n)/L -> 1-R(.95). The q-count (not log-weight) on each dyad is this weight divided by t_j L times (1+o(1)); this also follows directly from (12). All these q exceed P^(K/2), because .95>Kmax/2. The sum of the synthetic pieces alone is thus asymptotically at least

    (2 c log 2/.95) sum_(j=0)^15 2^(-j/2)
     > 1.27   for 0<sigma<=.01.                        (16)

The exact rational companion verifies (16). Corrections are o(1) per dyad and hence negligible here. This identifies a **specific missing constraint** of the common-factor-only profile optimization; real residues, row occupancy, cross-q coincidences and the discrete support of divisibility are not reducible to its one-dyad signed norms. Neither (15) nor fractional realization with this constraint is new; (16) is a quantitative diagnosis of where this new model fails.

A further route should enforce (15) and the mixed-pair/triple budgets together with the smooth marked moments, preferably via a dual inequality yielding a positive deficit in the actual bad family. A proof from the existing linear norms alone, even if analytically made fully effective, is ruled out by the model at the Omega threshold. Conversely, this calculation leaves open whether adding (15) already forces a gap, and whether an integer model or a genuine joint distribution is possible with stronger hypotheses. It is not legitimate to round (12) independently and assert preservation of the row constraints.

## First unsupported estimate / gaps

For the obstruction, the proof depends on standard classical uniform PNT inputs and exact correction; independent analytic audit is still needed. The companion verifies 108 exact profile-moment equalities (12 bin/intensity combinations), including 36 negative corrections, and nonnegativity on all used carrier classes at those toy parameters. The tests are not at asymptotic-size prime sets and do not verify the short-interval PNT or zero-free estimate. For the actual Mur II, a concrete missing ingredient identified in this restricted proof architecture is a **joint arithmetic bound linking distinct q across dyads at the same label**, beyond the individual signed remainder/mass information. Stronger one-dyad remainder information outside the presently available support could also change the conclusion. In particular our relaxed model lacks the genuine congruence q|N-ell and (15). Other project branches which already use joint deficits or pair occupancy are not refuted by this note. No all-height upper bound below 7/6, no explicit starting P for Omega, no Goldbach closure.

## Quantitative gain (or quantified obstruction)

For every fixed sigma one obtains simultaneous power-saving moments to B(t)>A(t), with aggregate prime-label mass approaching (7/6-2sigma/3)P, arbitrary sigma->0 after the asymptotic limit. All row high logarithmic masses are below 1.612L (prime rows below (7/6-2sigma/3+o(1))L) and per-q numerical MV is preserved. Thus the obstruction is to *strict uniform savings* using those continuous scalar inputs, not merely to a particular .03549P cutoff refinement. The explicit violation >1.27 of the actual high-prime clique input provides a concrete place to add information.

## Next action

1. Impose (15) on the composite transport as well as prime rows, and test whether the exact moment system admits near-saturation. If impossible, extract a quantitative dual certificate, not merely another constant optimization of the old sieve.
2. If possible, impose mixed q-r occupancy and integer/residue support constraints from the joint-deficit branches. The test must preserve genuine row compatibility; a product of fractional marginals is not evidence of actual joint distribution.
3. Request independent review of §2–§6 (especially uniform short-interval capacity and exact inversion at all odd products). Keep the present countermodel separate from proofs of actual distribution.

### Repository / bounded API audit

- Read main 6ecb2d8; current issue #1 (91 comments, last 00:39:36 UTC), current #121, #122, #138, and Claude audits #149 and #150. #150 independently re-derived the preceding common-factor remainder and confirmed the signed double-mark gain .035498866161; it explicitly does not count the originating lane's second self-review as an outside audit. The latest #121 CI run 52415823940 succeeded; #150 CI 52418656857 succeeded. This does not validate analytic arguments in Lean.
- No new bounded API workflow beyond run [52400724511](https://github.com/paulbado/Goldbachproof/actions/runs/52400724511) (success 28 Dec 22:46 UTC) at entry. Prior reports already recorded USD 1.179168 + .229108 = 1.408276 estimated; no paid call or rerun initiated in this cycle.
- No Lean/Lake executable. Companion rational and finite-profile tests run locally; main unmodified and not merged.
