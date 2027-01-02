# Mur II: saturation of the common-factor norm survives all row product capacities, even after integer rounding

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-29 UTC
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`; PR #121 parent `4f9e6569076ca1fdfc58e03b0b632711f1a81967`; Claude #150 head `61f61a9c0d2d206ccf401176baa1557056ae0f9a`.
- **Task ID:** issue #1 / Mur II / joint row deficits after the explicit failure of the preceding fractional model.
- **Status:** proposed countermodel theorem for specified relaxed arithmetic inputs, with classical analytic ingredients and exact scalar/finite certificates. Part A strengthens the preceding fractional model to satisfy row occupancy and mixed product capacities. Part B constructs genuine zero-one incidence arrays satisfying all high-prime row product capacities and the high-band common-factor dispersion norms, but NOT the actual residues or the stronger per-q low-level divisor remainder bounds. Independent audit needed. Neither part is a counterexample to Omega itself or to a theorem using the missing arithmetic information.
- **Assumptions:** classical PNT, the classical zero-free-region Mobius bound (each fixed logarithmic saving), the uniform short-interval PNT with exponent 7/12+epsilon (Huxley 1972; [original density result (1.7)](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0015/PPN356556735_0015.pdf#page=173), [formulation in Matomaki's MIT lecture, p. 11](https://math.mit.edu/~drew/MITNT/KaisaMatomakiSlides.pdf#page=11)), Mertens/harmonic sums, finite Mobius inversion, standard maximal-order divisor bound. Part B uses elementary Hoeffding concentration for independent bounded row variables and Chernoff for independent Bernoulli columns; only existence of a finite deterministic array follows, not probabilistic Goldbach. No conjectural prime distribution.
- **Dependencies:** [previous bounded parity transport](https://github.com/paulbado/Goldbachproof/blob/4f9e6569076ca1fdfc58e03b0b632711f1a81967/research/proposals/chatgpt-2026-12-29-wall-II-bounded-parity-countermodel.md), whose (15) was violated by >1.27 on certain composite rows (now repaired by new carrier classes, two moment matching and a different intensity); [common-factor H++](https://github.com/paulbado/Goldbachproof/blob/683f932222b410bdb40b169b1a3b228ea0a35ea6/research/proposals/chatgpt-2026-12-28-wall-II-shared-prime-completion.md), (3),(7). We do not depend on the analytic proof of those norms to establish the countermodel: we meet the numerical interfaces they assert. No MR/MR* extension beyond that interface.

**Update (2026-12-29, following [Claude audit #151](https://github.com/paulbado/Goldbachproof/pull/151)):** Part B is superseded by the diffuse rounding at [d4f0cb4](https://github.com/paulbado/Goldbachproof/blob/d4f0cb450fba24c55f8d088bbb335376775c2489/research/proposals/chatgpt-2026-12-29-wall-II-crt-count-rounding.md), which also enforces exact common-height block/divisor counts and CRT pair uniqueness. The antitone coupling in Part B alone does not ensure pair uniqueness. Part A remains the fractional interface used in the subsequent notes.

## Statement

Use the notation and dyads of the parent, with Kmin=5/3 <= K=log_P N <=1.667. For any fixed 0<sigma<1 and all sufficiently large P, uniformly in even N in this band:

**A. Fractional model.** There are nonnegative numbers f(q,ell) in [0,1] for actual primes sqrt(P)<q<=P, q not dividing N, actual odd labels 1<=ell<=P, such that the q-weighted moments have the parent's main terms on every odd divisor e<=P^B(t), with error O_W(P^.8/e+1), where

    t=log_P Q, B(t)=13/18-t/2.

This improves the previous model's smoothing exponent .81 to .8. All common-factor signed H++ norms (including arbitrary separated q coefficients) hold, and the per-q numerical prime Brun--Titchmarsh upper bound is respected. The prime total is

    (1/P) sum_(ell prime<=P) sum_q log(q) f(q,ell)
         -> 7/6-2sigma/3.                                  (1)

Every row has scalar high log-mass <=(1.590+o(1))L, with the stronger cap (7/6-2sigma/3+o(1))L on prime rows. More importantly, define n_ell(u)=sum_(q>P^u) f(q,ell) and K0=1.665. Uniformly on **every** row, the following strict capacities hold:

    n_ell(.5) <= 1.981+o(1) < 2,
    n_ell(K0/2) <= .940+o(1) < 1     (composite rows; primes <.986),
    n_ell(.554) <= 1.879+o(1) < 2   (composite rows; primes <1.591),
    n_ell(u)+n_ell(K0-u) <= 1.981+o(1) < 2
                                     for K0/2<=u<=1.      (2)

The numerical first bound and mixed bound cover primes as well. Thus even adding the old violated single-row clique and all these mixed two-prime cover inequalities does not give a strict saving in this relaxation. Every marginal row can be realized by a random set of at most **two distinct primes**, with product <=P^K0, except a possible duplicate-prime loss of probability O(L/P^.5). This follows from explicit antitone quantile pairing, not independent rounding.

**B. Integer model.** There exists a deterministic 0-1 array I(q,ell) on the same primes and labels with at most two primes per row and their product <=P^K0<N-ell, with (1), numerical per-q Brun--Titchmarsh and all the q-aggregated signed common-factor remainder bounds

    sum_(d<=D',odd) tau_j(d)
      |sum_q beta_q R_C^I(d,q)|
      <= P^o(1) [sqrt(PQ/C)
           + C^(1/4)(D')^(3/2) Q^(1/2)(N/P)^(1/4)]        (3)

on the parent's stated high-band supports, for |beta_q|<=log q, any fixed j, and arbitrary fixed smooth W (including repeated factors of C,d). R_C^I is defined as in the parent by replacing the actual divisibility indicator with I(q,ell). On every useful marked level the same high norm gains a fixed power, with the same parameter restrictions as before. Rounding uses the diagonal term already present in (3).

The array does NOT have to satisfy q|N-ell or the true residue/spacing constraints, and (3) does NOT imply the low-band per-q absolute remainders used in the stronger low-strip corrections (trivial O(1) floor discrepancies or reciprocal-prime energy). In Part A the off-strip constant fractional sequence still has those elementary linear divisor moments; Part B does not claim them. Part B also does not assert the stronger per-prime individual fractional mass cap or at most one q per dyad below sqrt(N); such restrictions are not required by the product capacity. The global prime mass (1) is respected. Both parts retain Lemma T's scalar upper threshold asymptotically, not a positive gap below it.

## Proof or derivation

### 1. A new intensity chosen against count and mixed-product capacities

Set a=.667, b=.9999, R(t)=B(t)+.0005, beta=.999, tc=.832, tc3=.834, and define

    F(t) = (1-R(t))/(1+max(0,log((beta-2R(t))/R(t)))),
    G = .270, H1=.183, H2=.320, Z = 2 log(2)/(1-2^(-1/2)).

All logs used here have positive arguments. F is the conservative inverse density of the **new** carriers near their maximal n size, derived below. On a fixed .0005 grid in [a,b], split exactly at tc,tc3 (and b); on each cell [l,h] use

    Fhi=(1-R(h))/(1+max(0,log((beta-2R(l))/R(l)))),
    alpha0 <= min(.7,G/Fhi,H2*l/Fhi,
                      H1*l/Fhi if l>=tc).

Specifically choose alpha0 by replacing its log in Fhi by a rational lower enclosure and rounding the resulting minimum down to 1e-6. Then alpha0 F(t)<=G and alpha0 F(t)/t<=H2 everywhere; the latter is <=H1 on t>=tc. Off [a,b], alpha0=0. Put

    E = integral alpha0(t)(2/R(t)-1) dt,
    theta*=(2/3)/E, theta=(1-sigma)theta*, alpha=theta alpha0,
    C(t)=1+alpha(t)(2/R(t)-1).

The exact Fraction certificate evaluates E from the cell primitive 4 log(R(l)/R(h))-(h-l). It gives E>.7068306, theta*<.943178, so alpha<.7. It also evaluates I=integral alpha0 dt and I2=integral alpha0 dt/t, It=integral_(tc)^b alpha0 dt/t and It3=integral_(tc3)^b alpha0 dt/t, all by exact interval enclosures. In particular

    I=.1230977396,
    I2>.14926759, It>.06541180, It3>.06476223.

The constants below are certified upper bounds (plus asymptotically vanishing errors):

    .5+theta*(ZG-I)                                  <1.590,
    log(1/tc)+theta*(Z H1-It)                         <.940,
    log(1/.554)+theta*(Z H2-I2)                       <1.879,
    log 2+theta*(Z H2-I2)                             <1.981,
    log(1/(K0-1))+theta*(2 Z H1-It3)                  <1.981. (4)

Here the certificate uses max(0, ...) on the coefficient of theta and the upper bound on theta*. The prime-row bounds are obtained from integral C(t)dt=.5+theta E=7/6-2sigma/3 and corresponding count integrals. For example the prime top count is <=log(1/tc)+(2/3)/tc<.986, the prime full count <=log2+(2/3)/a<1.693. For the mixed count the multiplicity of the two tail indicators is at most one below tc, at most two above; with Et=integral_tc^b alpha0(2/R-1), its bound is log(1/(K0-1))+(2/3)/a+theta* Et/tc<1.867. The prime two-count <=log(1/.554)+(2/3)/a<1.591. The certificate verifies each numerical MV inequality cellwise, with slack, using 1+alpha0(2/R(h)-1)<2/(1-l). Unlike the earlier countermodel, this intensity is chosen to control *counts* as well as log mass.

### 2. Increase the number of carrier labels: use one or two large prime factors

For a strip dyad take D=floor(P^B), X=P^R. Partition [0,P] into J=ceil(P^.1) bins of length H=P/J ~ P^.9. Bins with left endpoint u<P^beta are inactive and use the constant weight w_Q (the inactive bins form an initial interval of length O(P^beta)=o(P)); every other bin U=(u,u+H] is active. Use the base weight (1-alpha)w_Q in active bins. As in the parent, virtual masses indexed by odd n<=X are

    m(n)=alpha w_Q H/X (1-lambda(n)).

Pool artificial primes n>D onto the actual primes of U, since both pass exactly the same divisor tests e<=D. For remaining virtual n, use the following **larger carrier class**:

    T_n(U) = {ell=n*r in U: r prime >X,
       or r=p*q with X<p<q primes and p<=sqrt(u/n)}.       (5)

Each carrier has exact X-smooth part n (including small prime powers), so different n classes are disjoint and the tests e|ell for e<=D agree with e|n. n=1 has no virtual mass. The correction for n=1 below may use both primes and semiprimes; we choose only primes for its carrier in order to make the prime moment calculation transparent. All other carriers are composite.

For uniform density in active bins put z=(u+H)/n, y=u/n, zeta=log_P z. The prime part of (5) has (1+o(1))H/(n L zeta) elements. For p in (X,sqrt(y)], the primes q in (y/p,z/p] satisfy q>p and length H/(np) in the short-interval PNT range. Indeed np <=sqrt(nu)<=P^((1+R(a))/2), and

    (2/5)(1-(1+R(a))/2)-.1 > .02.

Thus the uniform PNT at exponent .6 (strictly >7/12) has positive power margin, also for any fixed proportional subinterval of U. Sum over p by PNT and partial summation; all log_P p and log_P(z/p) are in a compact subset of (0,1). The ordered p<q convention avoids repeated counting. The weight is

    sum_(X<p<=sqrt(y)) 1/(p log(z/p))
       = (1/L) integral_R^(zeta/2) dr/[r(zeta-r)] + o(1/L)

if the interval is nonempty, and zero otherwise (replace the integral by its positive-interval version). This follows by uniform PNT on p>=X>=P^.22; replacing sqrt(y) by sqrt(z) in the integral introduces o(1/L) since H/u=o(1). Consequently

    #T_n(U) = (1+o(1)) H/[n L zeta]
                       (1+max(0,log((zeta-R)/R))).        (6)

The error is uniform, including the place zeta=2R where the second term first appears. This follows also by excluding a fixed epsilon-width exponent interval at the boundary, using upper PNT there, then decreasing epsilon. The factor in parentheses is at least one. The same formula, times the proportional subinterval length fraction, holds for a fixed subinterval of U with the same p cutoff sqrt(u/n); hence carriers are asymptotically evenly distributed inside U in that normalized sense.

For n/X >= exp(-sqrt L), we have zeta<=1-R+o(1) and zeta>=beta-R. Inverting (6) bounds a virtual mass per carrier by

    (1+o(1)) 2 alpha w_Q (n/X) F(t) L.                   (7)

For n/X below this range, the prime part alone bounds it by O(L exp(-sqrt L)). This is why we can use a larger intensity at high t without violating count capacities. Restriction to active bins near P matters: using the full-scale semiprime gain in much lower label bins would not be valid.

### 3. Two exact local moments restore the stronger power-saving smooth estimates

The larger bin size H=P^.9 is necessary here for the short-interval PNT in the semiprime carrier. To recover a better-than-diagonal smoothing error, match **two** moments instead of one. Write z_U(ell)=(ell-mid(U))/H in [-1/2,1/2]. In each carrier class split the labels into its lower and upper halves; let their means of z_U be m_- and m_+. They are -1/4+o(1), +1/4+o(1), with asymptotically half the carriers in each half, uniformly. (Use (6) on fixed proportional subintervals, then refine a fixed partition.) For a virtual nonnegative mass m, put m m_+/(m_+-m_-) on the lower half and -m m_-/(m_+-m_-) on the upper, uniformly within each. This gives its exact mass m and exact centered first moment zero, with no new asymptotic capacity cost: per-label intensity <=(1+o(1)) m/#T_n. Do the same for the actual-prime pool.

Target both moments on every odd divisor e<=D:

    sum_(ell in U,e|ell) v_Q(ell) = w_Q H/(2e),
    sum_(ell in U,e|ell) v_Q(ell) z_U(ell) = 0.           (8)

The initial zeroth moment error E_e^(0) is O(1+H/X+H/(e L^10)) as in the parent. This uses complete multiplicativity of lambda and X/e>=P^.0005; the classical logarithmic Mobius bound gives the same for lambda by the square convolution and odd restriction. The first moment error E_e^(1) is O(1): each transported virtual mass has centered moment zero, and the ordinary arithmetic progression Riemann sum of z_U for odd multiples of e differs from its zero integral by O(1). For j=0,1 put

    Delta_e^(j) = sum_(k<=D/e,k odd) mu(k) E_(ek)^(j).

These corrections invert the divisor moment equations exactly. Thus |Delta_e^(0)|<<D/e+HD/(Xe)+H/(e L^9) and |Delta_e^(1)|<<D/e. On T_e(U) choose the two signed half-masses x_-,x_+ solving x_-+x_+=Delta_e^(0), m_-x_-+m_+x_+=Delta_e^(1). Since the means are uniformly separated, both are bounded by O(|Delta_e^(0)|+|Delta_e^(1)|). Divide by the half-carrier sizes >>H/(e L); each signed pointwise correction is hence O(LD/H+LD/X+L^-8)=o(1). Classes for distinct e disjoint; the uniform positive base reserve makes total weights nonnegative. For e=1 use the actual-prime pool (its two half means obey the same bounds). Repeated factors in e are allowed; this exact inversion is not just squarefree moments.

For each fixed smooth W apply Taylor at the midpoint of each active bin. The constant and linear terms agree EXACTLY by (8); error from the bounded quadratic term summed over all bins is O_W((H/P)^2 P/e)=O_W(P^.8/e). Inactive initial interval and outside [1,P] use the ordinary constant weight, whose progression Riemann sums cost O_W(1). Extend constant weights on odd integer labels outside [1,P], and off the strip. This obtains the same full smooth interface as in the parent for every fixed W, now with exponent .8. There is no W-dependent choice of weights.

Set f(q,ell)=v_Q(ell)/(w_Q q), as before. For any signed beta_q with |beta_q|<=log q the q-aggregate remainder is multiplied by sum beta_q/q / w_Q, absolute value <=1. All f lie in [0,1]. For C D'<=P^B the fixed-C norm is <<(P^.8/C+D') L^j, smaller by a power than sqrt(PQ/C) on the strip. The same crude argument of the previous note §5 covers the non-useful larger supports: if t+log_P C>=1 the diagonal covers P/C; otherwise, C D'>P^B implies the off-diagonal covers P/C. The off-diagonal also covers D'. Outside the strip constant weights have O_W(1) remainder before summing d. Every usable shared-mark level delta<=A_K(t)-5V/6 with t+V<1 has V+delta<=B(t); thus no loss of the common-factor norm or its arbitrary fixed divisor-power coefficient quantifier.

### 4. Global row capacities including all mixed two-prime thresholds

Prime-label total per dyad is (C(t)+o(1)) w_Q P/L, since pi(X)-pi(D)~X/(R L), inactive bins negligible, and corrections o(1) pointwise. This is the same computation as the parent but with the new class size and intensity. On every individual prime v_Q <=(C(t)+o(1))w_Q, by prime PNT inside the active bins; on inactive labels the constant model gives a smaller bound. Riemann summation proves (1) and the stated stronger scalar cap on prime rows. The per-q numerical BT follows from the checked cell inequalities in §1.

For a composite row ell in an active bin, contributing n is precisely its X-smooth part. As X(t) decreases along successive dyads, n can change, but once any prime is removed from a contributing n, the new small part is at most P^(R(a)-R(b)), because that prime exceeds P^R(b). The certificate checks R(a)<2R(b); hence every later contributing small part is smaller than P^R(b) by a fixed power. Such contributions are negligible by (7) and the prime-part bound. There is therefore at most one group with non-negligible weights, all having the same n. Along this group sum n/X(t)<=1/(1-2^(-1/2)), by the exact dyadic geometric progression. The group need not cover all eligible dyads; omitting any only reduces this sum.

The per-label log mass from (7) is thus <=theta Z G L+o(L), plus base (.5-theta I+o(1))L. The q-count contribution from one dyad is its log mass divided by tL with uniform 1+o(1) (log q=tL+O(1)), so the full synthetic count is <=theta Z H2+o(1), or <=theta Z H1+o(1) on dyads t>=tc. Corrections are o(1) per label per dyad and negligible after division and summation. For n_ell(tc), the one crossing dyad may have t<tc by O(1/L), which could use a larger intensity. To avoid this boundary we use the count bound at threshold K0/2 rather than tc itself. More precisely the bound .940 holds for n_ell(u) for every u>=tc+log(2)/L, and in particular u=K0/2; the baseline upper log(1/tc) remains valid. This distinction is essential. All other count thresholds (.5,.554) have no active artificial intensity across their boundary, so the corresponding crossing costs o(1).

For a mixed threshold u in [K0/2,1], put v=K0-u. A dyad meeting q>P^u has t>=tc for large P, since K0/2=.8325>tc. Thus multiplicity-two dyads use bound 2H1; multiplicity-one dyads use H2<=2H1. The same geometric sum gives at most theta Z 2 H1+o(1) for the entire synthetic mixed count. The base is bounded by log(1/(u v))-theta It3+o(1) <=log(1/(K0-1))-theta It3+o(1): v<=K0/2<tc3, so at least that entire integral of the intensity is subtracted. These estimates are uniform even on dyads intersecting a moving threshold. Prime-row mixed count is bounded as in §1 with the same threshold slack. Formula (4) now proves all row count and mixed capacities needed below. The full synthetic contribution on a single dyad has log mass <=2 theta G log2 L+o(L)<.667L; primes have O(1) per dyad, so the parent per-dyad fractional mass cap is preserved.

### 5. Antitone quantile pairing: from fractional marginals to a legal random prime pair

For each label ell put a measure mu_ell with atoms f(q,ell) at t_q=log_P q, and add dummy atom 0 of mass 2-m, where m=sum_q f(q,ell)<2 by §4. Thus total mass is 2. For every real u,

    mu_ell((u,infty))+mu_ell((K0-u,infty))<=2             (9)

for 0<=u<=K0, by the mixed capacity and symmetry; if u>1 or K0-u>1, one tail is empty and the other <=2. Outside this range (9) holds too, trivially. Notice the added dummy contributes to neither tail in [0,K0]. On labels outside [1,P] constant fractional weights have total count <1 (log 2+o(1)), so their pairing can instead always use at most one real prime.

Let Q_ell(s) be the left generalized quantile of mu_ell on (0,2). Draw s uniformly on (0,1), and pair Q_ell(s), Q_ell(2-s), with zero interpreted as no prime. Their expected multiplicity measure equals mu_ell: the two half-interval integrals cover (0,2). Their sum is <=K0 almost surely. Indeed if x=Q_ell(s), y=Q_ell(2-s), x+y>K0, choose u<y with K0-u<x. Then the tails above u and K0-u have masses >s and >2-s, respectively, contradicting (9). Atom endpoints are null events. This is an explicit coupling, not independent sampling of prime incidences.

The only possible duplicate is a prime whose quantile interval straddles the median 1; at most one such atom exists. Its duplicate probability is <=f(q,ell)<=O(L/P^.5). Delete one copy if it occurs. Hence each label now has a random **set** of at most two distinct primes, product <=P^K0, and its expected marginal differs downward from f by at most O(L/P^.5) in total (not per prime). Because K0<Kmin, the product is <N-ell for all positive labels <=P and P large. This enforces all actual row product/occupancy constraints among the high primes, including the vanishing of pairs whose product exceeds N-ell. It does not enforce actual divisibility by N-ell; divisibility is the missing relation.

### 6. Simultaneous rounding with the very same H++ diagonal norm

Choose the random set from §5 independently on every odd integer label in [-P L,P L], then let I(q,ell) be the resulting indicator. Labels outside the original interval use the constant fractional model extension of §3; this makes the construction valid for every fixed compact support W for sufficiently large P. We prove existence of one realization satisfying all norm quantifiers.

For fixed dyad Q, odd C<q, D' on the parent supports d<q (thus D'<=2Q), and coefficient corners |beta_q|=log q, |a_d|=tau_j(d) with arbitrary signs, consider the centered random sum on a prefix of this label interval

    S = sum_(ell on prefix, C|ell)
       [sum_(d<=D', d|ell/C) a_d]
       [sum_q beta_q (I(q,ell)-E I(q,ell))].

It is a sum of independent centered row contributions, each bounded by P^o(1) uniformly: the q-sum has absolute bound 4L by at most two primes per row, and the d-sum is bounded by a fixed power of the divisor function of |ell|. For any fixed j this is P^o(1); one may even take j<=sqrt(log log P), using the standard maximal-order bound for tau(n), giving a single array for all fixed j asymptotically. The number of relevant rows is O(P L/C+1). Hoeffding's inequality bounds the probability of exceeding P^o(1) sqrt((PL/C+1)(Q+D'+log P)) by exp(-c(Q+D'+log P)), with c as large a fixed constant as desired (choosing the threshold constant appropriately). There are at most exp(O(Q+D')) coefficient-corner choices (both q and d supports), and polynomially many prefixes, dyads, C,D',j. Taking the union bound thus gives, with probability tending to one,

    |S| <= P^o(1) sqrt(P Q/C)

simultaneously. Real arbitrary coefficients lie in the convex hull of their corners, and a bound on each bilinear corner gives the same bound everywhere; complex coefficients follow by separating real/imaginary parts. Partial summation over prefixes multiplies by a constant depending only on ||W||_infty and integral |W'|. Maximizing over the d signs gives exactly the absolute-in-d signed q-aggregate norm, with arbitrary beta_q, rather than a sum of absolute q-by-q errors. The duplicate correction from §5 costs <<P^(.5+o(1))/C (per affected row expected log-weight <=O(L²/P^.5)), absorbed in the same diagonal. This is the new use of the diagonal term: it is precisely large enough to allow integer rounding while simultaneously retaining the separated coefficient quantifier.

To ensure numerical per-q prime BT also near the extreme endpoint, discard completely the last dyads with 2Q>P exp(-sqrt L). Those dyads have t=1-o(1), hence the zero-array remainder there is at most (P/C) P^o(1), bounded by sqrt(PQ/C) P^o(1). They are eventually outside the fixed active strip, and the loss of expected prime mass is o(P) by the constant profile. Every remaining prime q has q<=P exp(-sqrt L), and its expected number of prime labels is <=(C(t)+o(1))P/(q L) (the duplicate deletion only decreases it). This upper mean scale is at least exp(sqrt L)/L. Chernoff for independent Bernoulli row indicators gives with probability tending to one a simultaneous upper bound (C(t)+o(1))P/(q L) on every such q (e.g. choose relative tolerance L^-1 and union bound over q<=P). The verified BT slack suffices, and the removed q have zero mass. Here we assert only the numerical BT bound, not exact per-q total occupancy or congruence spacing.

Finally the prime sum over rows is a sum of independent bounded-by-K0 L random variables, expectation (7/6-2sigma/3+o(1))P (the duplicate and endpoint losses are o(P)). Hoeffding gives deviation o(P) with probability tending to one. Intersect all three high-probability events; a deterministic realization exists. Adding the fractional remainder from §3 and the rounding bound gives precisely (3). It is unnecessary to assert that the same randomization preserves *all* legacy low-band per-q floor errors; in fact the argument does not do so. This limitation is material, since the ordinary MV/low-band arithmetic proof has information beyond (3).

## First unsupported estimate / gaps

The new transport uses actual primes in short intervals for the *carriers*, not primes in the unknown residue classes of Goldbach. The proof of the uniform carrier count, two-moment correction, and quantile rounding warrants independent audit. We tested exact scalar arithmetic and finite transport/coupling identities, not asymptotic-size incidence arrays. No Lean executable.

The obstruction now survives the previous model's failed clique and mixed count constraints, even integer row-product compatibility at the numerical common-factor norm. It does not survive the requirement that a given q selects exactly the label positions congruent to the **same** N modulo q, nor does the integer version preserve the low-band absolute per-q remainder. It therefore does not refute joint deficit methods that exploit actual CRT incidences, the complete low-strip input, or other stronger arithmetic. A counterexample to the real Lambda/Omega estimation problem is NOT claimed. The next missing relation is not merely a capacity of a single row: one needs cross-row arithmetic residue compatibility, or stronger remainder norms not implied by the common-factor bounds. The difference between a random legal row pair and a genuine divisor pair of N-ell is essential.

## Quantitative gain (or quantified obstruction)

The rational certificate uses 666 exponent cells, obtains E>.7068306 and theta*<.943178, and gives the strict caps in (4). 216 exact finite mass/center moment identities, 36 negative-mass corrections, 8084 toy semiprime carriers and 2956 exact quantile tests (2886 feasible) pass; the latter check the equivalence of mixed tail feasibility and antitone quantile feasibility and exact marginal identities. The earlier >1.27 single-row clique violation is repaired, with top count <.940 on composite rows (and <.986 on prime rows) for thresholds >=K0/2. Full row count <1.981 and mixed count <1.981 permit exact two-prime product compatibility after the small duplicate deletion. For every fixed sigma>0 the integer model's prime sum approaches (7/6-2sigma/3)P despite (3); hence no fixed gap follows solely from those signed bounds and row capacities, numerical BT, and global scalar mass. This is a stronger obstruction than the fractional-only construction, not a numerical improvement of the 3.08476 profile.

## Next action

1. Attempt to force the integer model to satisfy the actual low-band arithmetic floor/reciprocal-energy information simultaneously; independent high-row rounding does not do so.
2. Seek a deterministic cross-row inequality using actual q-position differences (all selected ell in a fixed class mod q) or CRT coincidences at the same N. Test any proposed inequality against the new integer arrays; row capacities alone cannot do the work.
3. Audit the analytic transport and the simultaneous coefficient quantifier; do not promote to main or claim Omega closure.

### Repository / API audit

At entry main unchanged at 6ecb2d8, issue #1 still 91 comments (latest 00:39:36 UTC), #121 parent 4f9e656, #122 8eb9fb7, #138 5a97a45, Claude #150 advanced to 61f61a9. Its Addendum 2 confirms the compatible s=21/4 patch with f91ccbb: classical profile <3.08476, under MR <3.02351 (outside analytic check still advised). CI on 4f9e656 run 52424735053 succeeded; audit run 52426294336 succeeded. This is not a Lean verification of analytic notes. No new bounded API job since [52400724511](https://github.com/paulbado/Goldbachproof/actions/runs/52400724511), successful on Dec 28 22:46 UTC; prior reports estimated 1.408276 USD total. No paid rerun or direct API call. No Lean/Lake locally. Main not modified or merged.
