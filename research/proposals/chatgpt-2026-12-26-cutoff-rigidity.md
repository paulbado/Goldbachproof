# Mur II: cutoff rigidity of joint composite deficits and an unconditional reduction with a finite cutoff at Ω=31

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / Lemma Ω / uniform joint composite deficits
- **Status:** proposed proof for independent review, using only classical analytic inputs. A new quantitative necessary condition and sufficient reduction, not a proof of the requisite signed deficit estimate or of Mur II.
- **Assumptions:** PNT, reciprocal-prime Mertens and ordinary Mertens product; dimension-one Jurkat–Richert linear sieve (Ford, [Sieve methods notes VII, Theorem LS and (7.3)](https://ford126.web.illinois.edu/Sieve_methods_notes_part6.pdf), upper/lower remainders); Brun–Titchmarsh (Montgomery–Vaughan); standard Bombieri–Vinogradov for the bad-family implication only. The switched endpoint is Theorem S of the base repository, using Halberstam–Richert, *Sieve Methods*, Theorem 5.7 (two linear forms), and the explicit singular-series average in that note. No Pouly moment, FA/F, AP2/AP3, unproved prime-distribution hypothesis or assumption of randomness.
- **Dependencies:** [switched-sieve.md §1](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/docs/switched-sieve.md), [distribution-profile.md §1](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/docs/distribution-profile.md); [#115](https://github.com/paulbado/Goldbachproof/pull/115) for the original two/three-prime correction, and [#122](https://github.com/paulbado/Goldbachproof/pull/122) for the latest different-cutoff result. The construction below changes BOTH the cutoff and the set of labels and does not add savings to those PRs.

## Statement

Let P tend to infinity through primes, L=log P, and N even, P^(5/3)<=N<=P^1.667. Write K=log N/L. Retain full dyads (Q,2Q], Q=P/2^j, contained in [P^(.5001),P^(.9999)]. Set

    t=log Q/L, lambda(t)=1-t-.00005,
    u_s(t)=lambda(t)/s, z_s=P^u_s(t), w_Q=sum_(q in dyad prime) log(q)/q,

for any fixed real s>=9. Let B_{s,j}(Q) be the actual odd labels 3<=ell<=P with Omega(ell)=j, counting multiplicities, and all prime factors >z_s. Define

    C_{s,J}(N)=sum_Q sum_(q in dyad prime) log q
                          sum_(ell in union_(2<=j<=J) B_{s,j}(Q)) 1_(q|N-ell),
    M_{s,J}(P)=sum_Q w_Q sum_(2<=j<=J) |B_{s,j}(Q)|,
    D_{s,J}(N)=M_{s,J}(P)-C_{s,J}(N).

J=infinity means ALL composite rough labels, a finite sum for each P. Define Sigma_R(N) as the log-q-weighted prime-label incidences on the retained dyads; M_pi(P)=sum_Q w_Q (pi(P)-1).

**Cutoff rigidity (actual congruences):** for any fixed s>=9,

    |D_{s,infinity}(N) - (Sigma_R(N)-M_pi(P))|
       <= [2 rho(s-1) log(.49985/.00005)+o(1)] P,             (A)

where rho denotes Dickman's function. In particular the right side is <(.00046+o(1))P, uniformly in N. For any two fixed s,s'>=9,

    |D_{s,infinity}(N)-D_{s',infinity}(N)| <(.00092+o(1))P.    (B)

Thus decreasing the roughness cutoff past this scale, i.e. adding even more rough composite labels, introduces almost exactly their reference mass, not a new large uniform correction. This is a control of the difference of **actual** counts at two cutoffs, not the unchanged-level cancellation of main terms in #115 §4.

**Finite reduction:** at s=9 the following hold simultaneously:

    Sigma_large(N) <= .50866 P + D_{9,31}(N) + o(P),         (C)
    |D_{9,45}(N)-(Sigma_R(N)-M_pi(P))| <= (.000462+o(1))P.    (D)

Hence on a BadFamily (all prime factors of every N-ell, ell odd prime<=P, are <=P),

    D_{9,31}(N) > .658 P,    D_{9,45}(N) > .6587 P             (E)

for all sufficiently large P, with no exceptional heights. More precisely for a BadFamily

    (K-1-.0079-o(1))P <= D_{s,infinity}(N)
         <= (K-1+.00066+o(1))P                               (F)

for each fixed s>=9. A uniform upper bound D_{9,31}(N)<=.657P on ALL even N in this band suffices for Lemma Ω on this band, with strict room. The finite 31-layer target is DIFFERENT from the #122 2/3-label correction; the numerical margins of those targets are not directly comparable. At least one j in 2..31 of every BadFamily has a deficit (its own M minus C) greater than .658P/30.

## Proof or derivation

### 1. A common, unconditional upper and lower sieve bracket

For q prime in a retained dyad, odd squarefree d<=D=P^lambda supported on odd primes <=z_s, count odd labels ell in [1,P] with d|ell and q|N-ell. We have d<q, so exact CRT gives

    A_q(d)=P/(2qd)+O(1)

with an absolute error <=1, even if q divides N. Compare the entire odd interval [1,P] with count A_*(d)=P/(2d)+O(1). The latter multiplied by w_Q has the same main term as the aggregate of the A_q weighted by log q. Both have density 1/d on odd prime divisors. The dimension-one hypothesis follows from Mertens with the prime 2 omitted; V(z_s)=(2 e^(-gamma)+o(1))/(u_s L). The usual upper and lower linear sieve of level floor(D) has respective coefficients F(s)+o(1), f(s)+o(1), since log floor(D)/log z_s=s+o(1) uniformly. The remainders for the aggregate cost O(D sum_q log q) << D Q = P^(1-.00005), negligible compared with P/L. Equivalently apply the sieve individually for each q and sum the inequalities with positive log q weights; no weighted-sequence extension is required. The comparison interval error after multiplication by w_Q is O(w_Q D), also negligible. These estimates remain valid with divisor-power logarithmic losses, if using a sieve formulation with such weights.

Let R_s(Q) contain all odd rough labels including 1, A_s(Q,N) their genuine weighted incidence. Both A_s(Q,N) and w_Q |R_s(Q)| are between the same two bounds with leading terms

    (P w_Q/L) e^(-gamma) f(s)/u_s,  (P w_Q/L) e^(-gamma) F(s)/u_s.

Therefore their difference in absolute value is <=(P w_Q/L)[e^(-gamma)(F(s)-f(s))/u_s+o(1)] on each dyad, uniformly in q-scale and N. The lower limit lambda>=.00005 is fixed; all implied sieve constants may depend on s.

For the exact width use H(s)=s(F(s)-f(s))/(2 e^gamma). From the classical delay equations (7.3), H(s)=1 on [1,2] and H'(s)=-H(s-1)/(s-1) for s>2. Consequently H(s)=rho(s-1), NOT rho(s), with rho(v)=1 for 0<=v<=1 and v rho'(v)=-rho(v-1). This also derives the normalization without assuming an asymptotic for Buchstab's function. Dickman's integral recurrence v rho(v)=integral_(v-1)^v rho(y)dy follows by differentiating and matching v=1. Positivity and monotonicity follow by this recurrence (no first zero, and then the differential equation). Hence rho(m)<=rho(m-1)/m for integer m>=2, so rho(s-1)<=1/8! at s>=9.

The resulting dyad-local width is

    (P w_Q/L) [2 rho(s-1)/lambda(t)+o(1)].                  (1)

Sum the full dyads, using w_Q=log 2+o(1) uniformly and mesh log 2/L. The normalized width is 2 rho(s-1) integral_.5001^.9999 dt/lambda(t). Its bound by .000456847239 is certified in the companion using rational log enclosures. No asymptotic comparison between the actual primes and a conjectural mean is used.

The rough labels partition exactly into 1, primes >z_s, and the indicated composite labels. Primes <=z_s omitted in the rough count are at most P^(.49985/9); each ell has total log-q-weight of at most log(N-ell)<=K L, so their aggregate cost is o(P), for ALL N. Their comparison cost in M_pi is also o(P), since sum_Q w_Q=O(L). The label 1 similarly costs O(L). Thus the difference bounded in (1), summed in Q, is Sigma_R(N)-M_pi(P)-D_{s,infinity}(N)+o(P). This proves (A), and the triangle inequality proves (B). For s'>s, (B) says that even the shell of composite labels gained when moving from z_s to z_s' has discrepancy at most .00092P+o(P). The bound is not a statement of small deficit at either individual cutoff.

### 2. A rigorously bounded finite number of layers

At s=9, u(t) lies in [.00005/9,.49985/9]. For a fixed j>=2 let b_j(u) denote the normalized PNT coefficient for labels <=P with exactly j factors and least factor >P^u. The precise expression is the ordered simplex

    b_j(u)=(1/j!) integral_(v_1,...,v_(j-1)>=u, sum v_i<=1-u)
                    dv_1 ... dv_(j-1) / (v_1 ... v_(j-1) (1-sum v_i)).

For j u>=1 set b_j=0 (the simplex has zero volume at equality). To justify this uniform asymptotic, count ordered prime tuples and apply PNT to the last prime with upper endpoint P/(p_1...p_(j-1)), whenever the upper endpoint is >=P^u. The subtracted lower endpoint pi(P^u) contributes O(P/L^2): the number of ordered (j-1)-tuples with product <=P^(1-u) is O_j(P^(1-u)/L) by PNT for one factor at least P^u and reciprocal summation over the others (if the tuple support is empty the bound is automatic). Implicit constants can depend on the fixed positive minimum u. Uniform PNT and reciprocal-prime Mertens on fixed exponent meshes then give the displayed integral, with boundary cells of vanishing volume as the mesh is refined. Denominators on the retained simplex are bounded away from zero. Repeated primes account for at most O_j(P/P^u) labels, hence o(P/L), even after multiplying by the bounded ordering multiplicity. This proves the formula, including uniformity on the compact u-range. The maximal possible j is at most 180000, a FIXED finite integer; no estimate with an order growing in P is needed.

Partition the simplex by which of the j coordinates (including v_j=1-sum v_i) is largest. Its exponent is >=1/j. With symmetry eliminate that coordinate and enlarge the other intervals to [u,1]. This gives the simple nonnegative bound

    b_j(u) <= j/(j-1)! [log(1/u)]^(j-1).                  (2)

Indeed the integral of each of the j choices is at most j times the product of j-1 reciprocal integrals. Changing the eliminated coordinate preserves the simplex coordinate volume, by the absolute Jacobian 1. For A=log(1/u) and j>=m, the ratio of successive upper terms is (j+1)A/j^2 <=(m+1)A/m^2, so for that ratio <1,

    sum_(j>=m) b_j(u) <= H_m(A):=
       [m A^(m-1)/(m-1)!] / [1-(m+1)A/m^2].              (3)

The companion bounds the integral of H_32(log(9/lambda(t))) by .000686608090 (rounded upper certificate, strict <.00072). It partitions the lambda interval geometrically with ratio <=1.01, evaluates log at the lower lambda endpoint with rational upper rounding, and sums the upper rectangles. PNT/Riemann summation gives

    M_(9,infinity)(P)-M_(9,31)(P) <= (.00072+o(1))P.

The corresponding ACTUAL tail is nonnegative; it need not have the same small bound, and is not discarded in an invalid two-sided approximation. In particular

    D_(9,infinity) <= D_(9,31)+(.00072+o(1))P.              (4)

A slightly larger finite truncation also controls the true tail. All labels in it have least prime >P^(.00005/9) and Omega>=46, regardless of the dyad. Their total number is bounded by (P/L)[H_46(log 180000)+o(1)]. Each contributes at most K L across all dyads from the product of the distinct factors q|N-ell. Its total genuine tail is thus <=(Kmax H_46(log 180000)+o(1))P; the reference tail is <=(.5 H_46(log 180000)+o(1))P. The rational certificate bounds the first (larger) constant by .000005. Since both tails are nonnegative their difference is bounded by their maximum, proving (D) from (A). This uses the actual integer divisibility of N-ell, not merely the mean model.

### 3. Endpoints, bad-family saturation, exact constants

By PNT,

    M_pi(P)=(.4998+o(1))P.

The full dyads miss only the two exponent endpoints and at most O(1) additional partial dyads. The latter cost O(P/L) by Brun–Titchmarsh on the compact boundary strips; alternatively slightly enlarge the omitted exponent strips, pass to the limit, then shrink them. For the bottom strip sqrt(P)<q<=P^.5001, BT and Mertens give <=(2 log(.5/.4999)+o(1))P; primes q|N give O(L) weight since at most the label q can occur. For q>P^.9999 the base-note switched Theorem S is uniform: K<=1.667 and 1+.9999-K>=.3329. Its coefficient is at most 8*.0001/(.333*.3329). For clarity this classical endpoint follows by putting N-ell=bq and bounding q and N-bq prime in the interval of length P/b by the two-form Selberg bound with coefficient 8. The singular series averaged over b coprime to 2N has coefficient 1, since its Euler factors for primes dividing N cancel against phi(2N)/(2N); partial summation of P/[b log^2(P/b)] gives exactly the displayed reciprocal difference after multiplication by log P. See the base note for the explicit uniform error. Thus the two endpoint costs together are <(.007617+o(1))P.

Combining M_pi, (A), (4), and the endpoints, the coefficient in (C) is bounded by

    .4998 + .000456847239 + .000686608090
           + .000400040006 + .007216588774 < .50866.

All narrow constants here are absolute asymptotic coefficients certified by the script; no effective P cutoff is claimed.

For a BadFamily, summing log(N-ell) over odd prime labels gives (K+o(1))P, and it equals the weighted full prime-power incidence because every prime divisor is <=P. The small prime base mass through sqrt(P) is (.5+o(1))P uniformly: use BV up to P^.5/L^B, Mertens sum log q/(q-1), and BT for the remaining log-log-width strip; q|N contributes at most log N. All powers of exponent >=2 cost o(P) together. For powers <=sqrt(P), BT gives O(P/L) by convergence of sum log q/phi(q^a), a>=2 (non-reduced residues only have the prime label q). For powers >sqrt(P), use P/q^a+1; the weighted reciprocal tail is o(P), and the sum of rounding weights over prime powers <=N, a>=2 is O(P^(K/2) L²)=o(P). The upper range K<2 is needed for this argument. Thus Sigma_large(N)=(K-.5+o(1))P on a BadFamily, all N, not merely almost all. Applying (C) gives the first (E) because 7/6-.50866>.658. For the larger truncation apply (D) instead, with the same endpoint budget; the certificate gives 7/6-(.4998+endpoint costs+the two-sided error)>.6587. The bounds for the ALL-composite deficit (F) follow similarly by using zero as the lower endpoint cost and its explicit upper bound for the opposite direction.

The sufficient condition in the statement follows because .50866+.657=1.16566<7/6. It excludes no height unless the proposed uniform upper bound on D has actually been established.

### 4. Extension to the complementary compact band

There is a qualitative parameterized version independent of 1.667. For any fixed epsilon>0 and eta>0 with the band nonempty, take K<=2-epsilon, choose a fixed endpoint deletion tau>0 so small that 2 log(.5/(.5-tau))+8 tau/[epsilon(epsilon-tau)]<eta/3, and set lambda(t)=1-t-tau/2. Pick a fixed integer s with 2 rho(s-1) log((.5-3tau/2)/(tau/2))<eta/3, possible by the factorial bound. Finally choose a fixed J large enough that the upper bound (3) with m=J+1 and A=log(2s/tau) is <eta/6; if necessary increase J to exceed the finite possible number of factors. By the product of the distinct q factors, the actual and reference tails are each <=(2 H_m(A)+o(1))P. The proof above gives an absolute upper for Sigma_large of (.5+eta)P+D_(s,J)(N)+o(P) and the corresponding necessary deficit >=(K-1-eta-o(1))P on every BadFamily on that compact band. Parameters may deteriorate as epsilon ->0; this is NOT uniform up to the square or beyond it.

## First unsupported estimate / gaps

The needed uniform upper bound for D_(9,31)(N) at actual congruences, or any alternative signed deficit bound strong enough in the parameterized form, is open. Cutoff rigidity does not itself break parity or show a defect is unlikely at a single bad height. It says extending the cutoff further cannot yield a large extra correction from the added labels alone. The target is not the previous C2+C3, and the stronger necessary numerical deficit is accompanied by more label layers and a much smaller cutoff; it is not evidence that Goldbach is closer to resolution in a quantitative distance sense. The proof uses standard sieve inputs and the base switched estimate; independent human review and effectivity are still needed. No extrapolation to the neighbourhood of P² or the complementary range beyond P². Lean/Lake are not executable locally. The companion verifies the scalar bounds with rational calculations and 96,640 exact finite congruence count checks, not the analytic theorem in Lean. No paid API calls or reruns; no modification of main.

## Quantitative gain (or quantified obstruction)

A new unconditional-information reduction at the actual height, using only classical small-divisor remainders: >.658P deficit on 30 specified label layers, or >.6587P on 44 layers, on every hypothetical critical-band BadFamily. The 44-layer deficit approximates the genuine prime surplus uniformly to .000462P, and all-composite cutoff changes past s=9 change the signed deficit by at most .00092P. Contrast #122's conditional .0557P necessary deficit at a larger cutoff on only two layers; no addition or direct comparison of the two corrections is justified. This quantifies why simply adding smaller roughness cutoffs to a composite-subtraction method cannot supply the missing pointwise gain.

## Next action

Attack the signed finite-layer deficit D_(9,31) at a single height, retaining the dependence on q and the actual multiplicative decomposition of ell. In particular, estimate the joint contribution of the individual layers where deficit is large, rather than extrapolating either a generic-height mean or a lower sieve on the newly added shell. The finite-layer inequality (C), rather than the cutoff-rigidity estimate, requires the missing analytic input.
