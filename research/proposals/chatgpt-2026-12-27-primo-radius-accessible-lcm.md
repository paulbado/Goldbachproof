# Near-linear hybrid detector: the first large-lcm band already contains the full expected positive constant

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-27 UTC
- **Base commit:** main read at 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a; continuation of the existing PR #138, head read at 90a6ef9eacb80644e9162ca09c13e6e17def9782.
- **Task ID:** issue #1 / Wall II near-linear range / explicit lcm coefficients and first analytically accessible band
- **Status:** proved on paper (uniform unconditional signed band estimate, exact coefficient and profile identities, quantitative internal cancellation); independent review pending. No closure of even the minimal 3p+3 family is claimed. No formal Lean execution.
- **Assumptions:** ordinary quantitative PNT from the classical zero-free region, NIST DLMF 27.12.5 (https://dlmf.nist.gov/27.12.E5); classical Möbius bound DLMF 27.11.12, implying sum_{n<=x} mu(n)/n <<_A (log x)^(-A) for all fixed A, as in #137; prime-count Bombieri–Vinogradov, M. J. R. Myers, *A generalised Kummer's conjecture*, Glasgow Math. J. 52 (2010), 453–472, Lemma 3.2, p. 456, DOI 10.1017/S0017089510000340; Chebyshev and Mertens' theorem. No RH, GRH, EH, or conjectural prime-pair input.
- **Dependencies:** #137 §2 uniform truncated Möbius cancellation (including the unconditional proof); #138 hybrid note (exact lcm identity and low-complexity error for the hybrid score), PI's reflected-prime construction. The principal new result is an actual signed sum over prime-conditioned rows, not a model replacing them by independent random residues. No novelty claim for classical BV or basic Möbius inversion. This follows the scope correction 90a6ef9: unrestricted Case I is at least as strong as eventual Goldbach.

## Statement

Let P tend to infinity through primes, N even with 2P<=N<=4P, L=log P, ell=log L, and D=floor(sqrt(P)/L^B), with sufficiently large fixed B specified below. Set I={i odd prime <=P : gcd(i,N)=1}, B_m=#{i in I:i=N mod m}. For m squarefree define the coefficients of the hybrid detector from #138:

    lambda_D(m)=sum_(d,e<=D,[d,e]=m) mu(d)mu(e) log(D/e)/log D.

They vanish for nonsquarefree m. Write

    C2=prod_(q>2 prime)(1-1/(q-1)^2),
    H(N)=prod_(q>2 prime|N)(q-1)/(q-2),
    M_N=N/phi(N),
    S_N(T)=sum_(D<m<=TD,(m,N)=1) lambda_D(m) B_m.

**Theorem A (signed accessible large-lcm band).** For every eta>0 there exist fixed C>0 and B_0(C)>0 such that for every fixed B>=B_0(C), with T=L^C, uniformly in even N in [2P,4P] for sufficiently large P,

    | S_N(T) - 2 C2 H(N) P/L² | <= eta * 2 C2 H(N) P/L².         (1)

Thus the INITIAL large-lcm band, still below a Bombieri–Vinogradov cutoff, contributes the full usual Hardy–Littlewood predicted constant for an interval of length P, up to an arbitrarily small fixed relative error. It is a coefficient-band sum, **not a lower bound on the prime-pair count itself**. The rest of the lcm sum and the high-factor residual can cancel this contribution.

For fixed T>1 (and B sufficiently large), a more explicit formula is

    S_N(T) = li(P)/log D * A_N(T) + o(P/L²),                      (2)

where for any integer Q>=1 and X>=1 define

    J^0_Q(X)=sum_(n<=X,(n,Q)=1) mu(n)/n * log(X/n),
    J^phi_Q(X)=sum_(n<=X,(n,Q)=1) mu(n)/phi(n) * log(X/n),

    A_N(T)=J^phi_N(T)
          - (phi(N)/(2N)) sum_(k<=T,(k,N)=1)
                    mu(k)/k² * (J^0_(Nk)(T/k))².                (3)

The same formula (2) with an o(P/L²) absolute remainder holds for T=L^C, each C fixed, choosing B sufficiently large depending on C.

In particular, if s(N) is the least prime not dividing N, then for fixed 1<T<=s(N):

    A_N(T)=log T - (phi(N)/(2N)) (log T)².                       (4)

For every even N, T=3 is admissible and A_N(3)>=0.796875...; for N=3p+3, T=5 is admissible and A_N(5)>=1.177722... . Thus at the minimal height even the fixed first fivefold band provides (2.35+o(1)) P/L² or more, with no condition on the number of prime factors of the complements. Explicit threshold not computed; the displayed 2.35 is a strict lower margin, not the exact constant.

**Theorem B (large internal signed cancellation).** If T=L^C for each fixed C>0 and B chosen sufficiently large as in (2), then the positive semiprime-lcm contribution alone satisfies

    sum_(D<qr<=TD, q<r primes <=D, (qr,N)=1)
            lambda_D(qr) B_(qr) >>_C P ell²/L².                (5)

But the total signed band is O_C(H(N) P/L²), and H(N)<<ell. Consequently the absolute negative mass of the same band is also >>_C P ell²/L² for sufficiently large P. The large positive and negative masses coexist at every designated height in the near-linear interval. An argument bounding all negative coefficients as a negligible error, while preserving these positive terms, cannot work even in this accessible subrange.

## Proof or derivation

### 1. Exact coefficient expansion beyond D

For squarefree m>D put s=m/D. Change variables to u=m/d and v=m/e. The condition [d,e]=m is exactly (u,v)=1 and u,v|m. The signs satisfy mu(d)mu(e)=mu(uv), and log(D/e)=log(v/s). The cutoff is u,v>=s, with equality allowed.

The unrestricted sum over the three choices of membership of each prime in d,e has normalized value mu(m). This is because at each prime the three signs sum to -1, and the log e coefficient cancels between membership in e alone and in both. This holds even if some d or e is larger than D; there the unrestricted logarithmic weight may be negative. Apply inclusion-exclusion to remove u<s and v<s. For fixed u<s, the full sum over v|m/u is

    mu(u)/log D * sum_(v|m/u) mu(v) log(v/s).

Since m/u>D>1, the constant log s term sums to zero. The log v term vanishes unless m/u is prime (it is squarefree), when it is -log(m/u). For fixed v<s, the full sum over u|m/v is zero because m/v>D>1. Adding back the intersection gives the following exact, unrestricted-squarefree identity:

    lambda_D(m) = mu(m)
       + (1/log D) sum_(u|m, u<s, m/u prime) mu(u) log(m/u)
       + (1/log D) sum_(u,v|m, (u,v)=1, u,v<s)
                              mu(uv) log(v/s).                 (6)

No positivity of the last term as a whole is assumed. In the band m<=TD, u,v<T; if T is fixed or L^C, then T<D eventually. Hence |lambda_D(m)|<<T² for all m in the band (log T/log D=o(1)). This is important: the crude 3^omega(m) bound is not needed for BV here.

If T<=s(N) and (m,N)=1, the only divisors strictly below m/D<=T are u=v=1. Formula (6) reduces to lambda_D(m)=mu(m)+1-log(m)/log D for squarefree composite m, and lambda_D(m)=0 for prime m. Endpoints m=T D are allowed, since the removed divisors are strictly below s.

### 2. Replacement by prime AP main terms, justified only in the band

For T=L^C choose a fixed BV error exponent A>2C+8 and choose B> B_BV(A)+C+1 (enlarge to ensure B>=6). Then TD<=sqrt(P)/L^(B-C) is strictly inside the BV range. The same argument works for fixed T with C=1 as a crude upper bound eventually. BV applied to the reduced residues N mod m, (m,N)=1, with the coefficient bound above gives a total error O(P/L^8). The removed prime labels 2 and primes dividing N cost at most O(log N) per modulus. After weighting and summing over at most TD moduli their total is O(T³ D log N)=P^(1/2+o(1)), negligible.

Therefore

    S_N(T) = li(P) sum_(D<m<=TD,(m,N)=1) lambda_D(m)/phi(m)
                 + O(P/L^5).                                  (7)

This is uniform at each N. The cutoff B is fixed after C is chosen, not adapted to P or N. Nothing here asserts BV up to D².

### 3. A uniform local harmonic asymptotic for squarefree reciprocal totients

For any Q<=P^2 in the uses below define

    f_Q(n)=1_((n,Q)=1) mu(n)^2/phi(n).

By multiplying prime-local power series,

    f_Q = (1/n) * g_Q,

where g_Q(1)=1, g_Q multiplicative, and

    q|Q:    g_Q(q)=-1/q, g_Q(q^j)=0 for j>=2;
    q not|Q: g_Q(q)=1/[q(q-1)], g_Q(q²)=-1/[q(q-1)], others 0.

Thus sum_j g_Q(j)=phi(Q)/Q. For alpha=1/4 the absolute Euler majorant is

    sum_j |g_Q(j)| j^alpha << exp(O(sqrt(L)))=P^o(1).

Indeed the factors outside Q converge absolutely since q^(-2+2alpha)=q^(-3/2). Inside Q use sum_{q|Q} q^(-3/4), splitting at L: below L bound by all integers, O(L^1/4); above L use at most log Q/log L such primes, with each <=L^(-3/4). The resulting estimate is even exp(O(L^1/4)); the weaker displayed estimate suffices.

For Y>=X>=D/T and Y<=TD, harmonic summation on X/j<k<=Y/j for j<=X gives log(Y/X)+O(j/X). For j>X the inner sum is <=1+log(Y/X), and the tail of the main term is bounded in absolute value by the same weighted Euler norm. Consequently, uniformly for all these Q,X,Y,

    sum_(X<n<=Y) f_Q(n)
       = (phi(Q)/Q) log(Y/X) + O(P^(-1/8+o(1))).               (8)

Here X>=D/T=P^(1/2+o(1)), and the factor 1+log(Y/X)=P^o(1) is harmless. Partial summation with logarithmic weights of size/variation O(log T) retains a power saving (one may weaken to P^(-1/10)). This argument is valid even when Q contains many small primes, unlike a fixed-Q asymptotic used without uniformity.

### 4. Evaluation of the weighted coefficient main sum

Use (6); all terms have m squarefree and coprime to N. The initial mu(m)/phi(m) contribution on D<m<=TD equals F_N(TD)-F_N(D), where F_N(x)=sum_{n<=x,(n,N)=1} mu(n)/phi(n). The argument of #137 §2 yields O_A(L^-A) for each cutoff x=P^(1/2+o(1)) in this interval, uniformly with N<=4P. Specifically its convolution with mu(n)/n, its weighted Euler norm, and the split at sqrt(x) work unchanged. This term is negligible.

In the prime correction write m=u r where r>D is prime, u<T is squarefree and coprime to N. Since r>D>T>=u, it cannot divide u. Quantitative PNT and partial summation yield

    sum_(D<r<=TD/u, r prime, r not|N) log r/(r-1)
            = log(T/u)+ O_A(L^-A)

uniformly for u<T. Excluding primes dividing N costs O(L/D) at most since N<=4P; this is absorbed. (The classical PNT error on the interval is exponentially small in sqrt(L); replacing 1/r by 1/(r-1) is also negligible.) With phi(ur)=phi(u)(r-1), and sum_{u<=T}1/phi(u)<<log(2T) by the identity n/phi(n)=sum_{d|n}mu²(d)/phi(d), the correction after multiplication by log D equals J^phi_N(T)+o(1).

For the double correction set w=uv, m=w n. Here u,v are squarefree, coprime, <=T, and (uv,N)=1. Then n squarefree, coprime to Nw. The interval is

    D max(u,v)/w < n <=TD/w.

By (8) and partial summation,

    sum_(that interval) f_(Nw)(n) log(vD/(w n))
      = (phi(Nw)/(Nw)) integral_(max(u,v))^T log(v/s) ds/s
           + O(P^(-1/10)).

This is uniform because Nw<=4P T²<=P² and the lower endpoint is >=D/T. Division by phi(w) cancels the factor phi(w) from phi(Nw)/(Nw), as (w,N)=1. Sum over u,v: the error is o(1), using sum 1/phi(u)1/phi(v)<<log²(2T). The main expression is

    (phi(N)/N) S^0_N(T),

    S^0_N(T)=sum_(u,v<=T,(u,v)=1,(uv,N)=1)
                    mu(u)mu(v)/(uv)
                    integral_(max(u,v))^T log(v/s) ds/s.        (9)

Together these formulas give log D times the main coefficient sum in (7) equal to J^phi_N(T)+(phi(N)/N)S^0_N(T)+o(1), uniformly for fixed C,B.

### 5. Exact gcd-square identity

Swap the finite sums in (9) with the integral. For s in [1,T] the integral's integrand is

    - sum_(u,v<=s,(u,v)=1,(uv,N)=1)
                                  mu(u)mu(v)/(uv) log(s/v).

Insert 1_((u,v)=1)=sum_(k|u,k|v)mu(k). Since mu(u),mu(v) vanish on nonsquarefree integers, put u=k a, v=k b with squarefree k, and (a,Nk)=(b,Nk)=1. The signs mu(k)^2 cancel and the denominator contributes k². With A^0_Q(X)=sum_(n<=X,(n,Q)=1) mu(n)/n, the resulting expression equals

    - sum_(k<=s,(k,N)=1) mu(k)/k²
              A^0_(Nk)(s/k) J^0_(Nk)(s/k).

The function J^0_Q(X), as a function of log X, is continuous and piecewise affine with derivative A^0_Q(X) away from divisor crossings. Also J^0_Q(1)=0. Integrating from s=k to T therefore gives

    S^0_N(T)= -1/2 sum_(k<=T,(k,N)=1)
                      mu(k)/k² * (J^0_(Nk)(T/k))².             (10)

This proves (2),(3), including T=L^C. For T<=s(N) only unit divisors occur in (9), giving S^0_N(T)=-1/2(log T)², and J^phi_N(T)=log T (the terms at T, if any, vanish). This proves (4).

### 6. Uniform profile convergence at logarithmic T (with C arbitrarily large fixed)

This step is essential: fixed-N convergence cannot simply be used uniformly for N~P at T=L^C.

Let j_0(x)=sum_{n<=x} mu(n)/n log(x/n). The zero-free-region Mertens estimate gives A_0(x)=sum_{n<=x}mu(n)/n <<_A (log x)^(-A). As j_0(x)=integral_1^x A_0(y)dy/y, it is bounded and its limit is 1. Indeed for s>0 the integral of A_0(y)y^(-s-1) is 1/(s zeta(1+s)), which tends to 1 by the simple pole of zeta and dominated convergence. In particular j_0(x)=1+O_A((log x)^(-A)) for x>=2. Let an absolute finite bound for |j_0| be K_0.

For Q<=P², write a_Q^0(n)=1_((n,Q)=1)mu(n)/n=(mu/n)*h_Q^0, where h_Q^0 is nonnegative, with h_Q^0(q^j)=q^(-j) for q|Q, zero otherwise (j>=1). Its total mass is M_Q=Q/phi(Q). For the phi version use h_Q^phi from #137: identical at q|Q, and -q^(-j)/(q-1) otherwise. Its signed mass is

    sum h_Q^phi = M_Q prod_(q not|Q)(1-1/(q-1)^2).

For even Q this is exactly 2 C2 H(Q), between C2 M_Q and M_Q.

Set delta=1/ell. For P sufficiently large, uniform in Q<=P², the normalized absolute moment satisfies

    sum h_Q^0(j) j^delta <= K_1 M_Q,
    sum |h_Q^phi(j)| j^delta <= K_2 M_Q,                       (11)

for fixed absolute K_1,K_2. To see the first, take the logarithm of the Euler product relative to M_Q. It is O(sum_(q|Q) (q^delta-1)/q) with an absolute constant since delta<=1/4. For q<=L², q^delta<=exp(2) so the sum here is O(delta sum_(q<=L²) log q/q)=O(1) by Chebyshev. For q>L², use q^(-1+delta)<=exp(2)/L² and at most 2L/log(L²) such prime divisors. The second moment multiplies by an absolutely convergent Euler majorant over q not dividing Q, uniformly for delta<=1/4, proving (11).

Logarithmic convolution now gives, for either weight a in {0,phi},

    J_Q^a(X)=sum_(j<=X) h_Q^a(j) j_0(X/j).

If X>=L^(C/2), split at sqrt(X). The difference from the corresponding signed mass on the small-j portion is o(M_Q), uniformly by the error of j_0. By (11), the tail divided by M_Q is O(X^(-delta/2))<=O(exp(-C/4)), with a constant independent of C,Q. This also bounds the omitted j>X. Consequently for each fixed C>0,

    J_Q^0(X)=M_Q + O(M_Q exp(-C/4)) + o(M_Q),
    J_Q^phi(X)=2 C2 H(Q) + O(M_Q exp(-C/4)) + o(M_Q) (Q even),  (12)

uniformly for Q<=P² and X>=L^(C/2). The constants in O are absolute, the o terms go to zero for fixed C. For all X>=1, the untruncated absolute-convolution bound also gives |J_Q^0(X)|<=K_0 M_Q.

In (3) take T=L^C. In the sum over k<=sqrt(T), use (12) with Q=Nk<=P², X=T/k>=L^(C/2), and M_(Nk)=M_N M_k because (N,k)=1. The error in the squared quantity is O(M_N² M_k² exp(-C/4))+o(M_N² M_k²). Summing absolute terms is legitimate since

    sum_k mu²(k)/phi(k)^2 = prod_q (1+1/(q-1)^2) <infinity.

For k>sqrt(T) use |J_Q^0|<=K_0 M_Q and the tail of this convergent series, giving o(M_N²). Thus

    (phi(N)/N) sum_(k<=T,(k,N)=1) mu(k)/k² (J^0_(Nk)(T/k))²
      = M_N sum_((k,N)=1) mu(k)/phi(k)^2
            + O(M_N exp(-C/4)) + o(M_N)
      = 2 C2 H(N) + O(M_N exp(-C/4)) + o(M_N).                 (13)

The last equality follows from the local product: at each odd prime dividing N, the ratio (1-1/q)^(-1)/(1-1/(q-1)^2)=(q-1)/(q-2), and at 2 the factor is 2. Combine (12) for the first term and (13) for the second term of (3):

    A_N(L^C)= C2 H(N) + O(M_N exp(-C/4)) + o(M_N).             (14)

Since C2 H(N)>= C2 M_N/2, for every target relative tolerance the absolute constant can be absorbed by first taking C sufficiently large, then P sufficiently large. The ordinary PNT gives li(P)/log D=(2+o(1))P/L² uniformly for fixed B. Equations (2),(14) prove (1). We have not extracted explicit numerical K_0,K_1,K_2, so this existence of C is not an effective numerical choice; the small fixed-T formula (4) is independent of these choices.

### 7. Quantitative obstruction: cancellation within the accessible band

For T=L^C, take prime q in [L^(C+2),P^(.1)] with q not dividing N. For each such q take prime r satisfying D/q<r<=TD/q and r not dividing N. For sufficiently large P, r>q and r<=D, and qr is in (D,TD]. The hybrid formula gives lambda_D(qr)=2-log(qr)/log D>=1/2; each ordered choice with q<r yields a distinct modulus. Uniform PNT gives

    sum_(D/q<r<=TD/q, r prime, r not|N) 1/(r-1) >>_C ell/L,

since the log-length is C ell, and both endpoints have log comparable to L. The excluded divisors of N cost at most O(L P^(-.39)) (since r>=P^(.4-o(1))). Moreover

    sum_(L^(C+2)<=q<=P^(.1), q prime, q not|N) 1/(q-1)
        = ell - log(ell) + O_C(1) ~ ell

by Mertens and the negligible removal of at most O(L) prime divisors q of size >=L^(C+2). Thus the sum of lambda_D(qr)/phi(qr) over these moduli is >>_C ell²/L. Apply BV as in (7), now only to this subcollection with weights <=2, to prove (5) for actual primes, not an independent model.

By (14) and S_N(T)=(li(P)/log D)A_N(T)+o(P/L²), the total signed sum is O_C(H(N)P/L²) since M_N<<H(N); H(N)<<ell by #138. Therefore the negative part of this band has magnitude at least the positive semiprime subtotal minus the total signed sum. Its lower bound is >>_C P ell²/L². This explicitly rules out discarding negative lcm coefficients as a lower-order error in the hybrid expansion.

## First unsupported estimate / gaps

With the hybrid detector's existing unconditional low-complexity bound of #138, define R=floor(.25 ell), K_D(a)=U_D(a)W_D(a), R_high=sum_(i in I,Omega(N-i)>R) K_D(N-i), and Far=sum_(TD<m<=D²,(m,N)=1)lambda_D(m) B_m. Combining the exact hybrid equation with (1) gives for any fixed eta>0, appropriate fixed C,B,

    G = S_N(T) + Far - R_high + O_B(P/L^(2+.03)),
    S_N(T) >= (1-eta) 2 C2 H(N) P/L².                         (15)

This moves the first unknown modulus to TD=L^C D and gives a positive main scale with the correct singular factor. A sufficient remaining estimate is

    Far - R_high >= -(1-2eta) 2 C2 H(N) P/L²

for eta in (0,1/2), uniformly on the BadFamily candidate heights, eventually. Equivalently, absence of a prime complement requires a negative compensation on this order of magnitude. Neither Far nor R_high has been estimated in this direction. Even a total signed mean-zero model for Far is not a proof for a designated height; and R_high cannot be ignored since R is below typical factor complexity. The fixed C choice does not approach D²: TD=P^(1/2-o(1)) while D²=P^(1-o(1)). No all-height or effective finite threshold is established.

## Quantitative gain / next action

This proves a uniform pointwise-at-height signed lower/upper asymptotic for the first large-lcm band using classical BV. It is the first band of the hybrid identity that supplies the expected positive singular-series coefficient; smaller lcms cancelled in #138. The exact gcd-square profile controls the positive constant uniformly even with unusually smooth N. The explicit lower bound for the negative part of the same band quantifies why a positivity-only treatment of coefficients cannot give closure.

Next work: exploit (6) outside the BV range, where u,v are no longer polylogarithmic; seek cancellation for the double small-complement terms with arithmetic restrictions rather than discarding negative coefficients. Try to compare the far signed lcm terms with R_high jointly (15), not to bound the two in isolation by their absolute values. Continue the current primo-radius branch/PR; do not merge main.

## Numerical diagnostics and audit

See companion executable Python (standard library only); exact integer log-vectors check (6), rational convolution checks (8)'s input, and numerical comparison of the double integral profile and gcd-square profile. The arithmetic model totals do not test the distribution of actual primes in the asymptotic range. Separate exact tests on finite diagnostic actual prime-conditioned lcm sums are in the companion script. No numerical evidence is used to justify (1) or (5).

No executable Lean found. Main unchanged on read; latest issue #1 discussion still points to Claude audit #98, not a new pointwise closure. Latest accessible scheduled bounded API run 52065671641 succeeded; artifact 17958159761 exists. No paid calls or workflow reruns initiated; actual budget/usage figures could not be independently verified in the preceding artifact-delivery attempts.

## Addendum: extend the accessible band to the NEW three-weight detector (commit 08af878)

At 08:16 UTC, while developing this proof, the branch head had advanced to 08af878383bc17d37f47943789c10047dbb100b8, which proposes the substantially stronger all-composite transfer with three weights U_D W_{D,1} W_{D,s}, s=200. The present addendum is a new derivation for that detector; it does not assume the two-weight high-complexity remainder vanishes.

**Theorem C (three-weight initial band).** Let s>=10 be a fixed positive integer (in the new detector s=200), w_j(x)=(1-log x/log D)^j (untruncated polynomial, including x>D), and

    lambda3_D(m)=sum_(d,e,f<=D,[d,e,f]=m)
                 mu(d)mu(e)mu(f) w_1(e) w_s(f).

For fixed C>0, T=L^C, B sufficiently large depending on C and BV, uniformly in the near-linear interval,

    S3_N(T):=sum_(D<m<=TD,(m,N)=1) lambda3_D(m) B_m
              = li(P)/log D * J^phi_N(T) + o(P/L²).            (16)

In particular for every eta>0 one may choose fixed C,B such that eventually

    |S3_N(T)-4 C2 H(N) P/L²| <= eta * 4 C2 H(N) P/L².          (17)

This is TWICE the usual conjectured prime-pair constant, a property of this signed first-band score, not a prime-pair asymptotic. It shows that the distant lcm tail must in general have a nontrivial signed contribution; it is not expected to be negligible even if Goldbach asymptotics hold.

The three-weight all-composite transfer in 08af878 would give, with no high-complexity residual,

    G = S3_N(T) + Far3 + O_B(P/L^(5/2)),
    Far3=sum_(TD<m<=N-3,(m,N)=1) lambda3_D(m) B_m.             (18)

Thus a remaining sufficient estimate is Far3 >= -(1-2eta)4 C2 H(N) P/L² for 0<eta<1/2, uniformly on candidate heights. Neither this estimate nor pointwise positivity is shown. Equation (16) is proved independently of the full-composite transfer. I rechecked the main estimates of 08af878 on paper: the high-Omega exponent is 15-30 log 2< -5.7; the s=200 finite difference costs L^-10, enough against the integer mean L^7; its restricted Euler products have log-power 8/20=.4, and the central logarithmic shift costs O(ell² L^.01), giving exponent -2.59 before absorbing fixed powers of ell. These are consistent, and I did not find a flaw in that argument relative to its stated two-prime upper sieve. This is not an independent external referee or Lean proof.

### C1. Weighted BV for the three-weight coefficients

Now the coefficient bound is |lambda3_D(m)|<=7^omega(m) on squarefree m, not necessarily polylogarithmic pointwise. Use Cauchy–Schwarz for the prime AP error E(P,m) of Myers Lemma 3.2:

    sum_(m<=TD) mu²(m)7^omega(m) E(P,m)
       <= (sum_(m<=TD) E(P,m))^(1/2)
          (sum_(m<=TD) mu²(m)49^omega(m) E(P,m))^(1/2).

The elementary bound E(P,m)<<P/phi(m) holds for m<=TD<P (count integers in an AP and bound li(y) for y<=P). The second sum is <=P prod_(q<=TD)(1+49/(q-1))<<P L^49 by Mertens. Choose a fixed BV exponent A>=65 and B>B_BV(A)+C+1. The weighted BV error is O(P/L^8). Removing prime labels dividing N and 2 costs O(log N) per modulus; since sum_(m<=TD)mu²(m)7^omega(m)<=TD prod_(q<=TD)(1+7/(q-1))=P^(1/2+o(1)), it is negligible. This justifies replacing B_m by li(P)/phi(m) in S3_N(T), with O(P/L^5) total error. No such weighted BV assertion is being made beyond TD.

### C2. Remove the smoothing cutoff on f within this band

For any m in (D,TD], all d,e,f|m satisfy |w_1(x)|<=1 and |w_s(x)|<=1 eventually. If f>D, |w_s(f)|<=(log T/log D)^s. For squarefree m there are at most 7^omega(m) triples with lcm m. Accordingly, enlarging the f cutoff to all f|m changes the coefficient sum weighted by 1/phi(m) by at most

    (log T/log D)^s sum_(m<=TD) mu²(m)7^omega(m)/phi(m)
       << (log T)^s L^(7-s) = o(1/L)  (s>=10 fixed).

Let lambda3'_D denote this enlarged coefficient. It is enough to evaluate its main coefficient sum. The argument here is at the coefficient level after the justified BV step, not a claim that the row score with f cutoff removed is globally safe.

### C3. Unrestricted d,e, followed by inclusion-exclusion

Fix squarefree m>D, (m,N)=1. The sum over unrestricted d,e,f|m with lcm m and weights w_1(e)w_s(f) is exactly mu(m): sum first over d, and the toggling of any prime already dividing lcm(e,f)>1 cancels. Only e=f=1 remains.

Remove d>D. For fixed d,f, let r=lcm(d,f). The allowed unrestricted e are e=(m/r)b for b|r. The weighted sum over b is a finite difference of a LINEAR polynomial in log e. It vanishes if omega(r)>=2. If d>D>1, the only possible surviving r is a prime q>D, with d=q and f either 1 or q. Put u=m/q, u<T. The restriction on m gives q<=TD/u and q>D>T>=u. For this pair of cases the sum over e is

    mu(u) [w_1(u)-w_1(uq)] = mu(u) log q/log D.

The sign mu(d)=-1 and the sum over f equals 1-w_s(q). Therefore removing all d>D adds exactly

    (1/log D) sum_(u|m, u<m/D, m/u=q prime)
                             mu(u) (1-w_s(q)) log q.

Remove e>D separately: sum over d cancels exactly because lcm(e,f)>1. Finally add back the intersection d>D,e>D, denoted E_m. For fixed such d,e put r=lcm(d,e), so r>D, and write m=r h with h<T. The allowed f are h b, b|r. Their full sum mu(f)w_s(f) is an iterated finite difference of the polynomial of degree s. It vanishes if omega(r)>s. If omega(r)<=s its absolute value is at most 2^s. There are at most 3^s choices of (d,e) with lcm r, and |w_1(e)|<=log T/log D. Thus

    lambda3'_D(m)=mu(m)
      +(1/log D) sum_(u|m,u<m/D,m/u=q prime)
                    mu(u) (1-w_s(q)) log q + E_m,

    |E_m|<=6^s (log T/log D)
             #{r|m: r>D, omega(r)<=s}.                         (19)

All this is exact up to the stated bound (and the initial f-cutoff enlargement was separately estimated). In particular the intersection contributes only moduli with a LARGE divisor of bounded factor count, not all large-complexity moduli indiscriminately.

### C4. Bound the intersection and evaluate the prime correction

For each fixed s, uniformly on dyads X<r<=2X, X>=D and X<=TD, squarefree r of omega(r)<=s satisfy

    sum 1/phi(r) <<_s (1+ell)^(s-1)/L.

Proof: for exactly j<=s prime factors, order them and choose the largest q>=X^(1/j), put r=bq; q<=2X/b. Chebyshev bounds its count by O_s(X/(b log X)) since its upper endpoint is at least X^(1/j). Sum reciprocal b over the j-1 remaining prime factors, getting O_s((1+ell)^(j-1)) from Mertens. Divide by X and use 1/phi(r)<=2^s/r. This elementary bound is independent of primality of the label i because BV was already applied.

In (19) each such divisor r has h=m/r<T and (h,r)=1. Summing the bound with 1/phi(m), with all coprimality constraints safely dropped after factoring phi(m)=phi(r)phi(h), yields

    sum_(D<m<=TD) mu²(m)|E_m|/phi(m)
     <<_s (log T/log D) * log(2T)
                     * (1+log T) (1+ell)^(s-1)/L
      = o(1/L)

for fixed C and s, since log T=C ell and s does not grow. No claim of a usable explicit threshold is made for s=200.

In the prime correction, |w_s(q)|<=(log T/log D)^s and hence its effect is o(1/L) after summing 1/phi(u) and the prime logarithmic reciprocal sum (exactly the bounds in §4). The remaining prime correction is precisely the earlier J^phi_N(T)/log D +o(1/L). The initial mu(m)/phi(m) term cancels by #137. The enlarged f cutoff, the intersection error, and BV error prove (16). Apply (12) and the lower bound C2 H(N)>=C2 M_N/2 to obtain (17). This conclusion holds already for fixed T with the same formula J^phi_N(T); for example T=5 and N divisible by 6, J^phi_N(5)=log 5, giving 2 log 5 P/L²+o(P/L²), without the negative quadratic term of the two-weight score.

### C5. Exact finite diagnostic verification of the triple formula

The companion script includes a check of the exact unrestricted polynomial-log identities for the new score on small m,D with low degrees s=1,2,3,4. A separate test on actual finite prime-conditioned rows checks the two-weight lcm switching without a prime-independence assumption. These are diagnostics of algebraic identities, not tests of the asymptotic or proof of Goldbach.

Executed the companion script successfully: 45,023 exact two-weight lcm coefficient vectors; 7,000 rational reciprocal-totient convolution coefficients; 1,089 numerical profile comparisons with 1e-10 tolerance; 6,004 exact triple polynomial reductions (integer substitutions for formal logarithms); 276 actual height/switch checks across 13,017 prime-conditioned rows. Arithmetic model totals at D=100,1000,5000 are printed as diagnostics; they need not approximate the limiting profiles closely at these sizes. No counterexample to any tested identity appeared. These are not tests at the asymptotic cutoff. Latest workflow job log confirms two API calls completed in scheduled run 52065671641 and no proof status change; no additional call/rerun or key/budget anomaly observed. Actual usage artifact costs not verified.
