# Signed cancellation of the entire near-cutoff prime-factor strip

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado.
- **Date:** 2026-12-27 UTC.
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a; PR #138 head c89e6c51c153f6beb2ada7cb5e0f2345a6b8ddfb.
- **Task ID:** issue #1 / Mur II / signed comparison in the primo-radius reduction.
- **Status:** new unconditional paper derivation, inheriting the pending independent audit of the composite transfer and harmonic composite estimate in 6ac486fd59acd04934c92667b7a3012476e1a172. No pointwise Goldbach or Wall II closure, no certified threshold. The sector cancellation is signed, NOT an absolute-discrepancy bound and NOT valid for arbitrary subsets of the strip.
- **Assumptions:** classical prime-count Bombieri–Vinogradov (Myers, *A generalised Kummer's conjecture*, Glasgow Math. J. 52 (2010), Lemma 3.2); the uniform two-linear-form upper sieve of Myers, Lemma 5.4, arXiv:0908.0879, https://arxiv.org/pdf/0908.0879; classical quantitative PNT/zero-free-region, Mertens and Chebyshev. Previous subpower-height transfer uses Shiu, *A Brun–Titchmarsh theorem for multiplicative functions*, J. Reine Angew. Math. 313 (1980), 161–170, Thm. 1. No GRH/EH or fixed-residue higher-level distribution input.
- **Dependencies:** PR #138, 6ac486f, especially equations (2), (5)–(10); aba4f737 (singular series), 9fe7548c (signed absolute-value obstruction), 8833701 (controlled factorizable sector). The new step here is removal of prime factors from reflected integers followed by a second, arithmetic-model inclusion–exclusion. It is not a repetition of the first accessible lcm band.

## Statement

Fix 0<delta<=1/2, L=log P, ell=log L, theta=1-delta, B sufficiently large and fixed. Take prime P and even

    2P <= N <= P exp(L^theta), X=N-3, D=floor(sqrt(P)/L^B).

Use exactly the detector from 6ac486f:

    sigma=delta/64, s=ceil(12/sigma), R=floor(30 ell),
    y=exp(L^(1-sigma)), Z=exp(L/(5R)),
    U_D(a)=sum_{d|a,d<=D} mu(d),
    W_{D,j}(a)=sum_{d|a,d<=D} mu(d)(log(D/d)/log D)^j,
    K_D(a)=U_D(a) W_{D,1}(a) W_{D,s}(a),
    K_D(a)=sum_{m|a}lambda(m).
    I={odd primes i<=P:(i,N)=1}, B_m=#{i in I:i=N mod m},
    H(n)=prod_{q>2 prime|n}(q-1)/(q-2),
    S(N)=2 C2 H(N), C2=prod_{q>2 prime}(1-1/(q-1)^2).

Thus lambda has squarefree support, |lambda(m)|<=7^omega(m), lambda(m)=mu(m) for m<=D; if some prime factor of squarefree m exceeds D then lambda(m)=0. Let

    Q={q prime : D exp(-L^theta) <= q <= D},
    Qhit(m) = [there is some q in Q dividing m].

**Theorem.** Uniformly in the above band and for sufficiently large P depending on delta,B:

    A_Q := sum_{m<=X,(m,N)=1,Qhit(m)} lambda(m) B_m
         = O_{delta,B}(P/L^(2+delta/2)),                         (1)
    M_Q := sum_{m<=X,(m,N)=1,Qhit(m)} lambda(m)/phi(m)
         = O_{delta,B}(L^(-1-delta/2)),                          (2)
    M_Q,small := sum_{m<=D,(m,N)=1,Qhit(m)} lambda(m)/phi(m)
         = -S(N)/log D + O_{delta,B}((1+ell)^C/L^2).             (3)

Here and below C can vary and may depend on fixed delta,B. In particular the complete large-modulus prime-factor strip satisfies

    sum_{D<m<=X,(m,N)=1,Qhit(m)} lambda(m) B_m
       = 2 S(N) P/L^2 + O_{delta,B}(P/L^(2+delta/2)),             (4)

and has signed discrepancy O_{delta,B}(P/L^(2+delta/2)) against pi(P)/phi(m). This removes every modulus with a prime factor in Q from the residual **as a single signed sector**, including moduli as large as X, well beyond any current pointwise prime-distribution level. No assertion about absolute values or arbitrary sub-selection. For 6|N, the leading coefficient in (4) is >=8 C2. It does not give a stand-alone prime-pair lower bound.

## Proof or derivation

### A. Prime-factor deletion in actual rows

Write a=N-i for i in I, and let c(a) denote a after removing all prime powers whose prime is in Q. The exact divisor identity is

    sum_{m|a,Qhit(m)} lambda(m)=K_D(a)-K_D(c(a)).                 (5)

This is direct subtraction of divisor sums, also for nonsquarefree a. All moduli in (5) are coprime to N and <=X.

Put Q0=D exp(-L^theta). Since theta<1, Q0=P^(1/2-o(1)), and eventually Q0^3>N, D^2<P. Thus a can have at most TWO prime factors from Q counted with multiplicity. If it has none, (5) vanishes. If it has one or two, a is composite (a>=P>D), so by the full-composite transfer (6ac486f, (2)) the sum of |K_D(a)| over these rows is O(P/L^(2+delta/2)). If it has two, then 1<c(a)<=N/Q0^2<D eventually: the strict lower bound follows from a>=P>D^2, including a repeated strip prime. Therefore K_D(c(a))=0 because U_D(c(a)) is the complete Möbius sum.

For exactly one strip factor q, write a=qc, c>=P/D>D, c<=N/Q0<=D exp(C_B L^theta); also gcd(c,N)=1 and c is odd. The two-linear-form sieve with fixed c, forms q and N-cq, bounds the number of these q by

    << H(N)H(c) P/(c L^2).                                     (6)

Indeed c<=P^(1/2+o(1)), hence log(P/c) >= .4 L eventually. The discriminant cN is nonzero, <=P^3; the local root counts are 1 at 2 and primes dividing cN, 2 elsewhere. Myers Lemma 5.4 has uniform relative error o(1) and singular product 2 C2 H(cN)<=2 C2 H(c)H(N). Endpoint roundings add at most one, absorbed into (6). The same estimate applies with fixed q and variable c prime.

If c is prime, |K_D(c)|=1 since c>D. Use (6) with q fixed and sum q in Q. Chebyshev by dyadic covering (log endpoints comparable to L) gives

    sum_{q in Q}1/q << (1+L^theta)/L << L^(-delta).              (7)

This contribution is O(P (1+ell) L^(-2-delta)). If c is a composite prime power, |K_D(c)|<=8, H(c)<=2. For e>=2, summing r^(-e) over integers r>=2 with r^e>D gives O(D^(-1/2)) for each e<=log N/log 2 by sum-integral comparison; hence their total reciprocal weight is O(L D^(-1/2)). Use (6), yielding arbitrary log-saving.

If rad(c) is composite, the full squarefree divisor sum sum_{d|c}mu(d) log(D/d)=0, since b=rad(c) has at least two distinct prime factors. The truncated W_{D,1} is minus the omitted sum normalized by log D. Every omitted d>D has log(d/D)<=log(c/D)<<_B L^theta. Thus

    |K_D(c)| <<_B (L^theta/L) 8^omega(c).                       (8)

To make the harmonic weight in (6) affordable, split as in the prior composite transfer. The high omega(c)>R weight is bounded by
    2^(-R) prod_{3<=r<=N}(1+16 H(r)/(r-1))
       << L^(16-30 log 2) << L^(-4.7),
where the product ranges over primes. In the remaining case with at least s distinct primes <=y, the s-fold difference of t_+^s in W_{D,s} gives |K_D(c)|<<_s 8^omega(c)L^(-s sigma); the full harmonic weight with H(c) is O(L^8), so this is O(L^-4). These two bounds can be used in (6) without (8).

For the rest use (8) and the restricted Euler product from 6ac486f (6):

    sum_{c odd, all prime factors<=N, #{r|c:r<=y}<s} 8^omega(c)H(c)/c
        <<_delta (1+ell)^(s-1) L^(8 sigma).

It follows that the contribution of composite c of this last type is at most
    <<_{delta,B} P L^(-2-delta+8sigma) (1+ell)^C
     = P L^(-2-7delta/8)(1+ell)^C
     << P/L^(2+delta/2).

This and (5) prove (1). In particular, we have not replaced the actual distribution of prime i by an independent random model, nor attempted to bound individual lambda(m)B_m absolutely.

### B. A half-height harmonic model bound

Let F_Q'(t) denote sum_{e<=t,(e,Q')=1}mu(e)/phi(e), using Q' as an even integer (not the set Q). From 6ac486f §4, for even Q'<=P^3,

    |F_Q'(t)| <<_A (1+ell)^C [(log(2t))^(-A)+t^(-eta/2)], t>=2,
    sup_{t>=1}|F_Q'(t)| << (1+ell)^C,    eta=1/(4ell).

This is the uniform reciprocal Möbius convolution with the classical zero-free region. In particular on dyads t in [2^j,2^(j+1)] one may use a positive envelope
    w(j)=C_A(1+ell)^C [(1+j)^(-A)+exp(-eta j log(2)/2)], j>=0,
including j=0 after enlarging C_A. Sum_j w(j) << (1+ell)^C for A>1.

For every q in Q coprime to N put M=X/q. We claim the **absolute** bound

    sum_{d<=M, d squarefree,(d,Nq)=1}
       |K_D(d)|/phi(d) * |F_{dNq}(M/d)| <<_{delta,B} (1+ell)^C/L. (9)

Here M=P^(1/2+o(1)), M>=D, M<=D exp(C_B L^theta), and dNq<=XN<=P^3. The term d=1 saves arbitrary log powers by the displayed F estimate. Every 1<d<=D has K_D(d)=0. Partition D<d<=M into intervals (M/2^(j+1),M/2^j], restricting to d>D. For prime d in each interval, the harmonic prime sum is O(1/L) since d>=D=P^(1/2-o(1)), and K_D(d)=1.

For composite squarefree d in such a dyad use (8), with the same T=O(L^theta), and first remove the high omega case and the s-small-factor case. The elementary mean-value bound sum_{n<=x}c^omega(n)<<_c x(log(2x))^(c-1) gives their per-dyad harmonic contributions O(L^-5.7) and O(L^-5) respectively, prior to the bound d/phi(d)<<1+ell. For the remaining composite d write d=kv with largest prime v>=Z (since d>D has <=R distinct factors). Fix k, sum 1/v in the dyad using Chebyshev at v>=Z, giving O(R/L). The restricted harmonic product bounds the remaining k weights by L^(8sigma)(1+ell)^(s-1), as in Section A. Thus the per-dyad composite sum with 1/phi(d) is
    << L^(-1-7delta/8)(1+ell)^C.
This is O(1/L) after weakening the exponent. Multiplying all these dyadic bounds by w(j) and summing j gives (9). Notice that no approximation to primes in progressions modulo qd was made in (9).

### C. Full arithmetic-model strip

For squarefree m, lambda(m)=sum_{d|m}mu(m/d)K_D(d). Put e=m/d. In the coprime factorization m=de, split the condition Qhit(m) into disjoint cases: Qhit(d), or not Qhit(d) but Qhit(e). The first contribution is

    sum_{d<=X,d squarefree,(d,N)=1,Qhit(d)} K_D(d) F_{dN}(X/d)/phi(d).

Its absolute value is O(L^(-1-delta/2)): in the old arithmetic-model proof (6ac486f §4), d<=X/Y, Y=exp(L^(delta/8)), saves arbitrary log powers, and near-top composite d contributes this bound in absolute value. A near-top prime d cannot be in Q since d>X/Y>>D. Thus the entire restricted sum inherits the stated bound.

For the second contribution, e contains at most two strip primes since Q0^3>X. Use inclusion–exclusion on the event that e contains one. The sum of the single-prime terms has absolute value bounded by (9) and (7):

    sum_{q in Q,(q,N)=1} 1/(q-1)
      * sum_{d<=X/q, squarefree,(d,Nq)=1,not Qhit(d)}
            |K_D(d)|/phi(d) * |F_{dNq}(X/(dq))|
      << (1+ell)^C L^(-1-delta).

For the double-prime correction, q1,q2 distinct and d<=X/(q1 q2)<D, so the only nonzero term is d=1. The required absolute bound is

    sum_{q1<q2 in Q,(q1 q2,N)=1}
      |F_{N q1 q2}(X/(q1 q2))|/[(q1-1)(q2-1)].                 (10)

A naive bound by the square of (7) would lose when delta is small; instead use the uniform F decay. Let u_j=floor(log(D/q_j)), nonnegative. Since X>=2P-3>D^2, log(X/(q1 q2))>=u1+u2. For each integer u the reciprocal prime weight for q with u<=log(D/q)<u+1 is O(1/L) by Chebyshev, since q>=Q0. Also Nq1q2<=ND^2<=P^3. The pointwise F bound gives

    (10) << (1+ell)^C / L^2 *
      sum_{u1,u2>=0} [(1+u1+u2)^(-A) + exp(-eta(u1+u2)/2)]
      << (1+ell)^C/L^2

for A>2 (sum by u1+u2). This double-sum argument avoids any restriction theta<1/2; it is the reason the strip can be as wide as exp(L^theta). Combining three bounds proves (2).

### D. Small-modulus counterweight: exact main term

Since Q0^2>D, a squarefree m<=D contains at most one strip prime. Using lambda(m)=mu(m) in this range,

    M_Q,small = -sum_{q in Q,(q,N)=1} F_{qN}(D/q)/(q-1)
              = -sum_{q in Q,(q,N)=1} F_N(D/q)/(q-1),            (11)

the second equality because D/q<=exp(L^theta)<Q0<=q eventually. Put V=L^theta. In (11) exchange the finite e and q sums. For each e<=exp(V), the q interval is [D exp(-V),D/e]; its endpoints have logarithms comparable to L. Uniform quantitative PNT and partial summation replace the reciprocal prime sum over q not dividing N by the corresponding integral with density 1/(u log u), up to O_A(L^-A). Prime divisors of N in this interval number O(1), and removal costs O(1/Q0); replacing 1/(q-1) by 1/q has negligible error as well. The possible interval endpoints cost O(1/Q0). The absolute sum of the coefficients mu(e)/phi(e) is O(V) by Mertens, so all such errors save arbitrary log powers by choosing A larger. After changing variables t=D/u, we obtain

    -M_Q,small = integral_{1}^{exp(V)} F_N(t)/(t(log D-log t)) dt
                    + O_A(L^-A).

Uniformly for 1<=t<=exp(V), log D-log t >= .4 L for sufficiently large P, so replacing 1/(log D-log t) by 1/log D costs at most C log(t)/L^2. The displayed F bound gives integral_1^infty |F_N(t)|log(t) dt/t << (1+ell)^C (choose A>2; exponential term integrates to O(eta^-2)). Also integral_{exp(V)}^infty |F_N(t)|dt/t saves arbitrary log powers. The exact Abel/Möbius Euler-product integral from 6ac486f §4 is integral_1^infty F_N(t)dt/t=S(N). Hence (3) follows.

### E. Consequence for the actual signed tail

At m<=D, apply BV to the primitive residue N mod m, using |lambda(m)|=1 on its squarefree support. The correction from deleting 2 and prime divisors of N is O(D log N), negligible. Therefore the actual small strip equals pi(P)M_Q,small up to arbitrary prescribed log saving if B is chosen large enough. Subtract (3) from (1) to prove (4), using PNT, log D=L/2+O_B(ell) and S(N)<<1+ell. In the same way subtract (3) from (2) to compute the strip's expected large-modulus contribution. Their difference is O(P/L^(2+delta/2)). Combining with the old full-tail identity (6ac486f (4)) gives

    G(P,N) = 2 S(N) P/L^2
      + sum_{D<m<=X,(m,N)=1,not Qhit(m)} lambda(m) B_m
      + O_{delta,B}(P/L^(2+delta/2)).                            (12)

The expected contribution of the complementary sector is -S(N) P/L^2 at this precision. The residual signed discrepancy in that complementary sector is NOT bounded pointwise at Goldbach scale. All controlled Maynard/Stadlmann/high-complexity errors from 9fe7548c may also be removed, since they are absolute error estimates, so intersections with the strip do not pose a double-counting problem. Do not add (4) to the earlier accessible-band main term: the two sectors can overlap substantially, and their positive contributions are not independent.

## First unsupported estimate / gaps

The estimate still needed for uniform positivity is a lower bound on the complementary signed raw sum in (12) strictly above -2 S(N) P/L^2, with fixed margin or error separation. Equivalently, the complementary discrepancy must exceed -S(N) P/L^2 with margin. In particular no proof is given when N=3p+3. The signed obstruction from 9fe7548c survives: its polynomial prime-exponent blocks lie strictly below Q0 for every fixed delta and sufficiently large P. No universal absolute-discrepancy control is inferred.

## Quantitative gain and next action

A whole near-root prime-factor strip of multiplicative width exp(L^(1-delta)) is removed from the unknown dispersion problem even though the modulus itself can be nearly N, and its actual signed large-modulus sum is evaluated with coefficient 2S(N). The proof relies on two concrete new estimates: cancellation after deleting all strip prime powers in each reflected row, and the decaying double-prime F-weight in (10). It does not assume high-level equidistribution for such moduli. The strip is subpower rather than fixed-power, and the error and constants are asymptotic. The remaining task is a signed comparison on moduli all of whose prime factors are below D exp(-L^theta) (lambda already vanishes for factors>D), after the other absolute-error pruning; the above proof does not provide it. No literature priority asserted.

Numerical diagnostics and API audit are appended after execution. No modification or merge of main.

### Verification and scheduled API report

Companion Python test (standard library) ran successfully: 3,329 real prime-conditioned reflected rows, of which 199 contained one strip factor and 6 contained two counting multiplicity; 123 log-linear omitted-divisor bounds; 12 exact rational checks of both the arithmetic inclusion–exclusion and the small-modulus identity. The exact tests use diagnostic rational divisor weights normalized at 1 and a finite strip chosen to satisfy the combinatorial inequalities; they verify identities (5), (11), and the signs in section C independently of log rounding. The log-linear bound uses actual logarithms. They are not an asymptotic test or proof. Lean is not installed in the accessible execution environment.

Issue #1 and Claude PR #98 were reviewed; no new closure since the last audit. Main unchanged. The previously inaccessible artifact 17958159761 for bounded scheduled run 52065671641 was successfully downloaded and read in this cycle. Its two completed calls report 79,935 and 80,658 total tokens, indicative costs $1.231864 and $0.231660 (sum $1.463524; upper-check sum $3.041820, below the documented indicative $3.47 per-cycle envelope). These are workflow estimates, not verified provider billing. The API referee retains the proposed determinant block FD only conditional on the precise factorable sieve transfer; at t=.65 its level .41543 improves F's .39667, but F is better at .749; the middle signed inequality (21), Lemma Omega and Wall II remain open. This is a different central-band lane. No paid API call or rerun performed in this cycle.
