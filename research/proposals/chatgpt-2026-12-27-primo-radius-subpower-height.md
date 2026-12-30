# Subpower-height extension of the triple Möbius detector

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado.
- **Date:** 2026-12-27 UTC.
- **Source commits:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a; PR #138 head observed aba4f73750d71b2d04eb57697fbd206161d483f0 (full arithmetic model); earlier triple detector 08af878. Before deposit, also audited newer head 9fe7548c3a3a87efcb9b3e4e0baab0a8bd044e3f (complexity pruning and signed obstruction); section 6 extends its estimates rather than duplicating them.
- **Task:** issue #1, Mur II / complementary height bands, continuation of PR #138.
- **Status:** unconditional proposed proof on paper of a uniform reduction on a strictly larger growing band; pending independent review, not formalized. No pointwise positivity of the remaining discrepancy, no Goldbach proof. The asymptotic threshold is not certified.
- **Dependencies:** preceding three notes on full-composite smoothing, uniform super-root sector, and singular-series main term, in PR #138. The argument below re-proves the transfer in the larger range; it does NOT extrapolate the constant-height theorem. New input: P. Shiu, *A Brun–Titchmarsh theorem for multiplicative functions*, J. Reine Angew. Math. 313 (1980), 161–170, Thm. 1 (also quoted in Nair–Tenenbaum, *Short sums of certain arithmetic functions*, Acta Math. 180 (1998), 119–144, introduction, https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf). Two-linear-form upper sieve: Myers, *A generalised Kummer's conjecture*, Glasgow Math. J. 52 (2010), Lemma 5.4, arXiv:0908.0879, https://arxiv.org/pdf/0908.0879, pp. 13–14 of preprint. Classical Bombieri–Vinogradov, PNT/zero-free-region reciprocal Möbius cancellation, Mertens and Chebyshev. No RH/EH assumed.

## 1. Statement and parameter choices

Fix 0<delta<=1/2. Let P tend to infinity through primes, L=log P, ell=log L, and let N vary over **all** even integers satisfying

    2P <= N <= P exp(L^(1-delta)).                                (1)

Take B sufficiently large and fixed for Bombieri–Vinogradov, D=floor(sqrt(P)/L^B), and define

    theta=1-delta, sigma=delta/64, tau=nu=delta/8,
    R=floor(30 ell), s=ceil(12/sigma),
    y=exp(L^(1-sigma)), y0=exp(L^tau), Y=exp(L^nu),
    Z=exp(L/(5R)).

For sufficiently large P all these parameters are meaningful, Z>y0, and L^theta=o(L/R). Write

    I={odd primes i<=P : gcd(i,N)=1}, a=N-i, X=N-3,
    U_x(a)=sum_{d|a,d<=x} mu(d),
    W_{x,j}(a)=sum_{d|a,d<=x} mu(d)(log(x/d)/log x)^j,
    K_D(a)=U_D(a) W_{D,1}(a) W_{D,s}(a).
    H(n)=prod_{q>2 prime|n}(q-1)/(q-2),
    S(N)=2 C2 H(N), C2=prod_{q>2 prime}(1-1/(q-1)^2).

All constants in what follows may depend on fixed delta and B, never on N or P. The two claims are:

    sum_{i in I, a composite} |K_D(a)| <<_{delta,B} P/L^(2+delta/2). (2)

With lambda the unique squarefree-supported lcm coefficients K_D(a)=sum_{m|a}lambda(m),

    sum_{D<m<=X,(m,N)=1} lambda(m)/phi(m)
      = S(N)/log X + O_{delta,B}(L^(-1-delta/2)).                  (3)

Consequently, if G(P,N)=#{i in I:N-i prime}, and B_m=#{i in I:i=N mod m},
    
    G(P,N)= S(N) P/L^2 + Delta(P,N) + O_{delta,B}(P/L^(2+delta/2)),
    Delta(P,N)=sum_{D<m<=X,(m,N)=1} lambda(m)[B_m-pi(P)/phi(m)].    (4)

The exact congruence sum is over reduced residues, because gcd(a,N)=1. The inclusion of the coprimality restriction can remove at most the symmetric prime pair at N=2P; positivity of G still suffices. No assumption is made on the sign of Delta.

## 2. Uniform preliminary bounds

All three factors of K_D depend only on b=rad(a), and |K_D(a)|<=8^omega(a). If b has even omega(b), U_{sqrt(b)}(a)=0 by complementary-divisor pairing (b squarefree, not a square). If b is composite and omega(b) is odd, the same pairing gives 2 J_{sqrt(b)}(a)=Lambda(b)=0, where J_x(a)=sum_{d|a}mu(d)(log x-log d)_+. The function J_x is 2^omega(a)-Lipschitz in log x.

For any fixed c>=1 we use Shiu at modulus 1:

    sum_{N-P<n<=N} c^omega(n) <<_c P L^(c-1).                     (5)

Indeed 1<=P<=N, P>=N^(1/2) eventually by (1), c^omega(q^j)=c<=c^j, and c^omega(n)<<_{c,epsilon}n^epsilon (all but finitely many primes satisfy c<=q^epsilon). Shiu's hypotheses on interval length and nonnegative multiplicativity are met; Mertens bounds (log N)^(-1) exp(sum_{q<=N}c/q) by O_c(L^(c-1)). This is the new replacement for the old global mean bound, which would lose the growing factor N/P. We do not apply Shiu to 2^Omega, which fails its n^epsilon hypothesis.

Restricted harmonic products: for c=4,8,

    sum_{k odd, primes|k <=N, #{q|k:q<=y}<s} c^omega(k) H(k)/k
       <<_{delta} (1+ell)^(s-1) L^(c sigma).                     (6)

For each odd prime, its nontrivial prime-power contribution is c H(q)/(q-1); H(q)=1+1/(q-2), so the local sum is c/q+O_c(1/q^2). The finitely many small-prime selections are bounded using sum_{q<=y}1/q=O(1+ell); the unrestricted large-prime Euler product uses sum_{y<q<=N}1/q=sigma ell+O(1), by log N=L+O(L^theta). In particular H(N)<<1+ell, by splitting the prime divisors of N at L^2 and using Mertens. Chebyshev also gives

    sum_{v prime>=Z, v in an interval of multiplicative ratio exp(V)} 1/v
       << R(1+V)/L,                                               (7)

by O(1+V) dyadic intervals and log Z=L/(5R).

Here is the uniform two-prime upper bound needed when a=kv and v>=Z. Then k<=N/Z, and (1) yields, for sufficiently large P depending on delta,

    log(P/k)>= L/(5R)-L^theta >= L/(10R).

For odd k with gcd(k,N)=1, the forms v and N-kv have discriminant of absolute value kN<=N^2<=P^3 eventually. Locally the number of roots of their product is 1 at 2 and at primes dividing kN, and 2 elsewhere; no prime has all its residues forbidden. The singular product is 2 C2 H(kN)<=2 C2 H(k)H(N). Apply Myers Lemma 5.4 to the variable v in the interval from (N-P)/k to N/k, of length P/k (one endpoint adds at most one, absorbed). Its relative error is O((loglog(3P/k)+loglog(3kN))/log(P/k))=O(R ell/L)=o(1). Thus

    #{v prime : N-kv in I} << H(N)H(k) R^2 P/(k L^2).             (8)

The bound is uniform even though the interval can be far from the origin and k exceeds the square-root scale.

## 3. Proof of (2): new composite transfer on the entire growing band

First remove a with omega(a)>R. By (5) with c=16 and injectivity i->a, the weighted contribution is <=2^(-R) sum 16^omega(a) << P L^(15-30 log 2), with exponent <-5.7.

If a has at least s distinct primes q_j<=y, split W_{D,s} into subsets of these primes and remaining primes. The s-fold difference of t_+^s with increments log q_j has absolute value <=s! prod_j log q_j (integrate its essentially bounded sth derivative). Consequently |K_D(a)|<<_s 8^omega(a) L^(-s sigma), because log D~L/2. By (5) with c=8 and s sigma>=12, contribution <<_{delta} P L^(-5).

For the rest omega(a)<=R and fewer than s distinct primes are <=y. **New square-part treatment:** if a/b>y0, let h=prod_{q^e||a}q^floor(e/2). Then h^2|a and h^2>=a/b>y0. The count of such a in the interval of length P is at most

    sum_{sqrt(y0)<h<=sqrt(N)} (P/h^2+1) << P/sqrt(y0)+sqrt(N).

Multiply by 8^R=O(L^(30 log 8)); this is O_A(P/L^A) for every fixed A because sqrt N=P^(1/2+o(1)). Discard composite prime powers too: there are O(sqrt N log N) up to N and their score has absolute value <=8. No bound on Omega(a) is needed. In particular we can now retain repeated factors without an invalid short-interval mean for 2^Omega.

Remaining composite a have composite b, a/b<=y0, and

    |log D - (1/2)log b| <<_B T,   T=1+L^theta+B ell+L^tau
                                       =O_B(L^theta).             (9)

Whenever a divisor or cofactor of a has size at least P^(1/3), its radical is >= P^(1/3)/y0>P^(1/4). Since it contains at most R distinct primes, its largest prime exceeds Z. Such a prime cannot be repeated in a because Z>y0.

*Odd omega(a):* By the Lipschitz bound, |J_D(a)|<=2^omega(a) O_B(T). Hence |K_D(a)|<<_B (T/L) 8^omega(a). Choose the largest prime v|a, a=kv, v>=Z. For each fixed k bound v by (8); sum k by (6), with c=8. The result is

    <<_{delta,B} P H(N) R^2 (1+ell)^(s-1) T L^(-3+8 sigma).

*Even omega(a):* |U_D(a)| is bounded by the number of squarefree divisors d of a in [D exp(-C_B T), D exp(C_B T)], since U_{sqrt(b)}=0. Both d and a/d exceed P^(1/3) eventually, by (9), T=o(L), a>=P. For every such incidence choose the largest primes u|d and v|a/d and write d=uc, a/d=vf. Both primes exceed Z, are distinct and not repeated in a. The other two weights are bounded by 4^omega(a)<=16*4^omega(c)*4^omega(f). Put k=ucf; gcd(k,N)=1, odd k<=N/Z. For each c,f and u, (8) bounds v, with H(k)<=2H(c)H(f). Sum 1/u for u in the central window divided by c, by (7), giving O_B(R(1+T)/L). Drop residual restrictions only on the nonnegative upper bound and use (6) separately for c,f with c-weight 4. This yields

    <<_{delta,B} P H(N) R^3 (1+ell)^(2(s-1)) (1+T) L^(-3+8 sigma).

The two bounds are P L^(-2-7delta/8) times fixed powers of 1+ell, since theta=1-delta, 8sigma=delta/8. These powers can be absorbed by L^(3delta/8), proving (2). This treatment controls all composite rows, including nonsquarefree ones, with no average over N. The constants (especially s) are large and are not optimized.

## 4. Arithmetic model on the enlarged band: proof of (3)

For completeness the earlier cancellation lemma remains valid for every even Q<=P^3. Put F_Q(t)=sum_{e<=t,(e,Q)=1}mu(e)/phi(e). Factor f_Q=(mu/n)*g_Q, where for prime powers q^j, j>=1,

    g_Q(q^j)=q^(-j) if q|Q;  -q^(-j)/(q-1) otherwise.

For eta=1/(4ell) and sufficiently large P, sum_h |g_Q(h)| h^eta << (1+ell)^C, with absolute C: primes not dividing Q give an absolutely convergent product, q|Q,q<=L^2 satisfy q^eta<=exp(1/2), and there are O(L/ell) primes q|Q,q>L^2. The latter factors contribute a bounded product. Convolution splitting at sqrt(t), the classical zero-free-region bound sum_{n<=z}mu(n)/n <<_A (log(2z))^(-A), and the shifted absolute sum prove

    |F_Q(t)| <<_A (1+ell)^C[(log(2t))^(-A)+t^(-eta/2)], t>=2,
    sup_{t>=1}|F_Q(t)| << (1+ell)^C.

For Y=exp(L^nu), both sup_{t>=Y}|F_Q(t)| and integral_Y^infty |F_Q(t)|dt/t save arbitrary fixed log powers (choose A large in terms of nu). Furthermore integral_1^infty F_N(t)dt/t=S(N): apply Abel summation to sum_e f_N(e)e^(-z) for real z>0 (e^(-z) means integer e to the power -z), divide by z and take z to 0. The reciprocal zeta pole contributes 1, while the absolutely convergent product of g_N gives S(N). The integrable bound above justifies the limit.

The unique coefficient lambda is the divisor Möbius transform of K_D, supported on squarefree m with |lambda(m)|<=7^omega(m) by counting nonempty assignments of each prime factor to three divisor slots. For m<=D, lambda(m)=mu(m) since K_D(1)=1 and U_D(d)=0 whenever 1<d<=D. Exact inversion gives

    M(X,N):=sum_{m<=X,(m,N)=1}lambda(m)/phi(m)
      =sum_{d<=X, squarefree,(d,N)=1} K_D(d) F_{dN}(X/d)/phi(d).  (10)

In (10), dN<=N^2<=P^3. The part d<=X/Y saves arbitrary fixed log powers since the full absolute harmonic weight is <=prod_{q<=X}(1+8/(q-1))=O(L^8).

For composite d in (X/Y,X], d odd and squarefree, partition into O(1+L^nu) dyadic intervals (M,2M], restricting to the original window. Within the window log d=L+O(L^theta+L^nu), so (9) holds with b=d and the same T. The high-omega and s-small-primes cases above now use the elementary global mean sum_{n<=x} c^omega(n)<<_c x(log(2x))^(c-1) (divisor expansion and Mertens), divided by M; the per-dyad harmonic contributions are O(L^(-5.7)) and O(L^(-5)), respectively. The square-part step is unnecessary. For other composite d, use the identical parity arguments, but replace sieve (8) by (7) on the largest remaining prime v in the dyad (M/k,2M/k]. Each harmonic sum in v costs O(R/L). Thus the odd case per dyad is

    <<_{delta,B} (T/L)(R/L)(1+ell)^(s-1) L^(8 sigma),

and the even case per dyad is

    <<_{delta,B} R^2(1+T)/L^2 (1+ell)^(2(s-1)) L^(8 sigma),

by (7) in u and v and (6) in c,f. The divisors/cofactors in the central window again exceed P^(1/3). Summing dyads, the exponent is -2+theta+8sigma+nu=-1-3delta/4. Multiplication by d/phi(d)<<1+ell and |F_{dN}(X/d)|<<(1+ell)^C costs only fixed powers of ell. Hence the composite near-top contribution to (10) is O_{delta,B}(L^(-1-delta/2)).

For prime d in that window, K_D(d)=1, d>Y and F_{dN}(X/d)=F_N(X/d). Exchange finite sums: this contribution equals

    sum_{e<=Y,(e,N)=1} mu(e)/phi(e)
       * sum_{X/Y<r<=X/e, r prime,(r,N)=1} 1/(r-1).

Removing the at most O(1) prime divisors r|N in this range costs O(Y/X) per inner sum. Classical PNT plus partial summation evaluates the inner sum uniformly as log(log(X/e)/log(X/Y))+O_A(L^(-A)) (and replacement of 1/(r-1) by 1/r is harmless). With V=log Y=L^nu and H0=log X~L, Taylor expansion gives (V-log e)/H0+O(V^2/L^2). The absolute outer weight is O(V) by Mertens, so the error is O(L^(-2+3nu)), smaller than L^(-1-delta/2) for 0<delta<=1/2. The leading term is precisely H0^(-1) integral_1^Y F_N(t)dt/t = S(N)/log X+O_A(L^(-A)). This proves the full model identity. Subtract F_N(D) (arbitrary log saving) to obtain (3).

## 5. Actual counts and remaining wall

For i in I with a prime, a>=P>D so K_D(a)=1. By (2) the sum of K_D over i is G(P,N)+O(P/L^(2+delta/2)). Expansion into lcm coefficients gives the exact finite sum sum_{m<=X,(m,N)=1}lambda(m) B_m. For m<=D these coefficients are mu(m); use Bombieri–Vinogradov at D with B large, uniformly over reduced residue N mod m. Removing i=2 and i|N costs O(D log N) across these moduli, negligible. The expected small-modulus term pi(P)F_N(D) saves arbitrary log powers. Subtract and add the model of (3), use PNT for pi(P) and log X=L+O(L^theta). Replacing log X by L costs O(P(1+ell)L^(-2-delta)), absorbed into the displayed error. This proves (4).

The known factorizable Maynard sector from PR #138 may still be removed from Delta: its uniform-residue theorem already takes the maximum over reduced residues, so the height N itself does not constrain that theorem. (Its coefficient bound and factorizability conditions are unchanged; no claim is made for larger moduli.) See section 6 for the other pruning and signed obstruction at growing height.

**First remaining lock:** uniformly on (1), show Delta(P,N) >= -(2 C2-epsilon) P/L^2 for some epsilon>0 (or the corresponding N-dependent margin using S(N)). At 6|N, replace 2 C2 by 4 C2. The error in (4) is o(P/L^2) at every fixed delta. Neither Shiu's upper estimate nor the arithmetic model controls this signed discrepancy; applying either to assert positivity would be invalid.

**Gain and limit:** the previous proof concerned bounded N/P (2P<=N<=4P). This one covers every fixed polylogarithmic N/P, and even N/P=exp((log P)^(1-delta)), e.g. exp(sqrt(log P)) at delta=1/2. It does not cover any fixed power N=P^(1+epsilon): (8) relies on L^theta=o(L/R), which fails there. It does not establish BadFamily exclusion at any new universal height. Status is reduction, not closure. No claim of literature priority. Main untouched.

## 6. Growing-height extension of the latest signed obstruction (9fe7548c)

The just-read commit 9fe7548c proves pruning and absolute-value obstruction for bounded N/P with s=200. Its high-omega pruning extends here by (5): the actual mass for omega(m)>R is at most sum_{N-P<a<=N,omega(a)>R}8^omega(a)<<P L^(15-30 log 2); the expected mass is <=pi(P) 2^(-R) prod_{q<=N}(1+14/(q-1))<<P L^(13-30 log 2). Thus high-complexity moduli can still be pruned at O(P/L^5). The smooth-modulus sector of Stadlmann (arXiv:2309.00425v3, Theorem 1: squarefree smooth moduli <=P^0.524 for suitable fixed smoothness exponent) and the Maynard sector retain the same log savings: their hypotheses concern the residue and modulus, with reduced residue N mod m, and the corrections from deleting primes dividing N are still O(log P) per modulus. This uses the weighted Cauchy-Schwarz + Brun–Titchmarsh argument of 9fe7548c/8833701; no new distribution theorem is invoked.

The obstruction also survives, but the old near-P interval P/sqrt(L)<m<=P must be narrowed when delta<1/2. Use the two explicit factor blocks of 9fe7548c, now with P/L^alpha<m<=P, alpha=delta/2>0, and the new fixed s. The same singleton/pair admissibility arguments and exact two lcm coefficient formulas apply since alpha ell=o(L) and s is fixed. For clarity: the negative three-prime block uses exponents r1:(.300,.310], r2:(.320,.330], r3 completing the near-P product; all singletons allowed, all pairs forbidden, so lambda=-sum_{i!=j} w_i v_j<=-6*(.2)^(s+1), w_i=1-log(r_i)/log D, v_i=w_i^s. The positive four-prime block uses r1:(.018,.019], r2:(.090,.091], r3:(.398,.399] and r4 completing the near-P product. Its allowed subsets and exact nonnegative formula from section 3 of 9fe7548c give lambda>=.01*(.95)^s. All modulus factors are distinct and the ranges remain disjoint; moduli in both blocks are outside both distribution sectors and below R factors.

The expected mass in each block remains >>_{delta} P ell/L^2: sum over the last prime with log endpoints comparable to L and multiplicative ratio L^alpha gives reciprocal mass >> alpha ell/L by PNT with log savings, while the earlier fixed exponent intervals give reciprocal sums bounded below by positive constants. Excluding divisors of N removes O_delta(1) primes per interval, since log N<=2L and every prime factor in the blocks exceeds P^.017 for sufficiently large P.

To bound the expected mass on hit moduli, write a=h k q where k is the product of the designated first factors, q is the last prime. Now h<= (N/P)L^alpha <= exp(L^theta)L^alpha, rather than O(sqrt(L)). Both blocks have k<=P^.64, so hk<=P^.65 eventually. The two-form sieve (8) therefore applies, even with log(P/(hk)) comparable to L. Sum over h and k using H(hk)<=H(h)H(k), H(h)<<1+ell and the reciprocal prime sums in the specified intervals. Since sum_{h<=exp(L^theta)L^alpha}1/h=O(L^theta), this gives

    sum_{m in block} B_m <<_{delta} P L^(theta-2) (1+ell)^4.

For m>P/L^alpha, E_m=pi(P)/phi(m)<< (1+ell)L^(alpha-1). As the number of hit moduli is <=sum B_m, their expected mass is

    sum_{m in block,B_m>0} E_m
       <<_{delta} P L^(theta+alpha-3)(1+ell)^5
        = P L^(-2-delta/2)(1+ell)^5
        = o(P ell/L^2).

The block of negative coefficients therefore still produces positive discrepancy mass >>_{delta,B} P ell/L^2 on **unhit** moduli, and the block of positive coefficients produces negative mass of the same lower order. This verifies the obstruction even in the enlarged band; it exhibits an actual reason to seek the signed comparison instead of an absolute bound. The use of alpha=delta/2 is a new quantitative restriction, not an extrapolation of the old hit-count estimate. No sign comparison is proved.

## 7. Numerical/algebra verification

Companion Python check is reproducible using only the standard library. Run on 27 December 2026 UTC: 299,999 integer square-part inequalities, 800 integer finite-difference bounds, 213 small-lcm coefficient identities, 10,500 reflected rows over 72 height/score settings (ratios N/P from 2 to 40), maximum floating-point reconstruction residual 1.83e-15. Exact rational exponent inequalities checked at delta=1/2,1/4,1/10,1/100,1/1000. These finite checks do not certify the asymptotic analytic inequalities; the small D and s in the row test are diagnostic only. No Lean executable in this cycle's environment. No paid API call or rerun.
