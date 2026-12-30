# Smallest-prime harmonic damping: logarithmic-height extension and a wider signed strip

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado.
- **Date:** 2026-12-27 UTC.
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a; PR #138 head 6c2ca5f65744852c38e594901f7bcc50cd54d285.
- **Task ID:** issue #1, Mur II, complementary heights and signed dispersion.
- **Status:** proposed unconditional paper proof, pending independent audit. A new harmonic lemma and quantitative transfer/model calculation, not a proof of either wall or Goldbach. No finite threshold is certified.
- **Assumptions:** Shiu, *A Brun–Titchmarsh theorem for multiplicative functions*, J. Reine Angew. Math. 313 (1980), 161–170, Thm. 1 (modulus 1; also Nair–Tenenbaum, Acta Math. 180 (1998), introduction https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf); Myers, *A generalised Kummer's conjecture*, Glasgow Math. J. 52 (2010), Lemmas 3.2 and 5.4, https://arxiv.org/pdf/0908.0879 (prime-count BV and uniform upper sieve for two linear forms); classical quantitative PNT, Mertens, Chebyshev, and classical zero-free-region Möbius bound M(x)=O(x exp(-c sqrt(log x))). No RH, EH, or conjectural pair input.
- **Dependencies:** PR #138, 6ac486f (subpower-height parity transfer and arithmetic model), da2dcad (signed top-prime strip), aba4f737 (Abel integral for singular series), 9fe7548c (absolute-discrepancy obstruction). This note re-proves the composite and model estimates with a DIFFERENT fixed smoothing degree and a new uniform-smallest-primes estimate; it does not vary an implicit constant depending on the former delta.

## Statement

Fix 0<epsilon<=1, put L=log P, ell=log L, V=L/ell^(1+epsilon). Let P tend to infinity through primes and N vary over all even integers satisfying

    2P <= N <= P exp(V).                                          (1)

Take B sufficiently large and fixed, D=floor(sqrt(P)/L^B), X=N-3, s=64, R=floor(30 ell). Define as before

    I={odd primes i<=P:(i,N)=1}, a=N-i,
    U_D(a)=sum_{d|a,d<=D} mu(d),
    W_{D,j}(a)=sum_{d|a,d<=D} mu(d)(log(D/d)/log D)^j,
    K_D(a)=U_D(a) W_{D,1}(a) W_{D,s}(a)=sum_{m|a}lambda(m),
    B_m=#{i in I:i=N mod m}, G(P,N)=#{i in I:N-i prime},
    H(n)=prod_{p>2 prime|n}(p-1)/(p-2), S(N)=2 C2 H(N),
    C2=prod_{p>2 prime}(1-1/(p-1)^2).

All constants are uniform in N,P, may depend on fixed B,epsilon,s. The proposed conclusions are

    sum_{i in I,a composite}|K_D(a)| << H(N) P/(L^2 ell^(1+epsilon)), (2)
    sum_{D<m<=X,(m,N)=1}lambda(m)/phi(m)
       = S(N)/log X + O(H(N)/(L ell^epsilon)),                    (3)
    G(P,N) = S(N) P/L^2 + Delta + O(H(N)P/(L^2 ell^epsilon)),
    Delta=sum_{D<m<=X,(m,N)=1}lambda(m)[B_m-pi(P)/phi(m)].          (4)

This is a relative o(1) error on the singular-series scale, not a uniform absolute o(P/L^2) assertion when H(N) can grow. The new band is strictly larger asymptotically than P exp(L^(1-delta)) for ANY fixed delta>0, because L^delta/ell^(1+epsilon)->infinity. For example epsilon=1 gives N<=P^{1+1/(log log P)^2}.

Additionally set Q={q prime : D exp(-V)<=q<=D} and hit(m)=[some q in Q divides m]. The wider complete strip satisfies

    sum_{D<m<=X,(m,N)=1,hit(m)}lambda(m)B_m
       = 2 S(N)P/L^2 + O(H(N)P/(L^2 ell^epsilon)),                (5)

with the same estimate for its expected sum (replace B_m by pi(P)/phi(m)). The signed discrepancy of this entire strip is therefore of the error order in (5); it cannot be treated as an absolute-discrepancy bound.

## 1. New smallest-prime harmonic lemma

For odd n with distinct prime factors p1<...<pr all <=Z0, put

    rho_s(n;Z0)=prod_{j<=min(s,r)} log(p_j)/log Z0,

with empty product 1. For any fixed c>=1, gamma>0, h>=0, and integer s with gamma*s>c,

    sum_{n odd, all prime factors<=Z0}
       c^omega(n) H(n)^h rho_s(n;Z0)^gamma/n <<_{c,gamma,h,s} 1    (6)

uniformly for Z0>=3. The sum is over ALL positive n with allowed primes, without a size cutoff; repeated powers may occur. This is the new mechanism replacing the coarse restricted-harmonic bound L^(c sigma)(1+ell)^(s-1).

Proof: summing nontrivial powers of an odd prime p contributes
    b_p=c H(p)^h/(p-1)=c/p+O_{c,h}(p^-2).
Chebyshev and partial summation yield, for t>=3,
    sum_{3<=p<=t} b_p (log p)^gamma <<_{c,h,gamma} (log t)^gamma.
For r<s the contribution of sets of r primes is bounded by the r-th power of this weighted sum at Z0, divided by (log Z0)^(r gamma) and r!, so O(1). When r>=s, write t=p_s. First choose s-1 smaller primes, then arbitrary primes >t; the latter Euler product is
    prod_{t<p<=Z0}(1+b_p) << (log Z0/log t)^c
by Mertens. The choices below t cost at most a constant times (log t/log Z0)^((s-1)gamma). Include t itself and sum:
    << sum_{3<=t<=Z0, t prime} b_t (log t/log Z0)^(s gamma-c) << 1,
since s gamma-c>0. This proves (6). Constants are fixed; no asymptotic estimate with a growing s is used.

In the rest take Z0=P^2, omit it in rho_s. Finite differences give

    |W_{D,s}(a)| <<_s 2^omega(a) rho_s(a).                         (7)

Indeed split the squarefree divisors into subsets of the r=min(s,omega(a)) smallest distinct primes and the remaining primes. The r-th difference of t_+^s, with increments log p_j, is bounded by s!/(s-r)! times (log D)^(s-r) times their product when t<=log D. Divide by (log D)^s; log D~L/2 and log Z0=2L, so the normalization change contributes a fixed factor <=5^s for sufficiently large P. For a=1 the formula is immediate. This bound is valid regardless of multiplicity of prime factors.

For n1|n, rho_s(n)<=rho_s(n1), since adding distinct prime factors can only lower the product of the smallest s normalized factors (all<=1). In particular, if c,f both divide a, even with common factors, then
    rho_s(a) <= sqrt(rho_s(c)rho_s(f)).
No coprimality of c,f is required. This square-root form avoids incorrectly multiplying two overlapping sets of smallest primes.

## 2. Actual composite transfer: proof of (2)

By Shiu with length P>=N^(1/2), sum_{N-P<a<=N}16^omega(a)<<P L^15. The part omega(a)>R of the composite score contributes at most 2^-R times this, i.e. O(P L^-5.7), since |K_D(a)|<=8^omega(a). The hypotheses f(p^j)=16<=16^j and f(n)<<_eta n^eta for every eta>0 hold. Treat large square part as follows: write b=rad(a), y0=exp(ell^2). If a/b>y0, a has a square divisor h^2 with h>sqrt(y0) (take exponents floor(e_p/2)). The count is <=sum_{h>sqrt(y0),h<=sqrt(N)}(P/h^2+1)<<P/sqrt(y0)+sqrt(N); multiplying by 8^R loses only a fixed power of L, so gives arbitrary log saving. Composite prime powers also cost arbitrary log saving (<=O(sqrt(N)log N) rows, score <=8). Thus retain omega(a)<=R, b composite, a/b<=y0.

Set T=1+V+B ell+ell^4, so T=O_B(V) eventually. Since P<=a<=N, 
    |log D-(log b)/2| <<_B T.
For squarefree b, complementary-divisor pairing gives U_{sqrt b}(a)=0 for even omega(a) and J_{sqrt b}(a)=0 for odd omega(a) when b is composite, where J_x(a)=sum_{d|a}mu(d)(log x-log d)_+. The latter follows by pairing d,b/d and using the complete linear Möbius sum zero for composite squarefree b. J is 2^omega(a)-Lipschitz in log x.

Any divisor/cofactor of a with size >=P^(1/3) has radical >=P^(1/3)/y0>P^(1/4). Its largest prime is >=P^(1/(5w)) for any w>=omega(a). For w<=2R+2, that prime exceeds y0, so it cannot be repeated in a. If a=kv with a selected such prime v, then
    log(P/k)>=log v-log(N/P)>=L/(5w)-V >= L/(10w)
for all sufficiently large P, because w<=2R+2=O(ell), V=L/ell^(1+epsilon). This is where epsilon>0 is used.

For fixed odd k coprime to N, Myers Lemma 5.4 applied to v and N-kv, with v in [(N-P)/k,N/k], gives
    #{v prime: N-kv in I, v>=P^(1/(5w))}
       << H(N)H(k) w^2 P/(k L^2)                                 (8)
whenever k admits such a row and w<=2R+2. Local root counts are 1 at 2 and primes dividing kN, 2 elsewhere. The singular factor is 2 C2 H(kN)<=2 C2 H(k)H(N); the discriminant kN<=P^3 and interval log length >=L/(10w) give relative error O(w ell/L)=o(1). One endpoint may add a bounded count, absorbed. In the sums below sum only over k for which the size condition holds when applying (8); restrictions can then be dropped in positive majorants. Chebyshev at v>=P^(1/(5w)) similarly bounds the reciprocal-prime mass in any multiplicative interval of ratio exp(U) by O(w(1+U)/L).

*Odd omega(a):* Lipschitz and (7) yield |K_D(a)|<< (T/L)8^omega(a)rho_s(a). Select largest prime v, a=kv, w=omega(k)+1=omega(a); v not repeated as above. Since rho_s(a)<=rho_s(k), (8) and 8^omega(k)w^2<<16^omega(k) show the weighted sum is at most
    << H(N)P T/L^3 * sum_k 16^omega(k)H(k)rho_s(k)/k
    << H(N)P T/L^3
by (6), c=16,gamma=1,h=1.

*Even omega(a):* |U_D| is bounded by the number of squarefree divisors d in [D exp(-C_B T),D exp(C_B T)]. Both d and a/d exceed P^(1/3) eventually. For each incidence write d=uc, a/d=vf, selecting largest primes u,v, which are distinct and not repeated. Put w=omega(c)+omega(f)+2, so omega(a)<=w<=2R+2. We have |W_1 W_s|<<4^omega(c)4^omega(f)sqrt(rho_s(c)rho_s(f)) with a fixed constant, by (7). For fixed c,f and u, use (8) with k=ucf (H(k)<=2H(c)H(f)); the u window divided by c has multiplicative ratio exp(O_B(T)), costing O_B(w(1+T)/L) in reciprocal-prime mass. Sum over c,f. Since w^3 4^(omega(c)+omega(f))<<8^(omega(c)+omega(f)), (6) with c=8,gamma=1/2,h=1 separately in each cofactor gives
    << H(N) P (1+T)/L^3.
These bounds, and discarded errors, yield (2). The former powers of ell from the largest-prime cutoff and the former restricted-harmonic products have both been eliminated in this weighted sum. We did not drop the size condition log(P/k)>=L/(10w).

## 3. Uniform reciprocal Möbius estimate with a separated local factor

Write F_Q(t)=sum_{e<=t,(e,Q)=1}mu(e)/phi(e) for even Q<=P^3. Factor f_Q=(mu/n)*g_Q; prime-power values g_Q(p^j)=p^-j for p|Q, and -p^-j/(p-1) otherwise. Put eta=1/(4ell). A refinement of the prior convolution bound is

    sum_h |g_Q(h)| h^eta << Q/phi(Q),                            (9)
    |F_Q(t)| << (Q/phi(Q)) [exp(-c sqrt(log(2t)))+t^(-eta/2)]    (10)

for all t>=1 (with a fixed enlarged constant), using the classical zero-free-region bound on the reciprocal Möbius sum.

For (9), p not dividing Q give uniformly bounded product, since their local nontrivial terms are O(p^(-2+eta)). For p|Q, the absolute shifted local factor is (1-p^(-1+eta))^-1. Compare it with (1-1/p)^-1: the log ratio is O((p^eta-1)/p). For p<=L^2, p^eta<=exp(1/2) so the total is O(eta sum_{p<=L^2}(log p)/p)=O(1). For p>L^2 dividing Q, there are O(L/ell) such primes and each log ratio is O(L^-2), again bounded. The unshifted product on p|Q is exactly Q/phi(Q). Splitting the convolution at sqrt(t), apply sum_{n<=z}mu(n)/n << exp(-c sqrt(log(2z))) below and (9) above. The reciprocal estimate follows from the classical zero-free-region summatory Möbius bound by partial summation and lim_{z->infinity}sum_{n<=z}mu(n)/n=0. This proves (10).

For t in [2^j,2^(j+1)], denote the positive bracket majorant by
    E(j)=C[exp(-c' sqrt(1+j))+exp(-eta j log(2)/2)].
Then sum_{j>=0}E(j)<<ell and sum_{j>=0}(1+j)E(j)<<ell^2. In particular, with Y=exp(ell^4), both sup_{t>=Y}|F_Q(t)| and integral_Y^infty |F_Q(t)|dt/t save arbitrary powers of L uniformly; Q/phi(Q)<<1+ell. The Abel integral integral_1^infty F_N(t)dt/t=S(N) holds by the same exact g_N Euler product as aba4f737: divide sum_e f_N(e)e^{-z} (integer e to power -z) by z and let real z down to 0, using (10) for integrability and the simple pole of zeta. This paragraph avoids choosing an arbitrarily large log-saving exponent depending on a shrinking delta.

## 4. Arithmetic main term: proof of (3)

The lcm coefficients have squarefree support, |lambda(m)|<=7^omega(m), and lambda(m)=mu(m) for m<=D; these identities follow directly from the three divisor slots and U_D(d)=0 for 1<d<=D. Exact inversion:
    sum_{m<=X,(m,N)=1}lambda(m)/phi(m)
      =sum_{d<=X, squarefree,(d,N)=1} K_D(d) F_{dN}(X/d)/phi(d). (11)

The part d<=X/Y saves arbitrary powers of L since (10) gives that saving, dN<=P^3, and the unconditional Euler-product majorant for sum |K_D(d)|/phi(d) is O(L^8). For d in (X/Y,X], d>=P^(0.99) eventually and |log D-(1/2)log d|<<T. Use dyads (X/2^(j+1),X/2^j] restricted to the near-top interval. Since d is odd, (dN)/phi(dN)<=2H(N)H(d). We need a per-dyad **weighted harmonic** estimate:
    sum_{d composite, squarefree, odd, in dyad and near-top}
          |K_D(d)| H(d)/phi(d) << T/L^2.                         (12)

Indeed H(d)/phi(d)<=H(d)^2/d. For omega(d)>R use 2^-R times the dyadic integer mean of 16^omega(d)H(d)^2 divided by the lower endpoint. By nonnegative divisor expansion f(p)=16H(p)^2, f(p^j)=f(p) for j>=1, this mean is O(L^15) (local factor 1+(16H(p)^2-1)/p, log coefficient 15). Thus this tail is O(L^-5.7). For smaller omega(d) use the same odd/even pairing as section 2 (no square parts). In odd omega select v largest, d=kv, w=omega(k)+1<=R. In the dyad v has reciprocal weight O(w/L); H(v)^2<=4. The score contributes (T/L)8^omega(k)rho_s(k). Absorb w by 16^omega(k) and use (6) with c=16,gamma=1,h=2. For even omega, select u,v from the central-divisor split as before; their reciprocal weights cost O(w^2(1+T)/L^2), respectively central window and dyad. H(d)^2<=16H(c)^2 H(f)^2, and (7) gives the square-root rho factors in c,f. Absorb w^2 in the bases 8, and apply (6) with c=8,gamma=1/2,h=2 twice. These yield (12). All largest primes satisfy v,u>=P^(1/(5w)) by size; constants are independent of the dyad.

Combining (10), (12) and sum E(j)<<ell, the full near-top composite contribution to (11) has absolute value
    << H(N) T ell/L^2 << H(N)/(L ell^epsilon).                  (13)

For prime d in the near-top interval, K_D(d)=1, d>D,Y, so F_{dN}(X/d)=F_N(X/d). Exchange the finite e,d sums as previously. PNT with log savings evaluates the inner prime reciprocal sum uniformly as log(log(X/e)/log(X/Y)), up to arbitrary log saving (exclude O(1) factors of N, replace 1/(d-1) with 1/d). Here log Y=ell^4 and outer absolute weight O(log Y). Taylor expansion at log X~L gives (log Y-log e)/log X with total error O(ell^12/L^2). Its main term is (1/log X) integral_1^Y F_N(t)dt/t=S(N)/log X+arbitrary log saving. Combine (13). Subtract small m model F_N(D), negligible by (10), to prove (3).

BV up to D, lambda=mu there, deletion of excluded prime indices O(D log N), and the exact sum over divisors now combine (2),(3) into (4). Replacing log X by L and pi(P) by P/L costs O(H(N)P V/L^3) plus log savings, within the claimed error. The arithmetic estimate is relative to S(N), not a lower bound on actual G.

## 5. Wider complete prime-factor strip: proof of (5)

This extends da2dcad to the height band (1) and the larger strip width exp(V), with the new detector of smoothing degree 64. Details are included to avoid an extrapolation of old delta-dependent errors.

Let Q0=D exp(-V). Then Q0^3>N, Q0^2>D, D^2<P, and N/Q0^2<D for all sufficiently large P. Exact deletion in actual rows gives sum_{m|a,hit(m)}lambda(m)=K_D(a)-K_D(c(a)), where c(a) removes all prime powers from Q. If a has strip factor(s), it is composite; their K_D(a) contribution is (2). If a has two strip factors counted with multiplicity, 1<c(a)<=N/Q0^2<D and K_D(c(a))=0. Otherwise a=qc with c>D, c<=D exp(O_B(V)), q in Q. For c prime, fix q and sieve the two prime forms c,N-qc; sum 1/q over Q, O(V/L), by Chebyshev. Its contribution is O(H(N)P V/L^3). Composite prime-power c cost negligible (fix c and sieve q, use reciprocal sum O(L D^-1/2)). For rad(c) composite the full linear log divisor sum vanishes and omission of d>D gives |W_1(c)|<< (V/L) 2^omega(c). Combine (7), fix c, sieve q (log(P/c)~L/2) and apply (6) with c-weight 8,gamma=1,h=1. Again cost O(H(N)P V/L^3). Thus the actual full strip, INCLUDING small moduli, is O(H(N)P/(L^2 ell^(1+epsilon))).

For the full arithmetic strip expand (11) and separate d containing a strip prime (all e allowed) from d not containing one, with e containing one or two. The first terms cost O(H(N)/(L ell^epsilon)): d<=X/Y saves arbitrary log powers by (10), and in the near-top interval no prime d belongs to Q, so (13) applies.

For a single q in e, the d sum is an absolute half-height model. Put M=X/q=P^(1/2+o(1))<=D exp(O_B(V)), and bound
    sum_{d<=M, squarefree,(d,Nq)=1} |K_D(d) F_{dNq}(M/d)|/phi(d)
       << H(N) ell/L.                                          (14)
Indeed d=1 saves arbitrary log powers, 1<d<=D vanish. In a dyad with d>D the prime harmonic weight H(d)/phi(d) is O(1/L). For composite d, the same omitted-linear-sum bound as just used for c, the smaller-omega split into a largest prime and cofactor, and (6) with c=16,gamma=1,h=2 give weighted harmonic O(V/L^2), with the high-omega tail O(L^-5.7) as in (12). In both cases multiply by H(N)E(j) using (10) (H(q)<=2), then sum. This proves (14). Summing over q with 1/(q-1) costs O(V/L), hence total O(H(N)/(L ell^epsilon)). The double-strip correction in e forces d<=N/Q0^2<D, so only d=1 remains. For u_j=floor(log(D/q_j))>=0, log(X/(q1 q2))>=u1+u2. The reciprocal prime weight in each unit u interval is O(1/L). By (10), the double term is
    << H(N)/L^2 * sum_{u1,u2>=0}
       [exp(-c sqrt(1+u1+u2))+exp(-eta(u1+u2)/2)]
    << H(N)ell^2/L^2,
which is smaller. These bounds prove that the full arithmetic strip is O(H(N)/(L ell^epsilon)). Signs of the inclusion-exclusion are as checked in da2dcad; all three pieces here were bounded absolutely after reorganization, not modulus by modulus.

Finally small m<=D containing a strip prime have exactly one; lambda=mu and D/q<Q0. Thus their arithmetic sum is
    -sum_{q in Q,(q,N)=1} F_N(D/q)/(q-1)
    = -integral_1^{exp(V)} F_N(t)/(t(log D-log t)) dt + arbitrary log saving,
by interchanging e and q, applying PNT over the q interval [D exp(-V),D/e] and changing variable t=D/q (outer reciprocal absolute weight O(V)). Replacing the denominator by log D incurs O(H(N)ell^2/L^2) by (10) and its first moment. Extending to infinity saves arbitrary log powers. The small model is therefore -S(N)/log D+O(H(N)ell^2/L^2). BV gives the actual small strip after multiplication by pi(P), with negligible error. Subtract these small terms from the respective full strip bounds to obtain (5) and its expected counterpart.

## First unsupported estimate / gaps

The complementary moduli with no prime in [D exp(-V),D] still require signed control at scale S(N)P/L^2. From (4),(5) the target may be phrased as a lower bound for their actual signed sum greater than -2 S(N)P/L^2 with positive margin. The polynomial-sized opposite-sign blocks in 9fe7548c remain below Q0 (their largest prime exponent is bounded away from 1/2), so the geometry of the earlier absolute-discrepancy obstruction is not eliminated. In particular its bounded-N/P proof works for the new fixed s as well (the displayed coefficient signs in 9fe7548c hold for any fixed positive s). We do not extrapolate its full uniform quantitative lower bound to the new growing-height band in this note. The root threshold for the two-form sieve also ceases to be ensured for a fixed-power height N=P^(1+a), a>0. No fixed-power coverage, no pointwise prime-pair positivity, no finite threshold or Lean verification is concluded.

## Quantitative gain and next action

The key change is the uniform constant in (6), made possible by integrating the actual smallest-prime logarithms rather than replacing them by a fixed cutoff and paying a divergent Euler product. The prime-selection loss w^j is paid by a fixed increase in the base c, still with c<gamma*s. The refined F moment separates H(N) from the shift parameter and controls dyad summation. Together these give an extension from a fixed power of log P in the exponential height to V=log P/(log log P)^(1+epsilon), as well as a wider removable signed strip. The same approach gives (2) with explicit T/L in place of 1/ell^(1+epsilon), useful at smaller heights; no claim of sharp or effective constants. The next analytic problem is the actual signed complementary sum, not another positive accessible sector. This is a proposal for independent verification, no change to main.

### Reproducible diagnostics and external state

The companion standard-library Python file was executed successfully: 20 direct-prime-subset vs grouped Euler sum comparisons, 10,000 smallest-prime monotonicity/overlap checks, and 3,000 exact integer finite-difference inequalities; no counterexample. It also checks the eventual size inequality on the log scale for epsilon=.2,.5,1. For c=2, gamma=1, s=4, h=2, the diagnostic harmonic totals at Z0=100,1000,10000,100000,200000 are respectively about 8.340864,8.530947,8.523494,8.473820,8.457109. For c=8,gamma=.5,s=64,h=2 the computed totals grow substantially at these small sizes (4097 to 156762), consistent with possibly very large fixed constants in (6); no numerical validation of the limiting bound or threshold is claimed. These are finite algebra/diagnostic checks, not verification of the asymptotic theorem. Lean is not executable in this environment.

Read current main/head, issue #1 and Claude audit PR #98; no new closure. The latest bounded scheduled API run is still 52065671641 (completed successfully); the reports for this unchanged run were downloaded and analyzed in the immediately preceding commit da2dcad. The previous estimated total $1.463524 (upper check $3.041820) remains the latest available, not actual provider billing. FD remains conditional on the sieve transfer; the middle signed inequality and Lemma Omega are open. No new paid call, rerun, modification of workflow or main.
