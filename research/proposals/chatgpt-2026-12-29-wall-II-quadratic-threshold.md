# Wall II: a pair-only, one-sided quadratic dispersion threshold of 0.39

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-29 UTC
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a (main)
- **Source research commit:** ee250c7f33c101d36f6a04e9fcee902fd0aa31ca (PR #121)
- **Task ID:** issue #1 / Wall II / Lemma Omega / fixed-height quadratic dispersion on polynomial-multiplier boxes
- **Status:** unconditional necessary condition for an actual bad family in the stated band; quantitative improvement of the sufficient dispersion target, NOT a proof of that target and NOT closure of Wall II.
- **Assumptions:** classical PNT, reciprocal-prime Mertens, Bombieri–Vinogradov (maximum over reduced residues), Brun–Titchmarsh, elementary Selberg upper-bound sieve (the relevant finite quadratic form is derived below). No GRH, EH, H++/AP3, distribution hypothesis for triple moduli, or model agreement.
- **Dependencies:** [API run 52471891072](https://github.com/paulbado/Goldbachproof/actions/runs/52471891072), cycle 16 audit, last section (suggested ordered quadratic benchmark 0.004m; its proposed pair kernel already includes triple insurance). [PR #121](https://github.com/paulbado/Goldbachproof/pull/121), previous clipped-score and progression means; [Claude PR #152](https://github.com/paulbado/Goldbachproof/pull/152), head 8b0f8879f48bed6c44c8d8c172ddee5b610e0067, latest available audit. The present gain uses a direct weighted one-sided Cauchy–Schwarz, not the earlier positive excess above 2.01H. It also supplies an independent smaller-prime switch proof of the negligible small-multiplier tail. The prior mean results are not used to infer a fixed-height estimate.

## Statement

Fix 0<epsilon<=1/3. Let P tend to infinity through primes, L=log P, N even, P^(5/3)<=N<=P^(2-epsilon), K=log_P N. Use the m=pi(P)-1 odd prime labels l<=P. Call the family bad if every N-l has all prime factors <=P (the convention using strictly smaller labels/factors changes O(1) incidences only). This is the no->P-witness condition; it does not assert that every such N is an actual Goldbach counterexample.

Partition the high primes sqrt(P)<q<=P into disjoint intervals B_i=(Q_i,2Q_i] intersect (sqrt(P),P], Q_i=2^i sqrt(P), i>=0. Include the partial last box. Define the **ordered, distinct** pair incidence and model:

    A_i = sum_(q in B_i prime) 1/q,
    H_ij = m A_i A_j,
    J_ij = sum_(l odd prime <=P) sum_(q in B_i,r in B_j,q!=r prime)
                                    1_(qr divides N-l).

In particular diagonal boxes include both orders of distinct primes. An empty model box has no incidences. For fixed delta>0 call a box core if Q_i Q_j<=N P^(-delta), and define

    V_delta^+(N) = (1/m) sum_(core,H_ij>0) (J_ij-H_ij)_+^2/H_ij.

**Theorem.** There exists delta_0(epsilon)>0 such that, for every fixed 0<delta<=delta_0(epsilon), for all sufficiently large P (depending on epsilon,delta), uniformly in N in the displayed band,

    bad family => V_delta^+(N) > 0.39.                         (1)

Thus proving V_delta^+(N)<=0.39 uniformly in this band would exclude bad families there. This is 97.5 times the sufficient ordered quadratic budget 0.004 proposed in the API audit, and only charges the positive deviations. It is not a claim that either upper estimate is presently established. For the untruncated statistic on all boxes with Q_i Q_j<=N, the same argument without the tail proves a limiting necessary lower bound 0.396 (with a strict margin for large P); the truncated statement (1) deliberately uses 0.39.

## Proof or derivation

### 1. Uniform high-prime mass

For each row define T_l=sum_(sqrt(P)<q<=P, q prime,q|N-l) log_P q. Under the bad hypothesis the row has at most three high distinct prime factors because N<P^2. Uniformly,

    (1/m) sum_l T_l >= K - 1/2 - o_epsilon(1).                (2)

Here is the small-prime debit, including multiplicities. Discard labels dividing N, at most log_2 N; their total log mass is O(L^2)=o(P). For the other labels every admissible modulus q or q^a is coprime to N. Also sum_l log(N-l)=m log N+o(P), since P/N tends to zero uniformly.

For fixed kappa>0 small, Bombieri–Vinogradov at P^(1/2-kappa) gives, with log q weights, a total small-prime contribution at most

    li(P) sum_(q<=P^(1/2-kappa)) log q/(q-1) + o(P)
    = (1/2-kappa+o(1)) P.

The progression is l=N mod q, and the maximum over reduced classes is why the estimate is uniform in N. The strip P^(1/2-kappa)<q<=sqrt(P) contributes O(kappa P)+o(P) by Brun–Titchmarsh (log(P/q)>=L/2) and the PNT. Taking kappa arbitrarily small before P tends to infinity gives the upper bound (1/2+o(1))P. All extra multiplicities from q^a, a>=2, with q^a<=P^.49, contribute O(P/L)+o(P), by the same BV estimate and convergence of sum_(q,a>=2) log q/phi(q^a). For larger prime powers count integer positions: at most P/q^a+1 each. The P/q^a part is o(P) by convergence of sum log q/q^a; the +1 part is O(sqrt(N) L^2)=o_epsilon(P), since the number of powers q^a<=N, a>=2, is O(sqrt(N) log N). Omitting the prime 2 or the previously discarded labels costs no more than the stated errors. Subtract the total debit from the full log mass and divide by mL~P. This establishes (2).

### 2. Remove the need for triple dispersion

For 1<=s<=2 define

    W_K(s) = s-1 + (2/3-s/2)_+ 1_(s<=K-1/2).

It takes values in [0,1]. For a row with zero or one high factor T_l<=1. For two high factors, W_K(s)>=s-1. For three, each pair sum s satisfies s<=K-1/2 because the remaining factor exceeds sqrt(P), and W_K(s)>=s/2-1/3. Summing over three pairs gives at least T_l-1. Thus every row satisfies

    T_l <= 1 + sum_(q<r, high primes, qr|N-l) W_K(log_P(qr)).

By (2), the actual average weighted score S satisfies

    S := (1/m) sum_l sum_(q<r,high,qr|N-l) W_K(log_P(qr))
       >= K-3/2-o_epsilon(1).                                  (3)

This is the insurance kernel of the API audit, used directly rather than reducing all boxes to a common multiplicative cap. The inequality is exact row by row; it does not estimate prime triples.

### 3. Upper tail of small multipliers, independent proof

For 0<=delta<=epsilon/8, let T be the number of unordered incidences with qr>N P^(-delta). We prove

    T/m <<_epsilon delta + L^(-1/2) + o_epsilon(1),              (4)

uniformly in N and delta. In particular the constant does not grow with N/phi(N). Bounding noncore boxes by these incidences is valid, because qr>Q_i Q_j>N P^(-delta).

Switch to v=(N-l)/(qr)<=P^delta, and choose r<q. Then sqrt(P)<r<=sqrt(N/v)<=P^(1-epsilon/2). Remove rows l<=z=P^(epsilon/16) or l|N, losing O(z+L) rows and at most three pairs per row, independently of delta. Hence gcd(vr,N)=1 for all remaining incidences. Fix v,r. The larger prime q belongs to an interval of length at most X=P/(vr) in which q and N-vrq=l are primes. Both exceed z. Sieve these two linear forms over odd primes s<=z. They have rho(s)=2 roots unless s divides vN, when rho(s)=1; s cannot equal r, and gcd(vr,N)=1 rules out an identically zero form. Ignoring the prime 2 gives an upper bound. For squarefree odd d with primes <=z, define f(d)=prod_(s|d) rho(s)/s, g(d)=prod_(s|d) rho(s)/(s-rho(s)), with values 1 at d=1.

For completeness the upper-bound weights lambda_d supported on such d<=z, lambda_1=1, give the count

    <= X sum_(d,e) lambda_d lambda_e f([d,e])
       + O(sum_(d,e)|lambda_d lambda_e| rho([d,e])).

To diagonalize the main quadratic form use f([d,e])=f(d)f(e)/f((d,e)), and 1/f(h)=sum_(j|h) 1/g(j). It equals sum_j y_j^2/g(j) with y_j=sum_(j|d) lambda_d f(d). The condition lambda_1=1 becomes sum_j mu(j)y_j=1. Choose y_j=mu(j)g(j)/G, G=sum_(j<=z squarefree odd)g(j). By inversion these are legitimate weights and the form equals 1/G. More precisely |lambda_d|<=g(d)/f(d)<=3^omega(d), by bounding sum_(d|j,j<=z)g(j) by g(d)G. Since rho([d,e])<=rho(d)rho(e), the error is O(z^2(1+log z)^10), using sum_(d<=z)6^omega(d) <= sum_(d<=z)tau_6(d) << z(1+log z)^5.

Let G_* be the all-two-root denominator (rho(s)=2 for every odd s). Then G_*>>log^2 z. Indeed G_*>=sum_(d<=z,odd squarefree)2^omega(d)/d. The latter is asymptotic to a positive constant times log^2 z: its coefficients are tau_2 * h where h has local factors 1-3p^(-2w)+2p^(-3w) at p odd and (1-2^(-w))^2 at 2; sum |h(n)|/n converges and sum h(n)/n>0. Divide the convolution with sum_(n<=x)tau_2(n)/n=(1/2)log^2 x+O(1+log x) by log^2 z and use dominated convergence.

The ratio loss from a bad prime s|vN is at most 1+Delta_s, Delta_s=2/(s-2)-1/(s-1). In fact expand the product of the local good-root weight g plus Delta at such primes, dropping disjointness conditions and enlarging the remaining truncated sum to G. The identity

    (1+Delta_s)(1-1/s)=1+2/(s(s-2))

and the convergent product of the right hand sides over odd primes imply

    G_* <= C (N/phi(N))(v/phi(v)) G

with an absolute C. Consequently the count for fixed v,r is at most

    C_epsilon P/(vr L^2) (N/phi(N))(v/phi(v))
       + O(z^2(1+L)^10).                                        (5)

The error after summing all v,r is O(P^(delta+K/2) z^2(1+L)^10)=O(P^(1-epsilon/4)(1+L)^10), or o(m). This deliberately uses the crude number of integers r<=sqrt(N) and v<=P^delta. The reciprocal-prime sum over sqrt(P)<r<=P is bounded absolutely. It remains to show that summing (5) over v coprime to N cancels the potentially unbounded N/phi(N).

Put c_N=phi(N)/N. Write a positive integer n uniquely as ab with all prime factors of a dividing N and gcd(b,N)=1. The coefficients c_N/a on such a sum to one; their expected log a is sum_(s|N) log s/(s-1)=O(log L). Indeed small primes s<=L^2 give O(log L) by PNT, while the large ones contribute O(log N/L^2). Markov shows the probability of a<=exp(sqrt L) is 1-o(1) uniformly. Thus for y>=1,

    (1-o(1)) c_N^(-1) sum_(b<=y,(b,N)=1) 1/b
         <= sum_(n<=y exp(sqrt L)) 1/n <= 1+log y+sqrt L.

Using v/phi(v)=sum_(d|v)mu^2(d)/phi(d) and sum_d mu^2(d)/(d phi(d))<infinity, this implies

    sum_(v<=P^delta,(v,N)=1) 1/phi(v)
        << c_N (delta L+sqrt L+1).

Combine with (5), m~P/L, and the discarded rows to prove (4). All implied constants in this argument may depend on epsilon, but are uniform in delta<=epsilon/8. The cancellation is important: simply bounding v/phi(v) by a loglog loss would not justify taking delta fixed and small as P grows.

### 4. Weighted one-sided Cauchy–Schwarz on the core

For every core box let w_ij be the supremum of W_K(t+u) over its exponent intervals with t+u<=K; take zero if empty. A boundary point where the function jumps may be included, which only enlarges the bound. For fixed delta>0, 4P^(-delta)<1 eventually, so every core box lies within the triangle t+u<=K. Define

    B_j(P,N) = (1/(2m)) sum_(core) H_ij w_ij^j,  j=1,2.

For j=1,2 uniformly in K,

    B_j <= I_j(K)+o(1),
    I_j(K) = integral_(.5<=t<=u<=1,t+u<=K) W_K(t+u)^j dt du/(tu)
           = integral_1^K W_K(s)^j log R(s)/s ds,
    R(s)=2s-1 if s<=3/2, R(s)=1/(s-1) if s>=3/2.              (6)

The last formula integrates (t(s-t))^(-1) in t from max(.5,s-1) to s/2. The factor 1/2 in B_j is necessary because the incidence and reciprocal model are ordered. The prime reciprocal distribution on exponent intervals converges to dt/t (Mertens); the dyadic mesh is log 2/L. Uniformity for the varying K follows, for instance, by partitioning first into a fixed fine mesh: the model mass of strips around t+u=K and t+u=K-1/2 is O(mesh) uniformly, and away from these strips W is piecewise linear with bounded slopes. Then let the mesh shrink. The diagonal and clipped last interval carry no limiting error. The argument gives an **upper** bound by using the full triangle, not an assertion that the core integral equals it for fixed delta.

The core contribution to S is at most

    (1/(2m)) sum_(core) J_ij w_ij
      <= B_1 + sqrt( (V_delta^+/2) B_2 ),                      (7)

by writing J<=H+(J-H)_+ and Cauchy–Schwarz with H. In contrast to the benchmark in the API audit, there is no reduction to counting boxes above a common 2.01H threshold, and negative deviations are not needed. Equations (3), (4), (6), (7) now imply, if V_delta^+<=0.39,

    K-3/2 <= I_1(K)+sqrt(.195 I_2(K))
               + C_epsilon delta + o_epsilon,delta(1).         (8)

### 5. Uniform quantitative margin

Put D(K)=K-3/2-I_1(K). At K0=5/3 the accompanying rational certificate gives the rigorous upper bounds

    I_1(K0) <= 0.081480444643,
    I_2(K0) <= 0.036477417270,
    D(K0) >= 0.085186222023,
    D(K0)^2 - .198 I_2(K0) > .00003416.

The certificate integrates via upper interval rectangles and encloses log(x) by its convergent atanh series for 1<=x<=2, with rational outward rounding. Decimal values above are rounded outward. It is not a floating-point quadrature assumption.

For K0<=K<=2 the moving upper endpoint of (6) contributes at most (.41)/2 to each derivative, since log R(K)<=log(3/2)<.41 and (K-1)^j/K<=1/2 for j=1,2. The additional moving insurance endpoint s=K-1/2 only contributes while 7/6<=s<=4/3. There the jump W-(s-1)<=1/12, the difference of squares is <=1/9, and log R(s)/s<=.52/(7/6). Hence almost everywhere I_1'<1/4, I_2'<.3. The functions are absolutely continuous, including at K=11/6 when the insurance cutoff stops moving. Therefore D'>=.75, D>=.08 and

    (D^2-.198 I_2)' >= 2*.08*.75 - .198*.3 = .0606 > 0.

This propagates the margin to the entire band including its endpoints. Since D<=.5 and I_2<.25 (W<=1 and triangle mass <=(log 2)^2/2), we have D+sqrt(.195 I_2)<1. Thus

    D-sqrt(.195 I_2) > .00003416

uniformly. Choose delta_0<=epsilon/8 such that C_epsilon delta_0<.000017, then P sufficiently large for the remaining uniform error in (8) to be <.000017. This contradiction proves (1). Without the tail, replace .195 by .198 in (8) to get the untruncated 0.396 claim. The numerical certificate and proof do not purport to give an explicit, tractable P_0(epsilon,delta).

## First unsupported estimate / gaps

The new sufficient fixed-height target is precisely

    sum_(Q_i Q_j<=N P^(-delta),H_ij>0) (J_ij(N)-H_ij)_+^2/H_ij
            <= .39 m

uniformly in N in the band, for some sufficiently small fixed delta>0. Neither this nor any other pointwise upper bound of the required strength follows from the prior progression means, exceptional-residue theorem, positive-area anomaly result, or individual dyadic capacities. The denominator H_ij includes q=r in the model on diagonal boxes, as in the API benchmark; the actual J excludes them, making (7) valid. This proof uses no model of independent residue classes. The missing upper estimate concerns actual simultaneous divisibility of N-l by two high primes. It remains a genuine new distribution requirement. A proof for this band also would not automatically settle all other bands, effectivity, or Goldbach.

## Quantitative gain or obstruction

The budget is relaxed by 97.5x (0.004 -> 0.39) for the very same core and normalization, replacing the two-sided statistic by its positive part. This is a quantitative improvement in a **sufficient criterion**, not a measurement of the achieved dispersion. The structural reason is that an actual bad family requires the full weighted pair mass (3); estimating that mass by Cauchy–Schwarz directly keeps the kernel's second integral I_2, whereas thresholding at 2.01 loses most of the gap before converting to a square. The independent small-multiplier switch avoids needing the entire more elaborate three-variable distribution machinery in order to derive the boundary debit.

Checks: Python certificate (companion file) passed; rigorous rational integration bounds, 10,484 rowwise rational grid tests, 1,016 local-root tests, 500 exact weighted Cauchy–Schwarz tests, plus finite factorization comparisons at P=101,211,503,1009. These are sanity checks, not a proof of the conjectural upper bound or of a bad-family existence. Lean/lake were not present in the execution environment, so no Lean verification is claimed. The analytic derivation is supplied above for review. No paid API call or rerun was made. Last accessible successful capped workflow run was 52471891072 (proposal and audit complete; estimated aggregate $1.640718); recent build/verification runs successful, no abnormal consumption observed from available reports. No change to main.

## Next action

Attack a centered, one-sided sum directly, beginning at K=5/3. Split the core by max(q,r) instead of only the product, and keep the exact l-prime weights when switching to the multiplier. Any mean over heights or previous residues must be distinguished from the uniform fixed-height target. Test the actual statistic and contribution from the worst boxes before claiming a useful strengthened estimate. A genuine fixed-height bound of .39, rather than .004, is now enough; do not assert that the relaxation alone closes the wall.
