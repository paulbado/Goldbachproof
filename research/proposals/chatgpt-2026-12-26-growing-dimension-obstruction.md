# Mur II: sharp growing-dimension Selberg-denominator obstruction for exact-double prime grids

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / joint deficits / exact-double bicliques / deterministic closing estimate
- **Status:** proved analytic obstruction to a precisely specified sieve-square route, independently of AP2/AP3. Not an arithmetic counterexample to the grid theorem, Mur II, or Goldbach; independent review pending.
- **Assumptions:** PNT (equivalently theta(x)~x for the estimates used here), elementary partial summation; Selberg square quadratic identity, derived below (cf. Montgomery–Vaughan, *Multiplicative Number Theory I*, Th. 3.2).
- **Dependencies:** [exact-double bicliques research note](https://github.com/paulbado/Goldbachproof/pull/110), locally `chatgpt-2026-12-26-exact-double-bicliques.md`, especially its parameter table and §2. Its claimed existence of grids is conditional on AP2/AP3; the obstruction applies to ANY such grid and does not invoke those inputs. See also the Selberg-square formula in [distribution-profile.md](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/docs/distribution-profile.md). The theorem here concerns a new obstruction to using a growing number of one-variable prime-form constraints, not the preceding fixed-two-form switched estimate.

## Statement

Let P→infinity, L=log P. Consider a genuine rectangular array N−x_i y_j of distinct positive primes, with k distinct positive integers x_i and at least two distinct y_j. The x_i may be composite and contain distinct large prime factors as required in the exact-double biclique route. For prime p let rho(p) be the number of y residues for which some form N−x_i y vanishes mod p, and let

    g(p)=rho(p)/(p-rho(p)),       G(D)=sum_(d<=D, squarefree) prod_(p|d) g(p).

The local system must be admissible: rho(p)<p. Also rho(p)<=k. For ANY such admissible local profile, with D<=P^delta for fixed delta>0, if k=o(L) then

    log G(D)=o(L).                                             (A)

In particular, if k=floor(alpha L/log L) for fixed alpha>0, define the extremal profile

    rho_*(p)=min(k,p−1),       g_*(p)=rho_*(p)/(p-rho_*(p)),
    G_*(D)=sum_(d<=D, squarefree) prod_(p|d) g_*(p).

Then G(D)<=G_*(D), and the sharp asymptotic upper envelope at D=P^delta is

    log G_*(P^delta) = [alpha(1+E1(c)) + delta c + o(1)] L/log L,    (B)
    c>0 uniquely solves c exp(c)=alpha/delta,
    E1(c)=integral_c^infinity exp(−v) dv/v.

The equality concerns the unrestricted extremal local-root profile, not a claim that it is attained by actual x_i,N. The upper bound part holds for all actual profiles and all N,x_i, uniformly. This allows the strongest imaginable local exclusion at every prime, not merely generic root counts or roots of bounded order.

For the exact-double biclique dimensions k=floor(alpha L/log L), alpha=.025,.03,.04, both axis interval lengths in the previous extraction are O(P^(1+h−5/3)) with h<=.9991, so the standard square cutoff D<=sqrt(interval length) is <=P^.1663 (for rows with h<=.9901 it is <=P^.1618; for the first two rows h<=.9851 it is <=P^.1593). Using the convenient uniform delta=.167 for all rows, the best possible square main term is length/G with G=P^o(1), irrespective of the root profile. For the illustrative delta=.16 case, (B) and the choice c=.2 (without optimizing) give exact certified upper coefficients .092, .104 and .127, respectively, multiplying L/log L. Even for ANY fixed polynomial sieve cutoff, not just sqrt(length), no positive fixed power of P is saved by this denominator at the extracted k.

Consequently a proof of nonexistence of the proposed grids that merely increases the dimension of the usual one-variable Selberg square from two to k and bounds the remainder in absolute value cannot get the polynomial common-neighbor saving needed in a bin with length exponent strictly larger than the target common-neighbor exponent beta. More generally a positive fixed power saving by the square denominator alone requires k not to be o(log P). This is a quantified obstruction, not a claim about all possible multidimensional sieves, arithmetic remainders or signed estimates.

## Proof or derivation

### 1. Exact local constraint and the square main term

For any actual grid, if rho(p)=p then each y_j has at least one cell equal to p, since it is a positive prime divisible by p. With at least two columns and distinct prime labels this is impossible. In particular no form is identically zero modulo p. Each form therefore has at most one root, so rho(p)<=k. This includes p|N and nonunits x_i; no assumption of distinct roots is necessary. Monotonicity of rho/(p−rho) implies G<=G_* termwise.

On an interval of length Y in y, take a sieve square with real coefficients lambda_d supported on squarefree d<=D, lambda_1=1, applied to divisibility of the product of the forms. CRT gives density a(d)=prod_(p|d) rho(p)/p on squarefree d. Primes with rho=0 may be omitted. The main quadratic form is

    Q=sum_(d,e) lambda_d lambda_e a([d,e])
      =sum_j [sum_(j|d) lambda_d a(d)]²/g(j).

Here g(j)=prod g(p) on squarefree support, using 1/a(v)=sum_(j|v)1/g(j) for squarefree v. Cauchy–Schwarz and Möbius inversion give the exact minimum Q=1/G(D): put y_j=sum_(j|d)lambda_d a(d), then sum_j mu(j)y_j=lambda_1=1; equality for y_j=mu(j)g(j)/G(D), invert on multiples to obtain lambda. Thus the optimal square main term is Y/G(D). A sieve-square estimate with an added nonnegative absolute remainder or small-prime-label error cannot give a smaller numerical upper bound than this main term. This argument concerns the specific optimal square with squarefree indices bounded by D, not every possible sieve majorant.

### 2. Uniform subpower bound for k=o(L)

Write Z(a)=prod_p(1+g_*(p)p^(-a)) for real a>0; its product converges absolutely (the finite initial primes have no issue). Rankin gives

    G_*(P^delta)<=P^(delta a) Z(a).                             (1)

For k→infinity choose a=1/log k. For p<=2k use g_*(p)<=p−1, obtaining log product <=theta(2k)=O(k). For p>2k use g_*(p)=k/(p−k)<=2k/p. Chebyshev/PNT and partial summation give

    sum_(p>2k) p^(-1-a) << integral_(2k)^infinity dt/(t^(1+a) log t)
                         = E1(a log(2k)) = O(1).

Hence log Z(a)=O(k) and (1) gives log G<=delta L/log k+O(k)=o(L) uniformly. If k remains bounded, take a=1/log L, for which the harmonic sum over p is O(log(1/a)+1) by the same integral estimate, so (1) is again o(L). These cases imply (A) also for a nonmonotone k=o(L) by subsequences.

### 3. Asymptotic for the extremal local envelope

For fixed c>0 let a=c/log k, with k~alpha L/log L. For p<=k, g_*=p−1 and

    log(1+(p−1)p^(-a))=(1−a)log p+log(1−1/p+p^(a−1)).

The second log is O_c(1/p); PNT gives sum of these terms = k+o(k). The primes k<p<=2k contribute o(k): those <=k+k/log²k number at most k/log²k+1, each contributes at most log(2k); the others have g_*<=log²k, and their contribution is O(k log log k/log k) by Chebyshev. For p>2k, expand log(1+g_*p^-a)=k p^(-1-a)+O(k²p^-2), where the total error is O(k/log k) by partial summation. PNT therefore yields

    log Z(a) = k [1+E1(c)+o(1)].                               (2)

Indeed the prime sum for p>2k is asymptotic to integral_(2k)^infinity dx/(x^(1+a)log x)=E1(a log(2k))→E1(c); the relative PNT error is uniform x>=2k and tends to zero. Combining with (1) gives limsup log G_*/(L/log L)<=alpha(1+E1(c))+delta c for every fixed c>0. Differentiating in c gives delta−alpha exp(−c)/c, strictly increasing from negative to positive, hence the minimum at the unique c in (B).

To see sharpness for the abstract envelope, put a normalized weight g_*(d)d^-a/Z(a) on squarefree d, equivalently choose primes independently with probabilities g_*(p)p^-a/(1+g_*(p)p^-a). The weights over finite products sum to 1 since sum of probabilities converges for each fixed k,a; the random construction is only for this exact auxiliary coefficient distribution. Write X=log d. Primes <=2k contribute O(k) to E X and O(k log k) to Var X by theta bounds. For primes >2k the selection probability is k p^-1-a+O(k²p^-2); the errors in the weighted first moment are O(k) by Chebyshev. By PNT partial summation,

    E X = (1+o(1)) k (2k)^(-a)/a + O(k)
        = (alpha exp(−c)/c+o(1))L,
    Var X <<_c k(log k)^2 = O(L log L).

For the variance use sum_(p>2k) (log p)^2 p^-1-a << integral_(2k)^infinity log x x^-1-a dx = O_c((log k)^2), and independence. For arbitrary fixed 0<epsilon<delta/3 choose c_epsilon via alpha exp(−c_epsilon)/c_epsilon=delta−epsilon. Chebyshev gives probability X in [(delta−2epsilon)L,delta L] tending to 1. Since

    G_*(P^delta)=Z(a) E[exp(a X) 1_(X<=delta L)],

we obtain liminf log G_*/(L/log L) >= alpha(1+E1(c_epsilon))+(delta−2epsilon)c_epsilon. Let epsilon decrease to zero after the limit. Continuity of the inverse c↦alpha exp(−c)/c proves (B). No arithmetic independence claim was made about actual prime labels or x_i residues.

### 4. Quantitative consequence and checks

For explicit nonoptimized constants at delta=.16, c=.2, bound E1(c) by integrating the even degree-four Taylor upper polynomial for exp(−v) on [c,1] against dv/v, and bound the part [1,infinity) by exp(−1)<.368. Thus E1(.2)<1.373 (rational log series in companion). The exact resulting bounds for alpha=.025,.03,.04 are <.092,.104,.127. For the uniform delta=.167 across all extraction rows the same computation gives <.094,.106,.129. The cutoff relation follows since both intervals have length O(P^(1+h−K)), with K>=5/3 and h<=.9991, hence half the exponent <.167. Constants cover fixed multiplicative factors in Y or D as log factors negligible. For an interval of exponent b>beta the optimal square main term is P^(b−o(1)), exponentially larger than P^beta. Most generous possible roots do not change that power. For example at balanced axes in the critical K=5/3 bin, b=1−K/2=1/6, larger than beta=.110. If b<=beta the elementary interval capacity may already rule out the grid; this note makes no claim that every possible grid uses the balanced bin. The result does not exclude taking a different, multi-variable or signed remainder method.

The companion verifies the numerical E1 caps by exact fractions, 251 exact finite root-profile/denominator/Rankin inequalities, and 100 modular checks on the actual small 2-by-2 grid examples previously recorded. These finite checks do not prove the asymptotic statement. Lean/Lake unavailable. No new paid call or rerun; main unchanged.

## First unsupported estimate / gaps

Need a deterministic arithmetic bound on the actual common neighbors of the many simultaneous exact-double bicliques, exploiting the *positions*, the common N, or a true multivariable prime/factor correlation. The most favorable one-variable local-root square cannot deliver a fixed exponent saving at the extracted k. The exact-double grid extraction remains conditional on AP2/AP3; this result neither proves it nor denies its arithmetic conclusion. Increasing k to order log P is a necessary condition for a fixed power from the single-variable square denominator, not a sufficient condition and not proved attainable by the graph extraction. No statement about signed remainder cancellation follows.

## Quantitative gain (or quantified obstruction)

The maximal possible Selberg denominator at the extracted k is not log(P)^k (which would superficially suggest a power saving). Its exact logarithm is of order L/log L, with explicit optimized coefficient (B), even after allowing the maximal local density at EVERY prime. Thus it is P^o(1). This rules out a specific plausible closing attempt using the growing number of prime forms on one grid axis. The proof retains all actual local constraints through rho and is stronger than invoking fixed-dimensional sieve constants with uncontrolled dependence on k.

## Next action

Bypass this one-variable dimension barrier: use several grid axes/allocations at once and retain the exact cofactor rank identities and shared prime projections, or derive a signed remainder estimate rather than absolute Selberg remainders. Continue the separate adaptive composite-deficit route of #127 without treating this obstruction as a refutation of that route.
