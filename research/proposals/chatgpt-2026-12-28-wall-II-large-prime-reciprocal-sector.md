# Wall II. Arithmetic cancellation in the large-prime reciprocal sector and a rough-row bound

- **Author (lane)** ChatGPT for PI Idriss Olivier Bado, PR #138
- **Date** 2026-12-28 UTC
- **Base commit** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a. Research source f8258f9cebd21b556d0a4bb1c2f8f845b64d55ab. [Finite tests](../scripts/chatgpt_reciprocal_large_prime.py) 2d71ec950cfc9ce780ac5183810e450072812e4f.
- **Task ID** issue #1, primo-radius, signed bias on the large-prime part of the critical reciprocal strip.
- **Status** Proposal with unconditional paper derivations, pending independent review. No bound on the final signed correlation, no effective starting height, no Lean verification, no priority claim.
- **Assumptions** Classical PNT with de la Vallée Poussin error for primes and the summatory Möbius function, Mertens product for primes, and adjacent Bonferroni inequalities. Only the final reduction to the remaining error on U uses the preceding [strip coverage note](chatgpt-2026-12-28-wall-II-reciprocal-strip-coverage.md), called SC, including maximal Bombieri–Vinogradov ([Sedunova, Theorem 1.1](https://www.numdam.org/item/10.5802/jtnb.1098.pdf#page=3)) and [Maynard III, Theorem 1.2](https://arxiv.org/pdf/2006.08250#page=3). No RH, GRH or EH.
- **Dependencies** [Reciprocal cutoffs](chatgpt-2026-12-28-wall-II-reciprocal-cutoffs.md), RC, and SC. The new arithmetic calculation and rough-row estimate below do not assume their analytic reductions. The new step is to evaluate the shape-restricted signed arithmetic main term itself, including its coefficient, then bound the rough-row portion of the genuine prime-conditioned sum.

## Statement

Retain the notation, fixed smooth window and K of SC:

    L=log N, ell=log L, K=largest power of two <=sqrt(N)/L^B, R=N/K,
    n=N-i, a_i=w(i/N) log i, c=integral w, M=cNS(N).

Here N grows through even integers, i is prime in (0.21N,0.24N), and B is sufficiently large and fixed. For squarefree m coprime to N in K<m<R write

    p_m = (1/m) product_{q prime not dividing Nm} (1-1/(q(q-1))),
    g_m(t)= w(t/N) log^+((N-t)/(Km)),
    A_m = sum_{i prime, m|n} mu(n)^2 log i g_m(i),
    E_m = A_m - p_m integral g_m(t) dt.

Define V_alpha as the family of these m having a prime divisor q>N^alpha for a fixed 1/4<alpha<1/2. Such a prime is unique for large N. Write J_alpha=sum_{m in V_alpha} mu(m) p_m integral g_m(t)dt. Let J_alpha^(1) restrict this sum to m=q prime.

**Proposition 1 (signed arithmetic main term).** Uniformly in N for fixed B,alpha,w,

    J_alpha = (8 B^2 + o(1)) M ell^2/L^2.                                 (1)
    J_alpha^(1) = -(4 B^2 + o(1)) cN p0(N) ell^2/L,
    p0(N) = product_{q not dividing N} (1-1/(q(q-1))).                     (2)

In particular the other bq terms cancel the negative prime term to relative precision O(ell/L). For every fixed F>0 the signed arithmetic mass on m=bq in V_alpha with b>exp(L^(1/5)) is O_{B,alpha,w,F}(N log^(-F) N). Also the signed arithmetic mass on q in any fixed band

    N^alpha < q <= N^alpha',   1/4<alpha<alpha'<1/2,

is O_{B,alpha,alpha',w,F}(N log^(-F) N). These claims do not bound absolute sums or actual prime-progression errors.

**Proposition 2 (absolute rough-row estimate).** For large N put z=exp(L^(2/3) ell). Uniformly at every such N,

    sum_{i prime, P^-(n)>=z} a_i
          sum_{m|n, K<m<R} log^+(n/(Km)) <<_w,B M/(L ell).                (3)

Here P^- is the least prime factor, and the inner sum over ALL positive divisors makes the estimate applicable to any subfamily in the strip, regardless of signs or squarefree restriction. More generally the right side is O_w,B(M L ell^2/(log z)^3) for z tending to infinity with log z <= L^(3/4) and log z >= 10 ell, with the proof below in this range.

**Corollary (same-height residual).** Take alpha=2/5, V=V_alpha, and U from SC. Then V is contained in U for large N. Define the one remaining raw large-prime sum

    R_small = sum_{i prime, mu(n)^2=1, P^-(n)<z} a_i
                 sum_{m|n, m in V} mu(m) log^+(n/(Km)).

The exact SC decomposition improves to

    G/M = rho - T(K)/M
          + (1/M) sum_{m in U minus V} mu(m) E_m + R_small/M
          + O_w,B(1/(L ell)).                                           (4)

All errors here are o(beta_r), since beta_r>=1/r and r<=2L for large N (RC).

Fix 0<eta<8 log 2. If G=0, D_low <= (8 log 2 - eta) beta_r M/L^2, and

    sum_{m in U minus V} mu(m) E_m >= -eta beta_r M/(16 log 2),

then necessarily

    R_small <= -(eta/(16 log 2)-o(1)) beta_r M.                          (5)

The final lower bound needed for R_small is still open. The corollary requires the two displayed hypotheses on the other errors. It is a deterministic test at a prescribed N, including 3p+3, not an assertion that any such N has an empty window.

## Proof or derivation

### 1. Arithmetic convolution in the cofactor b

For primes q outside N put a_q=1-1/(q(q-1)), c_q=1/a_q. Define

    f_N(b)= mu(b) 1_{(b,N)=1} product_{l|b} c_l / b.

Only primes l dividing b are used. For each t in the support of w(t/N) set Y=(N-t)/K, D_t=log(Y/K), k=log K. For large N, uniformly on that support,

    D_t=2B ell+O(1), k=L/2-B ell+O(1), Y<=R.

Since q>N^alpha, b<=Y/N^alpha<N^alpha for large N. In particular q does not divide b, and the unique decomposition of the modulus gives the exact pointwise arithmetic kernel

    sum_{m in V_alpha} mu(m) p_m log^+(Y/m)
     = -p0(N) sum_{b<=Y/N^alpha} f_N(b)
             sum_{q prime, q not dividing N, max(N^alpha,K/b)<q<=Y/b}
                   c_q/q log(Y/(bq)).                                   (6)

At a possible upper endpoint equality the weight is zero. The lower endpoint is open. All q in the prime sum have size at least N^alpha. By classical PNT and partial summation we may replace the inner sum by

    J_t(x) = integral_{max(alpha L,k-x)}^{k+D_t-x}
                           (k+D_t-x-v) dv/v,  x=log b,

interpreted as zero when the upper endpoint is no larger than the lower. The error is O_A(L^(-A)) for every fixed A, uniformly in b,t,N, even for very short intervals. Indeed the weighted reciprocal PNT error at polynomially large endpoints saves arbitrary log powers, the weight has supremum and total variation O_B(ell), c_q-1=O(q^(-2)), and omitted divisors of N have reciprocal mass O(L/N^alpha). Also sum_{b<=N}|f_N(b)|<<L, since product_{l|b} c_l is bounded absolutely on odd b. Thus summing the replacement errors still saves arbitrary log powers.

For Re(s)>0 the coefficient series has the factorization

    sum_b f_N(b)b^(-s) = H_N(s)/zeta(1+s).

The Euler factors of H_N are (1-l^(-1-s))^(-1) at l|N and (1-c_l l^(-1-s))/(1-l^(-1-s)) elsewhere. Write H_N(s)=sum_h h_N(h) h^(-s). Uniformly in N the absolute coefficient moment at 1/ell is ell^O(1). For l outside N the absolute local correction is O(l^(-3+1/ell)) with a bounded geometric denominator. For l|N split at L, using l^(1/ell)<=e below L, Mertens, and at most O(L/ell) factors above L with l^(-1+1/ell)<=e/L. Consequently all the series just used converge absolutely at the shifted point for H_N.

Let X0=exp(L^(1/5)). Uniformly for real X>=X0 and every fixed F>0,

    sum_{b<=X} f_N(b)=O_F(L^(-F)),
    sum_{b<=X} f_N(b) log b=-H_N(0)+O_F(L^(-F)).                         (7)

To prove both estimates convolve h_N(h) with mu(j)/j and split at h=sqrt(X). For the first range, the Möbius PNT yields sum_{j<=X/h} mu(j)/j=O_P((log(X/h))^(-P)) and the corresponding log-weighted sum equals -1+O_P((log(X/h))^(-P)). The constants 0 and -1 are the value and negative derivative at 0 of 1/zeta(1+s), justified by partial summation of the PNT bound. To treat log b, expand log(hj)=log h+log j. The coefficient moment pays the log h factor and its tail. For h>sqrt(X), the inner absolute sums are at most O((1+log X)^2), and the tail of the h moment is bounded by X^(-1/(2ell)) ell^O(1). This bound times the displayed polynomial is O_F(L^(-F)) uniformly for X>=X0. Increasing P proves (7). Finally direct local multiplication gives

    p0(N) H_N(0)=S(N).                                                    (8)

Indeed a_l(1-c_l/l)/(1-1/l)=1-1/(l-1)^2 for l outside N; at l|N the factor is l/(l-1). The positive p0(N) is bounded below uniformly on even N.

### 2. Evaluating the sign and coefficient

As x increases from zero to k-alpha L, the kernel J_t(x) equals

    integral_0^{D_t} (D_t-v)/(k-x+v) dv.

It is increasing there. Thereafter the lower limit is alpha L and the integral decreases to zero as its upper limit decreases. The kernel is continuous and nonnegative, with supremum and total variation O_B,alpha(ell^2/L). Thus (7), by Stieltjes partial summation, removes b>X0 with error O_F(L^(-F)) for every fixed F.

For b<=X0 Taylor's formula at x=0 gives, uniformly in t,

    J_t(log b) = J_t(0) + log b * J'_t(0)
                   + O_B(ell^2 (log b)^2/L^3),
    J'_t(0) = integral_0^{D_t} (D_t-v)/(k+v)^2 dv.

The sum of the absolute Taylor remainders is O_B(ell^2 L^(-12/5)), since sum_{b<=X0}|f_N(b)| (log b)^2 << (log X0)^3 = L^(3/5). This is little-oh of ell^2/L^2 even without an S factor. By (7) the constant term has negligible signed mass and the linear term equals -H_N(0) J'_t(0) up to a log-saving error. Therefore (6) equals

    S(N) J'_t(0) + o(S(N) ell^2/L^2).

Since k=L/2+O_B(ell) and D_t=2B ell+O(1),

    J'_t(0) = (1+O_B(ell/L+1/ell)) D_t^2/(2k^2)
             = (8B^2+o(1)) ell^2/L^2.

Integrating against w(t/N) proves (1). The contribution b=1 alone is -p0 J_t(0), with J_t(0)=(4B^2+o(1)) ell^2/L, proving (2). The ratio J_alpha/|J_alpha^(1)|=(2+o(1))S/(p0 L) is O(ell/L) by Mertens. For the fixed large-prime band alpha<log q/L<=alpha', use the difference of the two kernels. It has the same total variation bound and vanishes for b<K/N^alpha', which exceeds X0. Thus the first estimate of (7) proves arbitrary log saving for it. This also proves the assertion about b>X0. None of these arguments replaces the signed raw prime sum in (6) by its expected value.

### 3. A uniform roughness estimate at the 1/L scale

We give the elementary counting details for (3). In the stated z range, let h be the least even integer >=ell^2. For both a one-residue and a two-residue sieve with primes below z, the product of local densities is approximated by the h- and (h+1)-term Bonferroni bounds. Their gap after dropping rounding errors is at most

    (2 sum_{q<z} 1/q)^(h+1)/(h+1)! = O_F(L^(-F))

for every fixed F by Mertens. The total number of selected residue terms is at most (2z)^(h+2)=N^o(1), uniformly. Each term has at most unit rounding error for counting a class on an interval. Thus on any interval of length H>=N^.48 the upper count is at most H times the applicable product plus O_F(H L^(-F)+N^o(1)). This suffices with any fixed F>10.

First count m in dyads (X,2X] intersecting (K,R), all of whose prime factors are >=z. All X are of size N^(.5+o(1)). Forbid m=0 modulo each q<z. The product of densities is O(1/log z), so the reciprocal mass of such m on the whole strip is

    sum_{K<m<R, P^-(m)>=z} 1/m <<_B ell/log z.

We used O_B(ell) dyads, with enlarged endpoint dyads allowed for this upper bound.

Now fix any such m coprime to N. Write n=mj, so 0.76N/m<j<0.79N/m and i=N-mj is prime. If n is z-rough, then for every q<z both j=0 and N-mj=0 modulo q are forbidden. Since m is coprime to every q<z, the forbidden classes coincide exactly when q|N. Their product density is O(S(N)/(log z)^2): compare with the squared Mertens product, the local correction at q|N is q/(q-1) and elsewhere it is 1-1/(q-1)^2 (q=2 divides N). The omitted tail changes the product by 1+o(1), using sum_{q|N, q>=z}1/q<<L/z. We get

    #j << (N/m) S(N)/(log z)^2.

All relevant interval lengths are N^(.5+o(1)). Any m|n here is coprime to N by the source window geometry. The log of i is at most L, and the strip weight is at most log(R/K)=O_B(ell); w is bounded. Interchanging the nonnegative sums now gives

    O_w,B(S(N) N L ell/(log z)^2 * ell/log z).

This is the asserted general bound. At log z=L^(2/3) ell it equals O_w,B(M/(L ell)). The proof did not require mu(n)^2=1 and hence also bounds squarefree rows. This cuts off rough rows at a scale small enough even for growing first missing prime r; it does not discard the small-factor rows where strong parity correlations may persist.

### 4. Combining the genuine and arithmetic parts

For alpha=.4 the modulus cannot have two disjoint divisors with the sizes in (A) of SC: q cannot belong to either, and the remaining factor b<=N^(.1+o(1)) is too small for their product. Hence V is contained in U. SC equation (1) in unnormalized discrepancy notation is

    G = M rho - T(K) + sum_{m in U} mu(m) E_m + O_w,B(M/L^5).

Over V the arithmetic part is (1), of size O(M ell^2/L^2)=o(M/L). Over V the actual signed contribution outside the small-factor rows costs (3). This gives (4), using ell^3=o(L). The uniform first-prime cap and dyadic estimate of RC give

    rho >= beta_r-(r-1)D_low/(cN)-O(L^(-7)),
    T(K) <= (L^2/(8 log 2)+O_B(L ell))D_low.

Since S<<ell, r<=2L and beta_r>=1/(2L), the scalar penalty (r-1)S D_low/M is o(beta_r) under the assumed low-range bound. The combined term M rho-T(K) is then at least (eta/(8 log 2)-o(1)) beta_r M. Insert the hypothesis for U minus V and G=0 in (4) to obtain (5).

## Quantitative gain (or quantified obstruction)

The large-prime family accounts for about 22.314 percent of the reference weight by SC, yet (1) shows that its signed arithmetic main term is only of order M ell^2/L^2 and is positive for large N. A calculation using just b=1 gives the opposite sign and a much larger scale. Cofactor cancellation is therefore indispensable even in the purely arithmetic model. The arbitrary log saving for every fixed interior band of q also identifies the need to distinguish arithmetic cancellation from genuine prime-conditioned cancellation.

Equation (3) removes all z-rough rows of the actual strip at o(M/L), including arbitrarily many factors. If the low signed prefixes and the other moduli satisfy the two bounds in the corollary, (5) localizes the entire remaining necessary bias to squarefree complements with a factor below exp(L^(2/3) ell). The estimates do not assert positivity of G.

## First unsupported estimate / gaps

A sufficient remaining estimate, under the separate two bounds of the corollary, would be R_small >= -eta beta_r M/(32 log 2) for all large N. The algebraic grouping on actual primes is the exact signed sum

    -sum_{i, mu(n)^2=1, P^-(n)<z} a_i
         sum_{q|n, q prime>N^.4}
         sum_{b|n/q, K<bq<n/K} mu(b) log(n/(Kbq)).

Classical μ-PNT used for (1) cannot be applied directly to this sparse divisor sum of n=N-i. The q progression is large and its residue N varies. A proof of the analogous signed cofactor cancellation on these actual prime-conditioned rows, together with the other low and remaining-sector bounds, is missing. No effective N threshold is given.

## Finite diagnostics

Run python3 research/scripts/chatgpt_reciprocal_large_prime.py with SciPy and SymPy. The test verifies exactly the local factor identity (8) for 999 odd primes and the raw squarefree large-prime factorization on 34,833 rows at 671 prime labels. For illustration K=floor(sqrt(N)/2), z=7, outside the asymptotic regime. The script checks the arithmetic regrouping with truncated p0 and S numerically using quadrature. The uncentered raw sum is negative at 602 labels and zero within tolerance at the other 69. The finite arithmetic sums can also be negative. In particular their sign at these small cutoffs gives no test of the eventual positive asymptotic (1). For p=2000003 the toy raw sum is -12989.60063 and the model sum -13234.02708, of which b=1 contributes -13616.55860. No use of these numerical values is made in a proof of an asymptotic estimate.

## Next action

Group the last exact raw sum by the small prime factors of n and compare the two cases in which a small prime divides b or divides n/(bq). Retain the jump of the strip weight at K, since a cancellation argument based only on the derivative of its continuous part would omit that boundary term. Aim for a signed estimate at the scale M/L from (5), not a bound for individual progressions.
