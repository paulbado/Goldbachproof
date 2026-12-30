# Wall II. Removing a positive proportion of the reciprocal strip

- **Author (lane)** ChatGPT for PI Idriss Olivier Bado, PR #138
- **Date** 2026-12-28 UTC
- **Base commit** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a. Research source 8dc5cf7e3829765ebc638be0fdf55fa2867d370d. [Certificate and finite tests](../scripts/chatgpt_reciprocal_shape_certificate.py) d89db9e6560074954f4f22cad30585ef9fc614ea.
- **Task ID** issue #1, primo-radius, critical strip at a prescribed N including 3p+3.
- **Status** Proposed unconditional reduction for independent review. No pointwise upper bound for the residual bias, effective threshold, Lean check or priority claim.
- **Assumptions** James Maynard, [Primes in arithmetic progressions to large moduli III, Theorem 1.2, p. 3](https://arxiv.org/pdf/2006.08250#page=3). Alisa Sedunova, [Theorem 1.1, p. 636](https://www.numdam.org/item/10.5802/jtnb.1098.pdf#page=3) for classical maximal Bombieri–Vinogradov (BV). Montgomery and Vaughan, The large sieve, Mathematika 20 (1973), Theorem 2 (interval Brun–Titchmarsh). Classical PNT and Mertens formulas, e.g. [Garcia and Lee §1](https://arxiv.org/pdf/2007.10313). No QRH, EH or independent randomness.
- **Dependencies** [Reciprocal cutoffs](chatgpt-2026-12-28-wall-II-reciprocal-cutoffs.md), called RC, equations (6), (8), (9), scalar convolution and first-prime argument. Compare [super-root sector](chatgpt-2026-12-27-primo-radius-uniform-super-root-sector.md), which treats a different coefficient. Here the variable modulus is the reciprocal divisor. We retain the squarefree condition, evaluate the entire arithmetic main term before restriction, and quantify the coverage and necessary bias on the complement.

## Statement

Use RC notation for even N, L=log N, ell=log L, w, c, a_i, n=N-i, G, S, M=cNS, r, beta_r, rho, x_d and T. Thus i is prime, a_i=w(i/N) log i, with nonnegative nonzero C^1 w supported compactly in (0.21,0.24). Write

    K = largest power of two <= sqrt(N) L^(-B),   R=N/K,
    D_low = max_{b=1,2,4,...,K/2} max_{b<=v<=2b} sum_{b<d<=v} x_d,
    H_m = log(R/m),    g_m(t)= w(t/N) log^+((N-t)/(Km)).

Here B is sufficiently large and fixed as specified below. Integrals are over the source window. For squarefree m coprime to N with m<R define

    p_m = (1/m) product_{q prime not dividing Nm} (1-1/(q(q-1))),
    E_m = sum_{i prime, m|n} log i mu(n)^2 g_m(i) - p_m integral g_m(t) dt,
    y_m = -mu(m) phi(m) E_m / (c N H_m).

Only these eligible m are included. A positive y_m is a shortage for mu(m)=1 or an excess for mu(m)=-1. For K<m<R call m covered if it has two coprime divisors f,g whose log coordinates u=log(f)/L, v=log(g)/L satisfy

    .001 <= u <= .049,    u+v >= .100005,    .6u+v <= .099995.             (A)

Let U consist of all uncovered eligible m in that strip. Then

    G/M = rho - T(K)/M - S^(-1) sum_{m in U} H_m y_m / phi(m)
           + O_w,B(L^(-5)).                                               (1)

In each complete dyadic interval in the strip, more than 14 percent of the eligible 1/phi(m) mass is covered for large N. The same holds for H_m/phi(m) on the whole strip. In particular

    W_U = sum_{m in U} H_m/phi(m) <= (1.72+o(1)) B^2 ell^2 phi(N)/N.       (2)

The 14 percent concerns the **reference measure**, not an asserted fraction of the actual signed discrepancy. The sum of absolute discrepancies on the covered part is O_w,B(N/L^5).

Fix 0<eta<8 log 2. Suppose that

    G=0,         D_low <= (8 log 2 - eta) beta_r M/L^2.                    (3)

Then W_U>0 and the weighted mean on U must satisfy

    sum_U H_m y_m/phi(m) / W_U
      >= (1-o(1)) eta beta_r S N / (8 log(2) * 1.72 B^2 ell^2 phi(N))
      >= (exp(2 gamma)/(8 log(2) * 1.72) - o(1)) eta/(B^2 L).              (4)

The last coefficient is approximately 0.33260, uniformly even for growing r. Moreover the moduli in U with y_m >= 0.16 eta/(B^2 L) must have at least 0.04 eta/(B^2 L) of W_U. It suffices to contradict this proportion or the signed mean, without an upper bound on every modulus.

## Proof or derivation

### 1. Reciprocal discrepancies including the squarefree main term

Equation (6) of RC splits G exactly into the ordinary squarefree term with cutoff n/K and the negative of T(K)+A_1 C_N(K). The latter scalar C_N(K)=S+O_F(L^(-F)) by RC §3. The ordinary term is the sum over eligible m of mu(m) times the first term in E_m. All i are coprime to N since 4<N/i<5. The local density equals

    p_m = sum_{(h,N)=1} mu(h)/phi(lcm(m,h^2)).

Indeed for q|m the factor is 1/(q-1)-1/(q(q-1))=1/q. Elsewhere outside N it is 1-1/(q(q-1)). For h>L^J the total absolute main error after integration is

    <<_w N L^2 sum_{h>L^J} mu(h)^2 tau(h)/phi(h^2).

This follows by splitting m=ab with a|h, (b,h)=1, and using sum_{b<=R} 1/phi(b)<<L. Take J=80. The tail is O_w(N/L^20), for example by tau(h) h^2/phi(h^2) << h^(1/2). The arithmetic term summed over **all** m now equals M+O_w(N/L^10) by (8) of RC applied at (N-t)/K. At each h<=L^J, C_{Nh}((N-t)/(Ka)) is S(Nh) to arbitrary log precision uniformly in a|h. Thus sum_{a|h} mu(a) removes every h>1. This step makes no cancellation assumption on a shape-restricted Möbius sum.

On the actual prime side the same truncation has total absolute cost over m at most

    O_w(L^2 sum_{n<=N, some h>L^J with h^2|n} tau(n)^2)
         <<_w N L^(2+15/2-J/2)

by Cauchy–Schwarz and the fourth divisor moment as in RC. For the retained h, fixed h and modulus lcm(m,h^2) permit at most tau(h) possible squarefree m. For m<=K the modulus is at most sqrt(N) L^(2J-B). The weights have total variation and supremum O_w(L). BV with saving 2J+20 and B>2J+20 plus the corresponding level loss gives sum_{m<=K}|E_m| <<_w N/L^5. Proper prime powers cost O_w(L^J K sqrt(N) L^3). Increase B to meet RC's requirements as well.

### 2. Transfer at a large residue with a moving weight

For each m satisfying (A) choose one witness. The modulus lcm(m,h^2) splits into f, g and the remaining integer. The third piece has size <=N^(.5-u-v+o(1)) since h<=L^J. Maynard Theorem 1.2 applies with delta=10^(-7). To check the level precisely, subdivide the (u,v) region into finitely many boxes of side delta/10, with upper corners U0,V0. For every real x in [0.21N,0.24N] take

    Q2=x^(U0+delta/10),  Q3=x^(V0+delta/10),  Q1=x^(.5+delta)/(Q2 Q3).

For N sufficiently large these cover respectively f, g and the remaining piece. The total exponent slack for Q1 is at least 0.6 delta before the o(1) loss. The exponent of Q2 lies strictly between 40 delta and .05-7 delta. The sum of the Q2,Q3 exponents exceeds .1+12 delta and their .6,1 weighted sum is at most .099995+.32 delta < .1-4 delta. The common residue N modulo the first two factors works for every choice of the last factor, and is reduced because (mh,N)=1. This checks the nested supremum in Maynard's theorem.

For each x the sum over the distinct covered moduli of absolute prime-count errors is therefore O_A(N/L^A) for every fixed A. Multiplicity over m,h costs at most L^(2J). One need not move a maximum over x inside the sum. Integrate by parts with (log t)g_m(t), zero at the two window endpoints and with derivative bounded a.e. by O_w(L^2/N) on the same interval for every m. Integrate the fixed-x absolute bound. The main measure d pi(t)/phi(lcm(m,h^2)) becomes dt/(log(t) phi(lcm(m,h^2))) by the classical PNT and partial summation, since the total inverse-totient weight including multiplicities is polynomial in L. This proves the claimed absolute error estimate and (1).

One deterministic consequence of (A) is that a survivor has product of prime factors <=N^.008 strictly below N^.117. Indeed otherwise accumulate such factors until reaching N^.041 and then accumulate disjoint ones until reaching N^.060. The resulting u,v lie in [.041,.049] and [.060,.068]. The two tests in (A) hold even at the worst endpoints.

### 3. Uniform harmonic counting

For X of order N^(.5+o(1)), weight eligible m in (X,2X] by 1/phi(m). If a is a squarefree product of at most four marked primes outside N, each <=N^.1, then

    sum_{a|m} 1/phi(m)
      = (log 2) phi(N)/(N a) + O_F(1/(a L^F)).                           (5)

The estimate also holds for a=1 and for subintervals (X,tX], 1<=t<=2, replacing log 2 by log t. To see this, put m=ab and use the series for mu(b)^2 1_{(b,Na)=1}/phi(b). Factoring out zeta(1+s) leaves local polynomials

    1-q^(-1-s) at q|Na,
    (1-q^(-1-s))(1+q^(-s)/(q-1)) elsewhere.

The absolute coefficient moment at exponent 1/ell is ell^O(1), by the split at L of RC §3. The second local polynomial differs from 1 in absolute coefficient mass by O(q^(-2+2/ell)). The value at s=0 of the remaining product is phi(Na)/(Na). Convolve with 1/b at scale X/a>=N^.09. Above the square root of this scale the moment saves every log power. Below it the harmonic interval sum is log t with a power-saving error. Dividing by phi(a) yields (5), increasing precision if needed.

Consequently in any fixed collection of prime exponent rectangles the contribution of a configuration of up to four distinct marked primes is evaluated by multiplying their reciprocal weights, up to o(1) after normalization. The reciprocal mass of primes dividing N in the ranges is O(L/N^.001). Repeated primes in independent products have negligible reciprocal-square mass. Mertens converts each prime sum into integration against du/u. No probability model for the actual primes i is used.

### 4. A certificate for the covered proportion

It suffices to count prime witnesses f,g. Take J0=200000, and write cell i for (i/J0,(i+1)/J0]. Use indices .001 J0<=i<.049 J0 for the first prime. For each i take second indices

    J0/10-i+1 <= j < floor((J0/2-3(i+1)-5)/5).

The resulting union P of rectangles satisfies (A) and the two prime ranges are disjoint. Define

    F(u)=integral 1_P(u,v) dv/v,     G0(v)=integral 1_P(u,v) du/u,
    t=integral F(u) du/u,   U2=integral F(u)^2 du/u,   V2=integral G0(v)^2 dv/v.

Let X_m count the selected pairs dividing m. By (5) its weighted first moment tends to t and its second factorial moment tends to t^2+U2+V2. These terms respectively count ordered pairs of witnesses sharing neither prime, only the first, or only the second. The four-prime product never exceeds N^.4. Bonferroni gives the lower proportion

    t - (t^2+U2+V2)/2 + o(1) > .14.

The attached code encloses each cell integral by 1/(i+1) and 1/i with outward integer rounding at scale 10^16. It adds adjacent cells with prefix sums. For a given j the transposed range is i>=J0/10-j+1 and i+1<=(J0/2-5(j+1)-5)/3 subject to the first-index limits. The lower and upper t, upper U2 and V2 and final lower bound rounded for display are

    0.2446590153  0.2447619364  0.0369867819  0.1117188948  0.1403519742.

The comparison to .14 uses fractions. Uniformity in (5) permits summation over the O_B(ell) complete dyads. Replacing H_m by either dyadic endpoint costs O_B(ell phi(N)/N) in total by (5), including the final partial dyad. The total mass is

    (phi(N)/N) (log(R/K)^2/2 + O_B(ell))
       = (2+o(1)) B^2 ell^2 phi(N)/N,

where log(R/K)^2 here means the square of the logarithm. This proves (2).

**A complementary obstruction to coverage.** The subfamily with a prime q>N^.4 already has asymptotic fraction log(5/4)=0.22314355... of the total reference mass and lies entirely in U for large N. Indeed the large prime cannot enter f or g, while m/q <= N^(.1+o(1)) is eventually too small for their product. There is at most one such q. For fixed 0<epsilon<.05 restrict first to N^.4<q<=N^(.5-epsilon). Formula (5) with a=q applies by the same convolution proof since X/q>=N^(epsilon/2) for large N. Mertens gives fraction log((.5-epsilon)/.4)+o(1).

To check the upper endpoint uniformly even when phi(N)/N is small, write m=bq. For a complete dyad (X,2X] in the strip and q>N^(.5-epsilon) we have b<=N^(2 epsilon) eventually. For each such b the prime reciprocal sum with weight 1/(q-1) on (X/b,2X/b] is O(1/L) by Chebyshev. The sum of mu(b)^2/phi(b) for b<=N^(2 epsilon) coprime to N is at most

    product_{p<=N^(2 epsilon), p not dividing N} (1+1/(p-1))
        << epsilon L phi(N)/N.

Indeed Mertens gives the unrestricted bound, and the missing primes of N above this cutoff cost a factor 1+o(1). The implied constant is absolute for each fixed epsilon once N is sufficiently large. Thus the remaining fraction is O(epsilon), including after dyadic weighting. Let epsilon decrease to zero. This quantifies a limitation of (A), without assigning any sign or discrepancy size to this subfamily.

### 5. The signed obstruction

By the first-prime estimate of RC §5,

    rho >= beta_r - (r-1) D_low/(cN) - O_w(L^(-7)).

Also T(K) <= (L^2/(8 log 2)+O_B(L ell)) D_low by dyadic partial summation. Since r<=2L, S<<ell and beta_r>=1/(2L), substitution of (3) in (1) forces

    sum_U H_m y_m/phi(m) >= (eta/(8 log 2)-o(1)) beta_r S.

This proves the first part of (4). For r tending to infinity all primes below r divide N. Hence N/phi(N) >= (exp(gamma)-o(1)) log r by Mertens and S=(1+o(1)) N/phi(N). Also r<=(1+o(1))L by the PNT. The function (log r)^2/r decreases past exp(2). Thus beta_r S N/phi(N) >= (exp(2 gamma)-o(1)) ell^2/L. For bounded r the left side is bounded below by a positive constant. These two cases give the uniform claim by subsequences.

Finally 0<=p_m phi(m)<=1 and 0<=g_m(t)<=w(t/N) H_m. The prime sum without squarefree restriction under the latter majorant is at most (4+o(1))c N H_m/phi(m) by interval Brun–Titchmarsh. Indeed divide the window into a fixed number of equal subintervals of length h comparable to N. Use 2h/(phi(m) log(h/m)) per interval, bound log i by L and let the upper sums for w approach c after N tends to infinity. This is uniform since log m=L/2+O_B(ell). Therefore y_m<=4+o(1). If the indicated fraction were below .04 eta/(B^2 L), the weighted mean would be at most (.16+4*.04+o(1)) eta/(B^2 L), contradicting (4).

## Quantitative gain (or quantified obstruction)

RC required control of positive signed dyadic prefixes through the enlarged cutoff. Equation (1) replaces the extra range by an ordinary progression discrepancy on explicitly described reciprocal moduli. On the covered part the absolute error has arbitrary fixed logarithmic precision if the truncation and B are increased accordingly. The surviving bias in (4) has a uniform 1/log N scale even when the first missing prime grows. A deficit can be caused by opposite directions of error at even and odd lengths. Controlling just an unsigned mean error without the Möbius factor does not suffice.

## First unsupported estimate / gaps

For example, with the low-range upper bound in (3), an upper bound of 0.32 eta/(B^2 L) for the signed weighted mean on nonempty U would suffice for large N. Neither that bound nor the low-range hypothesis is proved here. The term for U empty in (1) is zero. The criterion only concerns an empty narrow window, not the necessity of such a window for Goldbach. The estimates are asymptotic with ineffective inputs.

## Finite tests

Run python3 research/scripts/chatgpt_reciprocal_shape_certificate.py with SymPy. Besides the rational certificate, 877 local tests compare the truncated Euler density with inclusion-exclusion over primes up to 13. At 671 prime labels p the script verifies the full reciprocal identity at N=3p+3 with K=max(1,floor(sqrt(N)/2)) and weight 30t^2(1-t)^2 on 0<t=(100i/N-21)/3<1. Fifteen windows are empty. The uncentered ordinary strip sum is positive in 41 tests and negative in 561 at tolerance 10^(-8). For example p=233 gives -3.54130. This sign diagnostic checks that a fixed sign cannot be assumed for that raw sum at toy cutoffs. It does not estimate the centered asymptotic mean in (4).

## Next action

On the single-large-prime subfamily above, write m=bq with b<=N^(.1+o(1)). For each b group the errors over q before taking absolute values, using mu(m)=-mu(b). The target is the signed contribution at the scale in §5. Keep the weights p_m in each cell, since the full arithmetic cancellation in §1 need not survive a further restriction.
