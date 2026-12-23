# Mur II. A two-prime upper sieve across the critical triangle

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, AP2 / joint deficits / critical height
- **Status:** proposal for independent review. A uniform asymptotic upper bound as K tends to 5/3. No explicit P0, no SP3 or Goldbach conclusion.
- **Assumptions:** PNT and Mertens, [Heath-Brown, Theorem 1, p.3](https://arxiv.org/pdf/1601.04493) for the high log phase. The mean values, kernel estimate, prime decomposition and dimension-one sieve step are derived below. For boundary removal we use [PR #55](https://github.com/paulbado/Goldbachproof/pull/55) (2) and §6, including the Selberg upper bound cited there, Gyujin Oh, Applications of the Selberg Sieve, Theorem 1.1.
- **Dependencies:** #55 at 18b08023caec825ed19c9c715b7c811b6905dc24, [#74](https://github.com/paulbado/Goldbachproof/pull/74) at e76243624003544c71351c1d486347bd685ab0c0 for the Schur method. [Cycle 3](https://github.com/paulbado/Goldbachproof/actions/runs/51148832790), artifact 17587256208, proposal (13)–(18),(28), audit §3 for the conductor split and imprimitive correction. No reliance on the API verdict. No use of EH, F, a height cutoff, or averaging in N.

## Statement

Let P tend to infinity through primes and N be even with K=log N/log P tending to 5/3, including approach from above. Put L=log P. For odd primes ell<=P count all distinct prime pairs sqrt(P)<q<r<=P dividing N-ell. Let t_q=log q/L and u_r=log r/L. With dyadic half-open cells indexed by powers of two Q,R, put Delta=log(2)/L. For **any** set S of those cells, even selected after observing N, we propose

    (L/P) sum_ell sum_(pairs in S) t_q u_r <= 12 |S| Delta² + o(1).        (1)

In particular for bounded nonnegative continuous w,

    (L/P) sum_ell sum_pairs w(t_q,u_r)
       <= 12 integral_(1/2<t<u<1, t+u<5/3) w(t,u) dt du/(t u) + o(1).

The error is uniform along K→5/3, without a prescribed rate. This extends the coefficient 12 of the high-high pair estimate to the full limiting triangle, in the integrated sense. It gives no asymptotic for one arbitrarily small box. In the same normalization #55 gives density 288u rather than 12. The saving comes from two different estimates. Below the Mellin height both prime sums can use the same sparse set of frequencies. For large conductors the absence of a suitable grouping instead forces one long smooth variable, which can be paired with the smooth cofactor by two fourth moments.

For a row with at least two bases in the window, select its largest base as partner for every other base. If the sum of log p over all distinct bases in the window, counting rows, is at least (7/6-o(1))P, the cells supporting these selected pairs must have area at least **25/1944-o(1)**. Section 7 gives the exact row inequality and the remaining obstruction.

## Proof or derivation

### 1. Interior boxes and normalization

Fix 0<d0<=.001. Work for |K-5/3|<=d0/1000. Put

    rho=d0/100, eta=rho/10, k=ceil(5/d0), c=d0/(100 k³),
    omega=c/100, v=K-1+omega/10, T=P^v, D=P^(1/6-rho).

Set t=log Q/L, u=log R/L, B=N/(QR)=P^beta. We require 1/2<=t<=u<=1-d0, beta>=d0 and omit the strips |u-2/3|<=d0 and |u-5/6|<=d0. All supports below are fixed compact positive intervals except a smooth row majorant F equal to one on [0,1], supported in a slightly enlarged interval. The variable b is positive. On the Q variable use prime weight log q, on R use Lambda(r), both with nonnegative smooth majorants of [1,2] supported in (1-e,2+e), bounded by 1. Impose q coprime to N and on r retain only powers of primes p>D with p not dividing N. Require (b,N)=1 and insert a smooth weight W(b/B) equal to one on all products with F((N-qrb)/P) nonzero, possible uniformly for small fixed e. These weights dominate the desired pairs after discarding rows ell dividing N, costing O(log N) rows. The prime power enlargement is intentional and preserves positivity.

Let A_d be this weighted sum with d dividing N-qrb, for squarefree d<=D coprime to N, and let X be the weighted sum with the b variable replaced by its continuous integral times phi(N)/N, without the modulus d. We claim for every fixed A

    sum_d tau(d)^A |A_d-X/d| << P^(1-c')                            (2)

with some c'>0 depending on d0. The sum runs over the indicated d. The power losses denoted o(1) in estimates may be taken arbitrarily small with all parameters fixed.

Use Mellin inversion on the imaginary axis for the function x ↦ F((N-x)/P), supported near N. Its transform is O_j((P/N)(1+|y|P/N)^(-j)) by integration by parts in log x. Truncate at T with negligible total error for sufficiently large fixed j. Normalize the three polynomials by Q,R,B respectively, leaving an overall factor O(P). For scale X0 write

    A_X0(y) = (1/X0) sum_(n comparable to X0) a_n chi(n) n^(-iy)

with coefficients bounded by P^o(1). A product of a bounded number of such polynomials has the same form at the product scale by the divisor bound. In this notation the Q and R sums include the specified weights.

Character orthogonality modulo d gives a factor 1/phi(d). Pass to the inducing primitive character chi modulo f|d. The two prime variables already have unit support modulo d. On b use inclusion-exclusion with h=h_N h_d, h_N dividing rad(N), h_d dividing d, (h,f)=1. The cofactor polynomial is

    C(y) = (1/B) sum_(h|b) chi(b) W(b/B)b^(-iy)
           - 1_(f=1)/(h B) integral W(x/B)x^(-iy) dx.

Terms with (h,f)>1 vanish before centering. Summing the subtractions at f=1 gives exactly X/d since phi(dN)/(dN phi(d))=phi(N)/(Nd). It is enough to save a power in the weighted sum of integrals of |A_Q A_R C|. In particular one cannot use just a per-modulus divisor bound if the polynomial varies inside a hybrid large sieve.

### 2. Mean values used below

All integrals are over [-T,T] or subintervals. For an ordinary normalized polynomial at scale P^x the squared integral is <=P^o(1)(1+T/P^x). Indeed off-diagonal integrals are bounded by O(P^x/|n-m|) and summation costs a harmonic factor. For a squarefree f, averaging over characters with denominator phi(f) instead gives

    << P^o(1)(T/P^x+1/f),                                         (3)

by orthogonality since only shifts divisible by f remain. Either estimate admits an extra factor 1/h when the coefficient squared norm is O(P^o(1)/(h P^x)), by the same shift argument and Cauchy.

For a primitive-character sum over F0<=f<2F0 with no averaging denominator, the hybrid squared bound is

    << P^o(1)(P^x+F0² T) sum |normalized coefficients|².            (4)

Here the coefficients must be independent of f and chi. To recall a proof, the ordinary primitive large sieve on a length H interval follows by expanding primitive characters into additive characters via Gauss sums, then enlarging the character square sum to all characters for each f. This costs phi(f)/f<=1 on the reduced fractions. Their spacing is at least 1/(4F0²). For the trigonometric polynomial shifted to degree <=H, disjoint arcs of this length, the fundamental theorem applied to its modulus squared, Cauchy and Parseval give O(F0²+H) times the squared norm. For (4) average the coefficients in log n windows of width 1/T. Plancherel for convolution with the interval indicator gives an upper bound by O(T²) times the integral of the squared short sums since the Fourier multiplier has modulus >>1/T on [-T,T]. The windows contain intervals of length O(1+P^x/T) and each coefficient appears for measure 1/T. This proves (4).

For a smooth normalized polynomial at scale M=P^a, on Y<=|y|<=2Y with Y>=P^(d0/4)/4, one has the fourth moment over primitive characters at fixed f, divided by phi(f),

    << P^o(1) Y/M².                                                (5)

This includes f=1 on these high frequencies. The same bound with factor h^-2 holds on multiples of h by replacing M by M/h and extracting 1/h. If the support contains no multiples the discrete sum vanishes. The subtracted continuous term is negligible on this range by repeated integration by parts.

For clarity, if M²<=fY apply (3) to the square, using interval length O(Y). Otherwise Poisson on classes modulo f and the primitive Gauss identity give a factor of modulus f^(-1/2) and integrals with phase -y log x-2 pi j M x/f on fixed compact positive support. Put J=fY/M. Except for the opposite sign and |j| comparable to J, integration by parts bounds the total by O_A((1+J)Y^-A) for every A. Use a smooth cutoff covering the stationary range. Substituting x'=x |j|/J extracts (|j|/J)^(iy). The remaining phase is independent of |j|. The amplitude after integration and any fixed number of its derivatives in |j|/J are O(Y^-1/2) by the second derivative bound. Indeed the phase has second derivative comparable in absolute value to Y, so one discards the length O(Y^-1/2) where the first derivative has size <=sqrt(Y) and integrates by parts on the monotone tails. Fourier expansion in |j|/J now costs absolutely summable coefficients uniformly in y, times Y^-1/2. For each mode use (3) on the squared dual sum of length O(J²) and coefficients bounded before normalizing by P^o(1). Its fourth integral after the factors is

    << P^o(1) (Y+J²/f) J²/(fY)² << P^o(1) Y/M².

Here J²<fY. If J is too small the retained sum is empty. The fourth norm triangle inequality handles the Fourier modes, even though their scalar multipliers depend on y. For a single f<=P^omega and a single character this costs at most P^omega extra. Smooth log weights and constant enlargements of dyads are harmless.

### 3. Prime decomposition and high frequencies

Whenever we replace the restricted R weight by full Lambda, the normalized discrepancy is at most P^(1/6-u+o(1)), by counting the powers of excluded primes. We need this replacement only when t<=v. The ordinary mean squares of A_Q and C (including the bounded integral term) and the total character weight <=P^(1/6+o(1)) bound its total normalized contribution by

    P^(1/3-u+((v-t)+(v-beta)_+)/2+o(1)).

If beta<=v this exponent is 1/3+v-K/2-u/2<-.07. Otherwise it is at most 1/3-1/2+(v-1/2)/2<-.07. This avoids any uncontrolled character deletion inside the factored prime polynomial.

For the full R sum take the Heath-Brown identity of order 200. With M0 the Möbius function truncated at (3R)^(1/200), the 200th convolution power of the convolution identity minus M0*1 vanishes through 3R. Expand and convolve with Lambda using 1*Lambda=log. The terms are signed binomial multiples of

    M0^{*j} * 1^{*(j-1)} * log,  1<=j<=200.

Partition the factors smoothly into dyads, including a bounded first box. Their nonnegative exponents sum to u+O(1/L), with a constant depending only on the fixed order. Every truncated Möbius factor has exponent <=.005+O(1/L). Other factors are smooth with possible log weights. Separate the original R cutoff by Fourier inversion in log(r/R), costing a bounded integral and shifting the frequencies of all R factors together by at most P^(d0/8), with negligible tail. For (4) the shifts are absorbed in fixed coefficients, independent of conductor. For (5) shifted frequencies on |y|>=P^(d0/4) remain comparable to |y|. There are only logarithmic powers of boxes. Normalizing by individual scales instead of R costs bounded factors.

### 4. Large conductors

Take f comparable to F0=P^w, w>=omega up to an immaterial endpoint factor. For each h_N,h_d fix the pair before applying (4). Since (h_d,f)=1, one has f h_d dividing d, and

    sum_(d<=D, f h_d|d) tau(d)^A/phi(d) << P^o(1)/(F0 h_d).

In a grouping including b, divisibility by h gives a squared norm gain 1/h by divisor boundedness and counting tuples. In (5) its fourth root gain is likewise h^-1/2. Thus the remaining cost is bounded by P^o(1) times the product of sum_(h_N|rad N) h_N^-1/2 and sum_(h_d>=1) h_d^-3/2, hence subpower. Here f>1 so C has no subtraction.

If two groups have exponents x and K-x, both >=v+eta/2, (4) and Cauchy give the normalized bound up to P^o(1)

    P^-w + P^((v-x)/2) + P^((v-K+x)/2) + P^(w+v-K/2).               (6)

The last exponent is below -rho/2. When u>2/3+d0 take R against QB, since K-u>=K-1+d0. Otherwise u<2/3-d0. The low interval |y|<=P^(d0/4) is already handled by (6) with v replaced by d0/4 and the same R versus QB grouping.

On the high interval for u<2/3-d0 decompose R as in §3. Look for a subset of its factors with exponent sum a in

    [v-t+eta, 1-t-eta].

If found, join these factors to Q. The complementary group includes b and the two lengths qualify for (6), since K-1=v-omega/10. If no subset exists, call a factor small when below the lower endpoint. The small factors together sum to less than that endpoint, since twice the lower endpoint is smaller than the upper endpoint, so the first crossing would work. Every other exponent exceeds 1-t-eta. Two such factors are impossible since 2(1-t-eta)>u with fixed slack. At least one is needed since u>=1/2. The unique large factor is smooth, of exponent a, and the residual group (Q and the small factors) has exponent x<=v+eta+O(1/L).

For each fixed f use Hölder with (5) on this factor and b, and (3) on the residual group. Summing over O(F0) moduli with their averaging denominators gives, up to the divisor gains already accounted for,

    P^(w+o(1)) (P^(v-2a))^(1/4) (P^(v-2 beta))^(1/4)
                   (P^(v-x)+P^-w)^(1/2)
    <= P^(w+v-K/2+eta/2+o(1)).

This saves a power even in the absence of a usable grouping. It is essential to average the two fourth powers over the same modulus before summing f.

### 5. Small conductors

Here f<=P^omega. A fixed-character bound saving c in the exponent suffices. Indeed summing d multiples of f with the weight costs P^o(1)/f, there are at most f characters and at most P^o(1) possible inclusion-exclusion terms per d. In contrast to §4 all bounds will be uniform per h.

First, |C|<=P^(-3c+o(1)). For h>P^(d0/8) this follows from 1/h+1/B. Otherwise split n/h modulo f, with progression length Z=B/(hf)>=P^(.8 d0). On |y|<=P^(d0/4) comparison with the integral by total variation costs O((1+|y|)/(hZ)), and orthogonality or the subtraction cancels the main term. The low range now follows from ordinary mean squares of Q,R on that short interval. On higher frequencies the integral is negligible. The k-th derivative of the log phase on each progression has size comparable to |y|Z^-k with constant sign up to conjugation. Heath-Brown Theorem 1 and partial summation give relative savings before epsilon of at least

    (.8 k d0-v)/(k(k-1)),    .8 d0/(k(k-1)),    d0/(2 k²(k-1)).

Each exceeds 4c. Summing the classes costs at most the normalization fZ/B=1/h. The same supremum bound holds at high frequencies for a smooth factor of exponent >=.01 in §3, with h=1 and the permissible shift. The derivative estimate on partial intervals uses the full upper length in each positive length power. From now on integrate only over the high interval.

**Restricted mean square.** For any measurable set E of frequencies in [-T,T] and arbitrary coefficients of subpower size,

    integral_E |A_X|² << P^o(1) (1+|E| sqrt(T)/X).                   (7)

To see this, apply the synthesis operator with entries X^(-1/2)V(n/X)n^(-iy) to a vector of squared norm P^o(1), absorbing chi and the coefficients divided by sqrt(X). Choose V smooth with a plateau on the support. The kernel of the operator times its adjoint is bounded at difference l by

    O((1+|l|)^(-2)+sqrt(T)/X).

Indeed the zero Poisson frequency decays by integration by parts. Nonzero frequencies are negligible for |l| below a small multiple of X. Otherwise at most O(|l|/X) frequencies need the second derivative bound O(|l|^-1/2) as in §2 and the others decay rapidly. Integrating the absolute kernel along a row gives (7) by Schur's test. This also works when X<sqrt(T).

Let Z0 be a smooth weight of exponent a, either C or a single smooth factor from §3. In either case its fourth integral is <=P^(v-2a+omega+o(1)) by (5), and its high-frequency supremum is <=P^(-3c+o(1)). For C these estimates are independent of h. For two other polynomials of exponents x and y0 with y0>=v, one has

    integral |A_(P^x) A_(P^y0) Z0| <= P^(-c+o(1))                  (8)

provided either x>=v or

    5v/2 - 2(x+a) + omega + 2c < -2c.                             (9)

For x>=v use ordinary Cauchy and the supremum. Otherwise put s=(v-x)/2+c. On |Z0|<=P^-s the ordinary mean squares suffice. On the complement use Cauchy against the bounded y0 mean square. In the remaining squared integral use (7) on each dyadic level |Z0| comparable to H, with level measure <=P^(v-2a+omega+o(1))/H^4. This gives, up to P^o(1),

    H² + P^(v/2-x+v-2a+omega) H^-2 <= P^(-6c+o(1)) + P^(5v/2-2(x+a)+omega+2c).

There are O(L) levels. This proves (8).

**Both prime exponents below v.** For u<2/3-d0 put s=(2v-t-u)/2+c and again use ordinary Cauchy on |C|<=P^-s. On the complement E, (5) gives

    |E| <= P^(v-2 beta+omega+4s+o(1)) = P^(5v-2K+omega+4c+o(1)).

The exponent is below .01. Since t,u>=.5, (7) makes both restricted squared integrals subpower on the very same set. Use the supremum of C there. This is the step that allows both retained primes to be shorter than T.

**Mixed and high boxes.** When 2/3+d0<u<5/6-d0, use (8) with y0=u, x=t and a=beta. Condition (9) follows from K-u>=K-5/6+d0. If u>5/6+d0 and t>=v use the two ordinary mean squares. If u>5/6+d0 and t<v, decompose R as in §3.

* If some factor has exponent a>=.01, use this smooth factor as Z0. Group Q with b, of exponent y0=K-u>=v, and put the remaining R factors into x=u-a+O(1/L). The continuous subtraction has negligible tail here. Condition (9) now follows from u>5/6+d0. An empty remaining product is allowed as a polynomial of length one.
* Otherwise accumulate factors up to the first crossing of v-t+.005. Group them with Q, obtaining y0 between v+.005 and v+.015 up to O(1/L). Put the remaining factors in x and take Z0=C. Then x+beta=K-y0+O(1/L)>=K-v-.025 and (9) holds with room.

Thus both sides of 5/6 are covered by transferring which smooth weight enters (8). The omitted strip matters because these two tests meet at equality in the limiting exponent. This finishes (2) after the small-conductor cost P^(omega+o(1)) and Mellin inversion.

### 6. Sieve, boundaries and uniformity

Use the Selberg square with divisor cutoff z=sqrt(D), on primes not dividing N. The main quadratic form with lambda_1=1 equals

    sum_j phi(j) (sum_(j|a) lambda_a/a)²

over squarefree a<z coprime to N. Möbius inversion gives minimum 1/G_N, with G_N=sum_(j<z,(j,N)=1) mu(j)²/phi(j), obtained by setting the parenthesized sums to mu(j)/(phi(j)G_N). The coefficients have modulus <=a/phi(a) by inversion. Grouping by lcm costs only divisor powers as allowed in (2). Splitting j into its N-part and coprime part gives G_N >= (phi(N)/N) G_1. Also G_1>=sum_(n<z)1/n by grouping integers by their radicals and allowing all powers on each radical. Thus the cofactor density cancels without an uncontrolled singular factor. Exclude rows ell<=z and ell dividing N once globally, at cost o(P/L) rows since the number of bases per row is bounded. The enlarged sequence may include composites or signed row arguments, which only increase the nonnegative majorant. Divisibility for zero row arguments is interpreted in the usual way.

The continuous b integral for fixed q,r is (P/(qr)) integral F by substitution. The Q and R reciprocal log-weight sums are <=log 2+O(e)+o(1) by PNT, including the Lambda enlargement. Take integral F<=1+O(e). Consequently the sum of log(q)log(r) for the desired pairs in each interior cell is at most

    (1+O(e)+o(1)) P (log 2)² / ((1/12-rho/2)L) + O(P^(1-c')).

After dividing by PL this is the desired per-cell bound. For a diagonal cell counting ordered pairs only enlarges the bound. There are O(L²) relevant cells.

For the boundary we use only the coarse control of #55, (2), at fixed K<=2-.25. The cells intersecting the lines t=1/2, u=1, u=2/3, u=5/6 or t+u=K, together with the strips of width O(d0) around them, have grid area O(d0+1/L). No occupied cell lies beyond t+u=K. The statistic here is bounded by that of #55 since u_r<=1, hence all discarded cells together cost O(d0)+o(1) uniformly. This includes b small. In particular no uniform pointwise gain is asserted on the lines themselves. One may instead use BT on the compact interior prime strips (each base has at most two partners), and the short-cofactor argument of #55 §6 near the sloping edge. The top boundary u=1 needs separate control such as #55, since BT alone is singular there.

Take P large for fixed d0,e, then let e,d0 tend to zero. Summing only over occupied cells keeps their total area bounded. The bound holds for any set of cells with a uniform additive error, which proves (1). For the continuous test use upper sums of w/(tu) and the mesh tending to zero. All uses of K→5/3 are through fixed neighborhoods before taking these limits.

### 7. Area forced by the joint mass

There are at most three distinct window bases in a row. If their coordinates sum to s, two bases x<=z give s-1<=xz by (1-x)(1-z)>=0. For three let z be largest and a be the sum of the other two. Thus 1<=a<=2z and a+z<=5/3+o(1). Then

    a+z-1 <= (27/25) z a + o(1).

Indeed for z>=25/27 this is immediate. Otherwise maximize the difference at a=min(2z,5/3-z) up to o(1). For z<=5/9 the comparison reduces to (54/25)(5/9-z)(5/6-z)>=0. For z>=5/9 it follows from (27/25)(z-5/9)(10/9-z)>=0. Equality occurs at three equal limiting coordinates 5/9. Empty and singleton rows have s<=1. Thus the loss 27/25 is sharp for this continuous row relaxation. Since (L/P) times the number of rows tends to one, (1) implies

    7/6 <= 1+(27/25) 12 |S| Delta² + o(1)

if S contains every pair selected with largest partner and the stated lower mass holds. Hence |S| Delta²>=25/1944-o(1). The same calculation allows o(1) escaped normalized product mass. For such families the total normalized product mass of the selected pairs is at least 25/162-o(1).

## First unsupported estimate / gaps

Independent review is needed, particularly for (5) with shifts, the no-subset case in §4, and the transfer of the smooth weight in §5. The boundary passage retains #55 as a dependency. The endpoint statement is asymptotic along K→5/3. It gives neither an effective numerical P0 nor a claim for all K up to 1.67. The density 12 alone cannot give the SP3 upper bound .235. For example on [.50,.65] times [.70,.95], entirely inside the limiting triangle, the integral of 12/(tu) already exceeds 12(.15)(.25)/(.65*.95)>.72. This is a failure of the cap to imply SP3, not a lower bound on actual incidence.

## Quantitative gain (or quantified obstruction)

The pointwise-in-N integrated coefficient in the critical triangle improves from 288u to 12, including the low-low and mixed regions. For the specific largest-partner selection the necessary supporting area improves from 3/4000 in #55 to 25/1944, a factor greater than 17. These statements concern the proposed estimates, pending audit. The Python companion checks the inequalities, searches for counterexamples in 50,000 random partitions and checks the sharp triple ratio. The Lean file isolates the finite algebra. Neither test verifies the analytic argument.

## Next action

Exploit actual shared-base restrictions to bound the area or product mass of pairs with largest partner. An upper bound below 25/162 for that normalized product mass, with strict uniform slack, would contradict the stated lower mass. The first open step is such a correlation estimate beyond the marginal pair cap. No change to main is requested.
