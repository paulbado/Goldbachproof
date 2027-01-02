# Mur II — unweighted prime-reciprocal terminal sieve and polynomial deletion robustness

- **Author/lane:** ChatGPT sieve and prime-distribution specialist, PI Idriss Olivier Bado.
- **Date:** 2027-01-02, cycle 11.
- **Source:** PR #121 8b6fbfab4c169676d80ce0e7b0bade13ce5fc36a; main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Status:** unconditional asymptotic PAPER theorem, uniform in the target N for fixed parameters. Two reciprocal proofs are rederived below; no numerical starting threshold or Lean certification of analytic inputs. Actual-BadFamily conclusions are necessary conditions, not existence, no closure.
- **Dependencies:** wallii-terminal-reciprocal-sieve-20270101.md (simpler prime-reciprocal method) and wallii-localized-reciprocal-sieve-20270101.md (stationary CRT refinement; prior note conditional on full audit); wallii-actual-robust-multiplicity-20270102.md §3–4 (nested owner sets and exact spacing), wallii-shared-terminal-local-deficits-20270101.md §3 (low prime-power budget, also justified below). No use of F, EH, Hughes, or any proposed pointwise prime correlation. No global exceptional-set transfer is needed in this note.

## 1. The new target and result

Let P→∞ through primes, N even, P^(5/3)≤N≤P^(42/25), I={odd primes i≤P}, m=pi(P)-1, L=log P, K=log_P N. For fixed A≥0 and 0≤delta≤.015, set T=P^(1−delta)/L^A and count true terminal incidences

    H_T = #{(i,q): i in I, q prime, T<q<P, q divides N−i}.

This is pointwise in N, with no BadFamily premise. For sigma=29/250=.116, we obtain

    H_T/m ≤ (2/sigma)(−log(1−delta)) + o(1)          (delta>0),       (1)
    H_T/m ≤ (2A/sigma+o(1)) log L/L                  (delta=0,A>0).   (2)

The implied o(1) in (1) is uniform in N across the sector for each fixed A,delta. In (2) the smaller error scale is verified, not obtained by simply setting delta=0 in (1). T=P is trivial when A=delta=0. A fallback proof with sigma=.0999 works without Weil's theorem, with the same right sides and max delta=.015.

These bounds improve the previous cycle's pointwise joint two-form constant 8delta/(2−K−delta)^2; e.g. its robust loss bound at delta=.001 was about .0786, whereas (1) provides loss ≤.017251. Previous global hyperbola proof already has a stronger level than a naive third-derivative CRT split, so that weaker alternative is deliberately discarded as duplicate; see wallii-hyperbola-short-ap-20270101.md §3. The present advance is to audit the stronger prime-supported method at explicit parameters, derive its UNWEIGHTED pointwise main term (not just a weighted terminal log cap), and transfer to arbitrary deletion robustness of actual BadFamily.

Assume now actual BadFamily(P,N): every N−i is composite with all prime factors strictly below P. Define D_R to consist of i such that for every prime power t=q^a dividing N−i there are ≥R other labels j in I with t dividing N−j. Such a row retains a distinct witness after any deletion of fewer than R other labels. Then for fixed 0<delta≤.015 and R=floor(P^delta),

    |D_R|/m ≥ 1 − (2/sigma)(−log(1−delta)) − o(1).                    (3)

In particular eventually **>98.27%** for delta=.001 (98.27499... before the o(1)), and **>99.82%** for delta=.0001 (99.82757... before the o(1)). For R=floor(L^B) with any fixed B≥0,

    |D_R|/m ≥ 1 − (2(B+2)/sigma+o(1)) log L/L.                        (4)

The earlier 99.2%-type robustness at much smaller exponents is strictly improved. As a separate consequence, for delta=.0147 we obtain ≥.01 m P^.0294 ordered distinct-label wedges with an R-robust center and two fixed distinct high primes >sqrt(P/2). Arithmetic lane may give many more *ordinary* wedges; here the improvement is resistance to adversarial deletions and higher multiplicity of each selected center, not a generic wedge-sparsity contradiction.

## 2. Exact sequence, local density, and analytic target

Let n1=N−P−1 and n2=N−3, so n2−n1=P−2. Work with all pairs (b,q) such that q is prime, T<q≤P, and n1<bq≤n2. This includes all original incidences; it slightly enlarges the q endpoint. For squarefree d≤D=P^sigma, q>d eventually. Thus d|N−bq imposes the *unique* class b≡r_d(q):=N q^(-1) mod d. No restriction gcd(N,d)=1 is needed. For d=1 take r=0, inverse phase 0. The exact number in this class is

    floor((n2/q−r)/d) − floor((n1/q−r)/d).

It is crucial that the lower endpoint is open and upper closed; no uncounted equality correction. Summing over q yields

    A_d = V/d + R_d,
    V=(P−2) sum_(T<q≤P, q prime) 1/q.                              (5)

Hence the dimension-one Selberg density is g(d)=1/d for squarefree d, including p=2. This uses a prime-supported sequence; do not import the dimension-two root count or introduce a singular factor depending on N.

Let h=.1162=581/5000, H=floor(P^h). For j=1,2 and 1≤k≤H, define

    S_j(d,k;J)=sum_(q prime in J) e(k n_j/(dq)−kN q^(-1)/d),
    e(t)=exp(2pi i t),

where J is a subinterval of (T,P]. The Erdős–Turán inequality applied to the finite multiset of fractional parts of (n_j/q−r)/d bounds the sum of each floor error minus its mean. Indeed integrate the discrepancy for arcs [0,t] over t∈[0,1] to bound the sum of fractional parts minus half the cardinal. Consequently

    |R_d| ≪ P/H + sum_(k≤H) (|S_1(d,k;(T,P])|+|S_2(d,k;(T,P])|)/k.

It suffices to prove, for every fixed C,

    sum_(d≤D, squarefree) 3^omega(d) |R_d| = o(P/L^C).             (6)

The factor 3^omega(d) accommodates all ordered squarefree pairs (l1,l2) with [l1,l2]=d. We show a power saving, hence any fixed logarithmic saving. All estimates uniform in N, no average over heights or moduli-residues of primes with N-dependent r is implicitly assumed.

## 3. Fourier and Vaughan reduction

Restrict to a dyad x<q≤2x, or any subinterval, with T/2≤x≤P. For either n=n_j, put

    F = k n/(d x),       alpha0=k n/d,
    W(t)=1_(gcd(t,d)=1)e(−kN t^(-1)/d)

with W=1 if d=1. The phase is W(t)e(alpha0/t). For prime q>d, W makes no change except the desired inverse twist; when replacing prime sum by a von Mangoldt sum, prime powers cost O(P^(1/2)L²) uniformly in d,k. Partial summation dividing by log q recovers the unweighted prime sum; all bounds below are for arbitrary subintervals of each dyad, so the summation is legitimate. Since log q asymp L, dropping the division only weakens power estimates. There are O(L) dyads included in P^epsilon losses.

Choose u=.236=59/250, U=V0=x^u. For t>V0, Vaughan's identity is the exact convolution

    Lambda = mu_(≤U)*log − mu_(≤U)*1*Lambda_(≤V0)
                  + (mu_(>U)*1)*Lambda_(>V0).

To see it, use mu*log=Lambda and log=1*Lambda, split mu and Lambda, and use (mu_(>U)*1)=epsilon0−mu_(≤U)*1; the term Lambda_(≤V0)(t)=0. This proves the needed identity rather than appealing to an unexplained coefficient formula. First two terms give Type I on m≤x^(2u) with coefficients ≤tau(m)log(2x) and inner weights 1 or log t; absorb the latter by partial summation. The last term has variables m,n> x^u and coefficients ≪tau(m), log n. Dyadically subdivide; choose longer variable length M≳sqrt x, shorter length B≳x^u, MB asymp x, B≲sqrt x. Coefficients bounded by P^epsilon for arbitrarily small fixed epsilon (all divisor and fixed log powers absorbed). Product cut and the dyads constrain a variable to an interval, even after shift intersections.

### 3.1 Type I

For fixed m, normalized Fourier expansion of W(mt) modulo d has l1 norm ≤sqrt d by Parseval and |W|≤1, including m nonunit (then zero). Phase alpha0/(mt)+l t/d has second derivative comparable to F/J0² with J0=x/m, uniformly on partial dyads. The second-derivative test gives O(sqrt F+J0/sqrt F) for every frequency. Sum over m≤x^(2u):

    |S_I| ≪ P^epsilon sqrt d (x^(2u) sqrt F+x/sqrt F).             (7)

The constant in the derivative-ratio hypothesis is absolute; moving n_j has n_j asymp N, independent of q. No periodic factor smoothness on real x is assumed: the factor is expanded exactly on integers.

### 3.2 Type II vector differencing, with a simple fallback

Write the bilinear sum as sum_m a_m sum_n b_n W(mn)e(alpha0/(mn)), with support constraints. Cauchy removes the long coefficient and costs O(M P^epsilon). Apply the vector van der Corput inequality to the inner sum over n, in the Hilbert space of m-coordinates. For completeness the inequality is obtained by writing R sum_n v_n = sum_s sum_(r=1..R) v_(s+r), extending v_n by 0, applying Cauchy to the O(B+R) nonzero s, then expanding the norm square. For R≤cB it gives

    ||sum_n v_n||² ≪ (B/R)[sum_n||v_n||²
                        + sum_(1≤ell≤R) sum_n |<v_(n+ell),v_n>|].

The two coefficients b_(n+ell),b_n factor out of the m-inner product. For each valid n,n+ell, write F'=F ell/B. Difference phase is phi(m)=alpha0(1/(n+ell)−1/n)/m, with |phi''| asymp F'/M², monotone first derivative and derivative range length O(F'/M). Integer m-support is an interval intersection, as required by the derivative tests. Periodic correlation W(m(n+ell)) conjugate(W(mn)) has l1 norm ≤sqrt d in its Fourier expansion. The crude second-derivative bound on each m-correlation is therefore

    sqrt d (sqrt(F')+M/sqrt(F')).

Summing shifts and n as above yields

    |S_II|² ≪ P^epsilon x²[1/R
                     + sqrt d (sqrt(FR/B)/M+(FR/B)^(-1/2))].      (8)

Take R asymp min(B,x/F), which grows as a power under parameters below. If F≥M, (8) gives |S_II|≪P^epsilon(sqrt(kn/d)+x^(7/8)d^(1/4)); if F<M, it gives |S_II|≪P^epsilon(x^(1−u/2)+x^(5/4)d^(1/2)(kn)^(-1/4)). This is the fallback level sigma=.0999 with u=.21, h=.1001, delta≤.015; see exact exponent check §4. All these estimates use only the real first/second derivative tests, no Weil input.

### 3.3 Stronger stationary CRT correlation (squarefree essential)

For the main result use theta=.72=18/25. If n or n+ell is nonunit mod d the correlation is identically zero. Otherwise on m units it is e(C m^(-1)/d) for C congruent, up to sign, to kN ell [n(n+ell)]^(-1) mod d, and zero on m nonunits. Define

    d1 = d/gcd(d,kN),      d2 = d1/gcd(d1,ell),      d0=d/d2.

Since d is squarefree, gcd(d0,d2)=1. The CRT factors of this correlation are the unit indicator on primes dividing d0, and the nontrivial inverse-character on primes dividing d2, with invertible twists in the frequency. At p|d0 the normalized Fourier l1 norm is 2(1−1/p)≤2 (the zero frequency is (p−1)/p, each nonzero is −1/p). At p|d2 the inverse coefficient is nonzero; Weil gives all normalized Fourier coefficients ≤2/sqrt p, including zero frequency by its exact value −1/p, and p=2 by trivial bound. Hence the d0 block has l1≤2^omega(d0), while each d2 coefficient is ≤2^omega(d2)/sqrt(d2). This is not a claim of square-root bound for degenerate moduli.

Fix a d0 frequency. The d2 Fourier shifts modulo 1 are equally spaced 1/d2, regardless of the fixed shift. Provided 1≲F'≤CM, the range of phi' has length O(F'/M), with bounded number of integer wraps. There are O(d2 F'/M+1) shifts for which phi'(m)+frequency comes within 1/d2 of an integer at any m in the interval. For each such shift the second derivative test bounds the sum by sqrt(F')+M/sqrt(F')≪M/sqrt(F'), since F'≤CM. For remaining shifts group by their minimum distance to Z between j/d2 and (j+1)/d2; at most O(1) per shell (only the two endpoints of the derivative range can minimize that distance, and the lattice spacing is 1/d2). First derivative is monotone and avoids every integer, so Kuzmin–Landau gives O(d2/j). Summing shells and the CRT coefficients yields

    m-correlation ≪ P^epsilon[
              sqrt(d2 F') + M/sqrt(d2 F') + sqrt(d2)log(2d2)].     (9)

This applies also d2=1 (single frequency). The constants are absolute since variable dyad lengths have fixed ratios. For d2 frequencies classed by distance, first derivative bound is on the actual clipped interval, not an assumption of stationarity at its midpoint.

Choose R asymp min(B,x/(F d1^theta)). The exact upper bound 1≤F ell/B≤CM for 1≤ell≤R follows from parameters in §4 (fixed constants can be included in R). To sum the reciprocal-square-root term in (9), use

    sum_(ell≤R) sqrt(gcd(d1,ell)/ell)
      ≤ sum_(e|d1) sum_(j≤R/e) j^(-1/2) ≤ 2 tau(d1) sqrt R.

The first inequality uses sqrt(gcd)≤sum_(e|gcd) sqrt e. Also d2≤d1,d. The vector differencing calculation now gives

    |S_II|² ≪ P^epsilon x²[
        1/R + sqrt(d1 F R/B)/M + (d1 F R/B)^(-1/2) + sqrt d/M].  (10)

The last term contributes at most P^epsilon x^(3/4)d^(1/4) to |S_II|. If F d1^theta≥M, then R asymp x/(F d1^theta) and d1 F R/B asymp M d1^(1−theta). Therefore |S_II| is bounded by P^epsilon times the sum of
    sqrt(kn) d^((theta−1)/2)               (from 1/R, using d1≤d),
    x^(7/8) d^((1−theta)/4)                (from the next two terms, M≳sqrt x),
    x^(3/4)d^(1/4).
If F d1^theta<M, R asymp B, and sqrt(d1 F)/M≲d1^((1−theta)/2)/sqrt M; all terms are bounded by P^epsilon times the sum of
    x^(1−u/2),
    x^(7/8)d^((1−theta)/4),
    x^(5/4)(d/d1)^(1/4)(kn)^(-1/4) ≤ x^(5/4)d^(1/4)(kn)^(-1/4),
    x^(3/4)d^(1/4).
This proves the stationary refinement independently at the fixed parameters. No estimate of prime sums with a composite nonsquarefree modulus is needed in (6).

## 4. Exact exponent certificate and uniformity

Write a=5/3,b=42/25 for the lower/upper exponents of N. Parameters for the main proof:

    sigma=29/250=.116,  h=581/5000=.1162,
    u=59/250=.236,     theta=18/25=.72,    delta_max=3/200=.015.

For x∈[T/2,P], F=k n/(dx), F/B≳P^(a−sigma−3/2) with a−sigma−3/2=.050666...>0 because B≲sqrt x. Also x/(F d1^theta)≳ x²/(k N) grows at least as P^(2(1−delta_max)−b−h)/L^(2A) (exponent .1738>0); B itself grows as a power. Thus floor of R with R≤c min(B,x/(F d1^theta)) is comparable to that range. F'≤CM since R≤x/F, MB asymp x; all necessary derivative hypotheses are satisfied. The cases Fd1^theta ≷ M have fixed-factor boundary slack (use comparable M,B and constants). For (7) and all Type II terms, summing over d≤P^sigma and k≤P^h with weight 1/k and 3^omega(d) loses only P^epsilon in addition to the following exponents:

    ET truncation:                    1+sigma−h                             = .9998
    Type I first:                     sigma+(b+h)/2+(1−delta_max)(2u−1/2) = .98652
    Type I second:                    2sigma+3/2−a/2                        = .898666...
    Type II case1 diagonal:           (b+h)/2+sigma(1+theta)/2              = .99786
    Type II correlation first:        7/8+sigma(5−theta)/4                   = .99912
    Type II case2 diagonal:           1−u/2+sigma                            = .998
    Type II correlation second:       5/4−a/4+(5/4)sigma                    = .978333...
    Type II final (all cases):        3/4+(5/4)sigma                         = .895
    prime powers:                     1/2+sigma                             = .616

For instance the case1 diagonal sums d^((theta−1)/2), giving P^(sigma(1+theta)/2), and the k sum of sqrt k/k gives P^(h/2). The Type I first uses 2u−1/2<0 so the worst x is at x≍T rather than P; remaining powers in x are positive. Log factors from A are absorbed since A fixed. All comparisons are exact rational and strict; maximum .9998. Choose sufficiently small epsilon to keep the power margin (divisor, dyadic and log powers may be collectively bounded by P^.0001 eventually). The fallback with sigma=999/10000=.0999, h=1001/10000=.1001,u=.21, theta absent, same delta_max, satisfies with (8):

    ET                                .9998
    Type I first                      sigma+(b+h)/2+(1−delta_max)(2u−1/2)
    Type I second                     2sigma+3/2−a/2
    Type II case1 diagonal            (b+h+sigma)/2
    Type II case1 correlation         7/8+(5/4)sigma = .999875
    Type II case2 diagonal            1−u/2+sigma
    Type II case2 correlation         5/4−a/4+(3/2)sigma
    powers                            1/2+sigma.

Maximum .999875, all <1. This simpler proof does not require the stationary refinement. Both yield (6) with arbitrary fixed C because the savings are polynomial. None needs short-interval BV or a large modulus residue distribution theorem.

## 5. Completing the one-dimensional Selberg sieve and normalized cap

Set z=P^(sigma/2), so [d,e]≤D for squarefree sieve weights supported on d≤z. The actual q>T always exceeds z, and T²>N for delta≤.015 uniformly in the compact band; each row has at most one terminal base. Discarding original i≤z costs ≤z=o(P/L^2); all remaining true prime i=N−bq are coprime to product of primes ≤z. Hence the count is upper-bounded by sum over enlarged pair set of (sum_(d≤z,d|N−bq) lambda_d)^2, lambda_1=1. Positivity and (5) give upper bound V/G(z)+o(P/L^C) by (6), with no extra arithmetic factor:
     G(z)=sum_(l≤z,squarefree) h(l),   h(p)=g(p)/(1−g(p))=1/(p−1), g(p)=1/p.

For clarity, optimal weights are obtained by diagonalizing
    sum lambda_d lambda_e g([d,e]) = sum_(l≤z) y_l²/h(l),
    y_l=sum_(l|d) lambda_d g(d),
using 1/g(gcd(d,e))=sum_(l|gcd(d,e))1/h(l). The constraint sum_l mu(l)y_l=lambda_1=1 and Cauchy give minimum 1/G(z). Equality y_l=mu(l)h(l)/G(z), inverse by Möbius gives
    lambda_d=mu(d) prod_(p|d)(1+h(p)) G_d(z/d)/G(z)
where G_d sums h(l) over squarefree l≤z/d coprime to d. The numerator in absolute value counts a subset of terms in G(z), by summing over divisors of d and those l. Thus |lambda_d|≤1 as required for (6). The standard finite Selberg square is not an appeal to any unproved parity-sensitive lower bound.

For G(z) asymptotic, multiplicative coefficients h on squarefree integers convolve 1/n with coefficients of local polynomial (1+X/(p−1))(1−X/p). Nonconstant local coefficients are ±1/[p(p−1)] so absolute first logarithmic moment converges and total coefficient sum=1 (each local sum=1). Harmonic summation gives G(z)=log z+O(1). In particular no singular series depending on N, even for N divisible by every small prime.

By PNT and partial summation,
    sum_(T<q≤P) 1/q = log(L/log T)+o(1)                  (fixed delta>0),
                      =(A+o(1)) log L/L                 (delta=0,A>0).
For the second error scale, write theta(t)=t+o(t) uniformly for t≥T→∞. Integrate theta(t) against 1/(t log t) on [T,P]. The endpoint errors are o(1/L); integrated error is o(1) times log(L/log T)+O(1/L), hence o(log L/L). This is sharper than merely using a generic o(1) in the first formula. For delta>0, log(L/log T)=−log(1−delta)+o(1).

Since m~P/L and G(z)=(sigma/2)L+O(1), (1) and (2) follow from V=(P−2) sum 1/q, the small-i bound z and the power-saving remainder. Main estimate is unweighted, whereas the earlier reciprocal note used log weights and a global collision argument. No step transfers almost-everywhere to pointwise.

## 6. Transfer to actual-BadFamily robustness (all powers, every deletion)

For each prime base q, the finite sets S(q,e)={i∈I:q^e|N−i} decrease with e. The union over exponents with |S(q,e)|≤R is a largest such set, thus size ≤R. Consequently if all prime factors are <P, the set failing R-robustness has size ≤R pi(T)+H_T. For R=floor(P^delta), choose A=2; for R=floor(L^B), choose delta=0,A=B+2. In both cases R pi(T)/m=O(L^(−2)) by PNT. This proves (3),(4) for every actual BadFamily uniformly, with no assumption on independent witnesses. The finite transfer is the prior nested-power lemma in M23RobustDeficits.lean; analytic bounds here are separate PAPER inputs.

The exact rational inequality −log(1−delta)≤delta+delta²/[2(1−delta)] follows by its positive Taylor series, bounding all denominators k≥2 by 2. With sigma=.116, for delta=.001 upper cap is 1999/115884≈.0172500086, and for delta=.0001 cap 19999/11598840≈.0017242241. Strict robustness percentages in §1 follow.

For completeness, the wedge transfer is repeated with updated parameters. Any R-robust row has 2R t≤P−3 for each prime power t|N−i, since i and its R other owners lie in one congruence class modulo odd t, all labels are odd, and consecutive gaps are ≥2t. Thus any robust row bearing at most one high base q>sqrt(P/2) has low prime-power log mass ≥(K−1+delta−o(1))L, using its full factorization and bound on its maximal high power.

Uniform low-prime log mass over all rows is at most (.5+o(1))P. For q≤P^(1/2)/L^C, apply ordinary Bombieri–Vinogradov in pi-form with arbitrary log saving at maximal reduced residues, choose C accordingly; weight by log q≤L, so total error o(P). Mertens prime sum sum log q/(q−1)=(.5+o(1))L, main li(P) times this. Primes dividing N charge at most log N for first powers (only i=q). For the residual strip up to sqrt(P/2), Montgomery–Vaughan Brun–Titchmarsh bound ≤4P/[(q−1)L] makes total O(P log L/L)=o(P). Repeated powers q^e,e≥2 with q^e≤sqrt P and reduced residue cost O(P/L) by the same BT and the convergent sum sum_(q,e≥2) log q/phi(q^e). For q^e>sqrt P, trivial integer spacing costs ≤1+P/q^e; the P-weighted tail of the convergent sum sum log q/q^e is o(P), and the number of relevant powers q^e≤N is O(sqrt N L), with log weights O(L), still o(P) since K≤1.68. Nonreduced residue cases for all repeated powers only i=q|N, at most O(L²) total log contribution. Thus uniform low-mass estimate is independently justified.

Now at delta=147/10000=.0147, a uniform lower fraction of R-robust double-high centers is at least

    1 − (2/sigma)(−log(1−delta)) − 1/[2(2/3+delta)] − o(1)
    ≥ 2532970249/233630000680 − o(1) > .01084 − o(1).

Choose distinct high primes q<r per such center. Its R other witnesses for q and R for r are disjoint, since otherwise 2qr divides the nonzero difference of two odd labels and 2qr>P. Choosing pairs independently within these two *disjoint* sets yields ≥R² distinct ordered witness pairs per center and thus W≥.01 m P^.0294 for sufficiently large P. This is not a count of globally vertex-disjoint wedges, and makes no claim that the witnesses themselves are robust. The geometric distinctness is exact. Again the possible stronger ordinary-wedge result in the separate arithmetic lane is consistent with this.

## 7. Primary-source checks, novelty boundary and first missing estimate

- Graham–Kolesnik, *Van der Corput's Method of Exponential Sums*, Cambridge, Thm 2.1 and 2.2, printed pp. 7–8. Reopened both page images including proofs: https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf . 2.1 applies to monotone derivative at distance ≥lambda from integers, gives O(lambda^(-1)); 2.2 applies to real C² phase with lambda≤|f''|≤C lambda, gives O_C(length sqrt lambda+lambda^(-1)). Checked each shifted reciprocal phase and clipped interval above.
- Montgomery–Vaughan, *Multiplicative Number Theory I*, ch.16, Theorem 16.3, printed p.558: https://public.websites.umich.edu/hlm/math775/ch16.pdf . For any finite multiset and H≥1, arc discrepancy ≤card/(H+1)+3 sum_(k≤H)|exp sum|/k. Integrating it yields precise floor-error estimate without endpoint ambiguity.
- Weil, *On Some Exponential Sums*, PNAS 34 (1948), 204–207, doi:10.1073/pnas.34.5.204; original PDF inaccessible behind PMC browser challenge in this cycle. Independently check exact established prime Kloosterman bound in G. Harcos's self-contained proof Theorem 1 p.1 and pp.2–12, https://users.renyi.hu/~gharcos/weil.pdf . Both prime arguments nonzero there; zero argument evaluates to −1, unit-indicator case handled separately. CRT factors squarefree only. Fallback (8) needs no Weil theorem.
- Vaughan, *The Bombieri–Vinogradov theorem*, pp.1–3 and main theorem (including pi-form by partial summation), https://personal.science.psu.edu/rcv4/Bombieri.pdf ; maximal reduced residue and level sqrt P/log^C P used only in §6. Montgomery–Vaughan, *The large sieve*, Mathematika 20 (1973), Thm 2 (1.10), p.121, https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf ; require y>k and coprime residue for BT, checked. Ordinary PNT/Mertens and finite Selberg algebra used as stated.
- Branch duplicate review: joint lattice method in wallii-hyperbola-short-ap-20270101.md §3 already beats a naive third-derivative CRT level; we did not repeat that weaker approach. Earlier reciprocal/collision results focused on global sparsity of bad heights and explicitly called for audit. Here the new derivation establishes the actual unweighted terminal incidence inequalities (1),(2) at fixed parameters and the substantially stronger pointwise deletion robustness, with the analytic steps rederived and strict exponent certificates. No claim of novel general Weil/van der Corput estimate or of a new global BadFamily exponent.

First remaining lock: prove a uniform constraint on the actual robust joint witness mass together with the all-row smoothness/rank cuts that contradicts (3), or a different sufficient M2/M3 criterion. The many robust rows do not prove either existence or nonexistence of BadFamily. Even stronger ordinary wedge multiplicity need not contradict any known uniform upper bound. No Lemma Omega resolution, no binary Goldbach closure. No extra paid calls or reruns, no workflow changes. The companion script tests exact floors, local Fourier identities, Selberg main algebra and rational parameter checks; finite tests do not certify the analytic asymptotics. No local Lean executable for analytic compilation.

Finite script result (all passed): exact rational main and fallback exponent tables (maxima 4999/5000 and 7999/8000), exact positive center fraction, 66,651 Selberg square ordered terms, 30,000 floor identities, 109,539 CRT correlation residue cases, 24,966 local Fourier entries (complex tolerance only for standard magnitude check), 700 genuine finite heights and 2,699 terminal incidences. No claim of finite verification of an asymptotic threshold.

## 8. Cross-lane assembly: large residual wedge count with a polynomially robust center

The same-cycle arithmetic lane proves a reciprocal owner budget transfer (for any R≥1), and actual pointwise small-residual cap B_beta(K) in its wallii-adaptive-reciprocal-wedges-20270102.md §§2–4. These were independently checked, including full harmonic normalization down to b=1; the following combines them, but does not merge their separate proof obligations. In particular the new ingredient here is polynomial robustness rather than a larger ordinary wedge exponent.

For R=floor(P^delta), the supply of double-high robust centers minus centers with a representation residual ≤P^beta is at least

    [1−2(−log(1−delta))/sigma−1/(2(K−1+delta))−B_beta(K)−o(1)] m.

For delta≤.0001 and beta=.0054 or .0055, its derivative in K remains positive: the favorable derivative ≥1/[2(.68+.0001)^2]>1.0809 exceeds the arithmetic lane's uniform B_beta'(K)<1.0712. Thus minimum at K=5/3. Use arithmetic's rational bounds B_.0054(5/3)<.24495, B_.0055(5/3)<.24953, and the log upper bound from §6. Exact fractions:

    delta=1/10000, beta=27/5000:  lower fraction >398857977713/116005798260000−o(1) >.003438−o(1);
    delta=1/50000, beta=11/2000:  lower fraction >2141211622411/14500144991300000−o(1) >.0001476−o(1).

Hence eventual cohorts h≥.0034m and h≥.00014m respectively, each with every selected pair residual >P^beta, and each center resistant to fewer than floor(P^delta) other deletions. Apply the arithmetic lane's exact reciprocal-budget inequality W_beta≥[P^(2+beta)/(N L²)]·4h³/[(1+1/R)(P/L)sum_q 1/q]². Since sum_q1/q≤log2+o(1)<.6932, exact conservative constants are

    beta=.0054, delta=.0001: W_beta ≥ 3·10^(-7) m P^(2.0054)/(N L²),
    beta=.0055, delta=.00002: W_beta ≥ 2·10^(-11) m P^(2.0055)/(N L²),

where every center is now polynomially robust, not just log-robust. Witness labels may still be nonrobust. These are necessarily satisfied at actual BadFamily, and are not contradictions. Separate arithmetic ordinary-height localized obstruction in its §6 is compatible with these conditions. No independent assertion of uniform upper wedge sparsity is made.
