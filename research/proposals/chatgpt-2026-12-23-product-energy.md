# Mur II. Product energy before determinant Cauchy and a flat-twist obstruction

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, signed well-factorable dispersion, the diagonal ceiling
- **Status:** proposed proof for independent audit. Local mean squares and a uniform-estimate obstruction. No pointwise improvement of the sieve level.
- **Assumptions:** finite Fourier orthogonality, Chinese remaindering, elementary divisor estimates, Poisson summation on smooth compact support. For the single-residue variant only, the squarefree Weil bound for Kloosterman sums (Iwaniec–Kowalski, Analytic Number Theory, Cor. 11.12 as in the repository H++ audit). Ordinary PNT only for the localized example.
- **Dependencies:** [#81 §§1–4](https://github.com/paulbado/Goldbachproof/blob/9f1d9875731ceaeaef250f6580958a45cf7f5dba/research/proposals/chatgpt-2026-12-23-determinant-shifts.md) for the problem, notation and comparison. Compare [the arbitrary-sign obstruction](https://github.com/paulbado/Goldbachproof/issues/88#issuecomment-7991028927) and [Claude Addendum 4](https://github.com/paulbado/Goldbachproof/blob/e602e0f2d143cea633c0eb85bcabefbc8689f00d/research/audits/claude-2026-12-23-audit-80-87.md). No factorization theorem for linear sieve weights is needed for the operator statements.

## Statement

Write e(x)=exp(2 pi i x), e_b(x)=e(x/b), and use the positive determinant sign of #81. Let M be odd squarefree. Write

    K_n(k,y) = M^(-1/2) sum_(x mod M, unit) e_M(-n k inv(x) - y x).
    J = X U/Q²,     V = sqrt(X U J)/M = X U/(M Q).

All parameters are polynomially bounded in P, X,U,Q,J>=1, U/Q<=P^(-delta) for fixed delta>0. Take positive integers k comparable to U and y comparable to J, and n comparable to X. The ranges can be arbitrary fixed subsets of these dyads. In #81 the actual even height is 2n. For smooth weights b_ky(n) with derivatives of order j bounded by O_j(B_ky X^(-j)) on the support under consideration set

    S(n)=sum_(k,y) b_ky(n) K_n(k,y) e(2 sqrt(n k y)/M).

Let psi be a fixed nonnegative smooth bump supported in (-1,1), with integral one, and psi_D(n)=psi((n-n0)/D), supported where n is comparable to X. Suppose M P^delta <= D <= X. Write c_g(y) for the Ramanujan sum over units modulo g, with c_1=1. Define for g|M, m=M/g,

    A_gr(n)=sum_((k,M)=g, ky/g=r) b_ky(n) c_g(y)/sqrt(g),
    B_gr   =sum_((k,M)=g, ky/g=r) B_ky |c_g(y)|/sqrt(g).

Then for every fixed A>0

    (1/D) sum_n psi_D(n) |S(n)|²
      = sum_(g,r) phi(m)/m (1/D) sum_n psi_D(n) |A_gr(n)|²
        + O( P^o(1) (Q J/D + P^(-A)) sum_(g,r) B_gr² ).                 (1)

In particular the main term is a signed square on **equal products within the same gcd class**. A version with specified residue n modulo M and a flat-twist obstruction for the post-Cauchy operator follow below.

## Proof or derivation

### 1. The exact finite transform

By CRT the g part is c_g(y)/sqrt(g), since k is a multiple of g, and the m part has coefficients -n(k/g) and -y inv_m(g) after the CRT scaling. Substitute x=(k/g) inv(w) in the m part to get

    K_n(k,y) = c_g(y)/sqrt(g) times
         m^(-1/2) sum_(w mod m, unit) e_m(-n w - r inv_m(g) inv(w)).

For m=1 interpret the second factor as one. Thus the n frequencies from different g are disjoint reduced fractions with denominator dividing M. The distance modulo one between any two unequal frequencies is at least 1/M. The real phase depends on g r=ky. This last equality is essential even when k and y are not individually units.

Expand the weighted square. For unequal rational frequencies, Poisson in n gives arbitrary power saving. Indeed the derivative of the square-root phase difference is O(V/X)=O(U/(M Q)), smaller than the separation by a power. After scaling to the D interval the derivatives of positive order j of this difference are O_j((D/X)^j V). Each integer translate of the rational difference at distance l has scaled derivative of size at least D l/2 for large P. Repeated integration by parts costs O_B((D l)^(-B)) for every fixed B, and the translates are summable. Since D/M>=P^delta, polynomially many indices and divisor factors are harmless. This proves the P^(-A) error in (1), using Cauchy on the B_gr if necessary.

For matching frequencies sum over w. The factor is c_m(r-r')/m. On the diagonal this is phi(m)/m. For r unequal to r', the normalized smooth n sum costs at most

    O_B( B_gr B_gr' (1 + D g |r-r'|/(M Q J))^(-B) ).                   (2)

In fact the derivative has size comparable to V g |r-r'|/(X U J), and X U J/V=M Q J. The higher derivatives have the same scale after multiplying by the corresponding powers of X. Use the same integration by parts for the zero Poisson translate once the scaled derivative exceeds one, and trivial estimation otherwise. Nonzero translates have arbitrary decay.

Put T=m Q J/D. Since m is squarefree, |c_m(h)|<=gcd(m,h). The absolute row sum of the off-diagonal kernel in (2), omitting the B factors, is bounded for B>=2 by

    (2/m) sum_(d|m) d sum_(a>=1) (1+d a/T)^(-B)
        <= 2 tau(m) T/m = 2 tau(m) Q J/D.

The integral comparison starts at zero and holds even when T<1. Apply twice the product bounded by the sum of squares and symmetry. This proves (1). For example the expression cannot in general be diagonalized on ordered pairs: with k,y all units, opposite weights at (6,10) and (10,6) give zero identically.

### 2. A single residue class

For every residue n0' mod M keep only n in that class and normalize the sum by M/D. Then

    (M/D) sum_(n=n0' mod M) psi_D(n) |S(n)|²
      << P^o(1) (1 + M Q J/D) sum_(k,y) B_ky² gcd(y,M).                 (3)

Indeed K is fixed on the progression. Group by the full product v=ky. In the new summation variable the real phase derivative difference is O(U/Q), so no nonzero Poisson translate is stationary. The analogue of (2) has |v-v'| in place of g|r-r'| and the same denominator M Q J. Its row sum including the diagonal is O(1+M Q J/D). Each product has at most tau(v) pairs. Cauchy on these pairs and the squarefree Weil bound |K_n(k,y)|<=tau(M) sqrt(gcd(y,M)) suffice, including when n is not a unit.

The same divisor calculation gives

    sum_(g,r) B_gr² << P^o(1) sum_(k,y) B_ky² gcd(y,M),

since g r=ky and |c_g(y)|²/g<=gcd(g,y). For bounds B_ky<=B_k the last sum is O(P^o(1) J sum_k B_k²) by summing the gcd over positive y up to a fixed multiple of J.

### 3. A flat twist already attains the diagonal

Consider #81 (4) with z_y=1 throughout a fixed interval T of length comparable to J, and k in an interval I of length comparable to U. More generally any prescribed unimodular vector independent of n is allowed. Suppose J<=M P^(-delta), U and J at least P^delta, and M J U/Q<=M P^(-delta) (equivalently J U/Q<=P^(-delta)). Then in every complete period of M consecutive n comparable to X,

    (1/M) sum_n sum_(k in I) |sum_(y in T) z_y K_n(k,y)
                             e(2 sqrt(n k y)/M)|² >= U J P^(-o(1)).      (4)

For this assertion we also require M<=X and the period to lie in the stated dyadic band. Keep unit k only. Freeze the phase at the first n. For each such k the exact period Gram matrix has diagonal phi(M)/M and off-diagonals of absolute value |c_M(y-y')|/M. Each off-diagonal row sum is O(J tau(M)/M), by summing positive differences through O(J) with the divisor expansion. The phase and arbitrary fixed twist do not change these magnitudes. The motion over the period costs O(U/Q) per entry of the inner sum before the K factor. In the normalized period L² norm each column K has norm at most one, so the triangle inequality bounds the error by O(J U/Q), negligible against sqrt(J phi(M)/M). There are U P^(-o(1)) unit k by inclusion-exclusion. This proves (4). In fact sqrt(J) U/Q<=P^(-delta) suffices by the same calculation.

For a fixed Fourier mode z_y=e(l y/J(n)) with J(n)=nU/Q² the same proof applies if sqrt(J)|l|M/X saves a power. One may take a fixed inner y interval, or a moving interval [J(n),2J(n)] if J M/X=o(1): at most O(1) boundary terms change and their normalized period L² norms are at most one per unit k. This gives a lower bound for an actual constant Fourier mode even when the phase is not frozen in the conclusion. It is not necessary to construct an adversarial sign sequence. This statement concerns the unweighted norm after extension to all k in (4) of #81. It gives no lower bound on the coefficient of this mode in a particular sieve expansion.

### 4. Concrete bulk parameters beyond the diagonal ceiling

Take X=P^(5/3), Q=P^.98, Delta=.05, eta=.001. The following scales are for a localized block of (2) of #81 with natural frequency size H=R S Q/P, without the extra truncation factor P^xi. We use eta=.001 as a separate choice of splitting parameter, not the tiny value fixed for that paper's shift proof. Let R,S be the scales of the coprime a_1,a_2 and of s respectively, with M=a_1 a_2 s. Use U=R H. The exponents of the scales are

    lambda=127/450,   S: .019,    R: 2369/9000,    H: 59/225,
    U: 4729/9000,     M: 4909/9000,    J: 2089/9000.

The hypotheses of (4) hold with slack. Thus a uniform bound for that flat-twist squared norm by U J² P^(-e0+o(1)) still needs e0<=2089/9000, below 6 Delta+2 eta=.302 from the #81 bookkeeping. In particular restricting the operator estimate to the constant mode alone cannot certify this example. Its lambda exceeds 1-3t/4=.265.

In contrast take the signed sum BEFORE determinant Cauchy. Keep a fixed pair of coprime a_i comparable to R and squarefree s comparable to S as in #81 with M squarefree. Use 0<|h_i|<=C H and k=h_1 a_2-h_2 a_1 comparable to U and positive. For large P every such k occurs at most once: equality forces a_1 to divide the difference of the first indices and H/R tends to zero. Hence sum_k B_k²<<H² for the fixed bounded smooth weights. The stationary leading amplitudes of #81 satisfy the smoothness hypothesis after absorbing sqrt(X/n) and keeping the common factor sqrt(Q/J) outside: the stationary point and its smooth cutoffs depend on n through n/X in a compact range. All windows are fixed in h_i,k,y; varying smooth cutoffs on y/J(n) are allowed. Sharp cutoffs depending on n require a separate argument.

Consequently the normalized local mean square of S divided by H^4 J² satisfies

    << P^o(1) (1+Q J/D)/(H² J)             over consecutive n,
    << P^o(1) (1+M Q J/D)/(H² J)           in any one residue modulo M.

The respective savings in the squared exponent are 73/225>.32 for D=P^.78 and 2(59/225)-.98-4909/9000+1.32>.31 for D=P^1.32. These are mean squares on two different sets of heights, not a uniform-in-n substitute into (7) of #81. Positive compact subintervals of the bump give ordinary unweighted upper bounds there. The stationary expansion itself is not needed for (1)–(4).

## First unsupported estimate / gaps

A bound at the specific n selected by a bad family is missing. The n derivatives needed for the smooth amplitudes would also have to be rechecked if the arithmetic coefficients themselves varied with n. No step removes the outer Cauchy inequality, proves a pointwise profile at this level, or estimates all smaller dyadic blocks simultaneously for that purpose.

## Quantitative gain (or quantified obstruction)

The operator obstruction now holds for a prescribed flat mode on some height in every period. On the signed side (1) gives a product-class main term with relative scale Q J/D rather than M Q J/D when the grouped main term is comparable to the envelope. The three scalar Lean checks concern only algebra, the row inequality and the parameter comparisons. The analytic proof is not formalized.

## Next action

Investigate localization in n without losing the full height-interval factor, while retaining the product correlations rather than a free y twist. Test the signed scale with a noncancelling set of product coefficients.
