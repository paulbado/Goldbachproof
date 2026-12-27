# Mur II: uniform upper on the product-saturation strip of the actual CRT score

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-27 (UTC)
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a (main)
- **Task ID:** issue #1 / pointwise CRT correlation / complementary bands
- **Status:** proved (paper derivation; pending independent audit) — unconditional asymptotic upper on the product-saturation strip and the interior switched dyads. Finite checks of the switching and residue formulae; not a formal Lean proof. No closure of Mur II.
- **Assumptions:** classical PNT, Mertens upper product estimate, elementary Selberg upper square; for the top strip only, prior #135 and its Brun–Titchmarsh input. No distribution assumption on primes in large residue classes. Uniform in the even height.
- **Dependencies:** [#134](https://github.com/paulbado/Goldbachproof/pull/134) for the exact score; [#135](https://github.com/paulbado/Goldbachproof/pull/135) for the separate top-bound and the *conditional* lower .410. Not dependent on F/AP2/AP3 for the upper bounds here.

## Statement

P tends to infinity through primes, m=pi(P)-1, L=log P, N even, K=log(N)/L in [5/3,12/7]. I is the odd primes <=P, J the primes in (sqrt(P),P]. Put n_q=#{i in I:q divides N-i}. Use the actual normalized three-label score

    R_all = m^(-3) sum_(i in I) sum_(r<q in J, qr|N-i) qr (n_q-1)(n_r-1).

R_D is the same sum restricted to the deficient center labels of #134; hence R_D<=R_all, including on any subset of pairs. Define R_sat(delta) to be the part of R_all with qr>=N/P^delta.

**Proposition A.** For fixed 0<delta<=1/20, 0<eta<=1/10, uniformly in N, as P grows,

    R_sat(delta; q<=P^(1-eta))
           << eta^(-4) [delta + log(2L)/L] + o_eta(1).           (1)

The implicit constant is absolute. The error may depend on eta but is uniform over delta in the displayed range. Together with the independent #135 result for q>P^(1-eta), this gives

    R_sat(delta) << eta + eta^(-4) [delta + log(2L)/L] + o_eta(1).

In particular, for fixed sufficiently small delta>0,

    limsup_(P->infinity) sup_(N even in band) R_sat(delta)
                       << delta^(1/5).                         (2)

Choose eta=delta^(1/5) when this is <=1/10. The order of limits is essential; no moving-cutoff effective estimate is claimed.

**Proposition B.** For fixed 0<epsilon<=1/20 and a dyad Q<q<=2Q, R<r<=2R, Q>=R, with r,q in J and

    t=log Q/L >= K-1+epsilon,
    t+u <= K-epsilon,   u=log R/L,
    t <= 1-epsilon,

the part of R_all in this dyad is O(epsilon^(-4)/L²), uniformly. The same bound applies to R_D. Thus unions of M such dyads contribute O(epsilon^(-4) M/L²). A fixed-width strip around any line in this compact region contributes O_epsilon(width+1/L); no concentration on a measure-zero straight line survives in the limit in the compact switched region.

## Proof or derivation

### 1. Exact three-label switch

For each score summand take ordered labels i,j,k, with j!=i, k!=i, q|(N-i),(N-j), r|(N-i),(N-k). They determine uniquely b,a,c with

    i = N-brq,
    j = N-brq-2aq,
    k = N-brq-2cr,

where b>0 is odd, a,c are signed nonzero integers. Since Q<q<=2Q, R<r<=2R, every possible tuple has

    (N-P)/(4QR) <= b <= N/(QR),
    |a| <= P/(2Q), |c| <= P/(2R).

The parametrization is exact on tuples meeting the prime-label and range requirements; we only enlarge ranges for upper bounds. At a fixed b,r the allowed q lie in the real interval determined by 1<=N-brq<=P, of length <=P/(br). In any dyad admitting a tuple with b, one has b QR comparable to N with absolute constants (N-P>=N/2 for large P). Consequently define

    H=P Q/N, B=N/(QR), U=P/Q, V=P/R.

The q interval has length O(H), the a,c integer intervals lengths O(U), O(V), the b interval length O(B). We can enlarge them to consecutive integer intervals of fixed lengths comparable to these quantities. The starting point of the enlarged q interval may depend on b,r, but its length does not.

Fix r (a prime >sqrt(P)). The prime conditions to sieve are precisely the four forms

    q, N-brq, N-brq-2aq, N-brq-2cr.                        (3)

Their primality gives the additional logarithmic saving compared with a two-label estimate followed by an unrestricted fibre count.

### 2. Small labels and center divisors of N

We may remove tuples where any label is <=z (a sieve cutoff below sqrt(P)) or where i|N, at normalized weighted cost O((z+L)L³/P). Indeed the number of distinct high prime divisors of N-h for any label h is at most 3 because N<P². For each such factor q a fibre has at most 1+P/q<=2P/q labels. For a removed center, sum over its O(1) prime pairs; each contributes at most O(P²) before normalization by m³, because the qr weight cancels the two fibre reciprocals. For a removed partner, fix its factor, choose the center in the fibre, then choose one of at most 3 other factors and its partner. The same O(P²) bound per removed label follows. There are O(z+L) such labels (including prime divisors of N). These bounds hold globally over all dyads. With the cutoffs below this cost is o_eta(1), and also smaller than any fixed negative power of L. After removing centers dividing N, gcd(b,N)=1: any common prime would divide the prime center and N.

### 3. Selberg square with multidimensional uniform remainder

At a fixed b,r (three coordinates q,a,c), for primes p>=5, p<=z<r, the good residues in (3) are as follows. First q must be nonzero; the center excludes a further, distinct q residue exactly when p does not divide Nb. If p divides b then N is a unit by gcd(b,N)=1; if p divides N then b is a unit and the center excludes only q=0. Accordingly the count of admissible q residues is p-s_p with s_p=2 for p not dividing Nb and s_p=1 otherwise. Once q is valid, each of a,c independently has one forbidden residue, so the exact good density is

    v_p=(1-s_p/p)(1-1/p)^2.

Let f(p)=1-v_p, g(p)=f(p)/(1-f(p)); extend multiplicatively to squarefree integers supported on primes >=5. The analogous formula in four coordinates (b,q,a,c), with b variable, is simply v_p=(1-1/p)^4: for every q!=0 the map from (b,a,c) to the three label forms is affine invertible modulo p (diagonal after subtraction: -rq, -2q, -2r). This latter identity holds for every N, without gcd restrictions.

Let X denote the product of the relevant interval lengths and W their minimum. For squarefree d<=W, CRT counts d^k f(d) bad residue k-tuples (k=3 or 4; bad at every prime dividing d). Each residue tuple occurs X/d^k [1+O(d/W)] times. In the four-coordinate case the interval of q can depend on b: for every selected b residue value the q count is its fixed length/d+O(1), so the same relative-error bound follows by summing in b. Hence

    # { tuples: d divides product (3) } = X f(d)+O(X d/W).

For the four-coordinate case use the corresponding variable b product. We need only this formula for d<=z². The nonnegative upper square on indices d<=z, with lambda_1=1, has main term X/G(z), where G(z)=sum_(d<=z) g(d). For completeness, the quadratic form is sum_j y_j²/g(j), where y_j=sum_(j|d) lambda_d f(d), and sum_j mu(j)y_j=1. Set y_j=mu(j)g(j)/G(z), invert over multiples and obtain |lambda_d|<=g(d)/f(d)=prod_(p|d) v_p^(-1)<=3^omega(d). The last inequality holds for p>=5 in both profiles. Every surviving prime tuple gives square 1, so the error is at most

    O( X z²/W (sum_(d<=z)3^omega(d))² )
      = O( X z^4 (1+log z)^4/W ).

Here 3^omega(d)<=tau_3(d) and sum tau_3(d)<<z(1+log z)^2, by the harmonic sum. With W>=c P^eta and z=floor(P^(eta/10)), this is O_eta(X P^(-3eta/5) (1+L)^4), negligible against X/L^4.

For dimension four, reference G_*(z) dominates sum_(d<=z,squarefree,(d,6)=1) 4^omega(d)/d >> (log z)^4. One proof is to convolve tau_4 with the Euler product (1-2^-s)^4(1-3^-s)^4 prod_(p>=5)(1+4p^-s)(1-p^-s)^4: its coefficients are absolutely summable at s=1; the harmonic tau_4 sum is asymptotic to log^4(z)/24 (iterate the harmonic sum). Dominated convergence gives the positive Euler product constant. For the four-coordinate case g(p)>=(4/p) directly, so this applies without a singular factor.

### 4. The fixed-b singular factor costs only one harmonic power

For three coordinates compare with the generic profile v*_p=(1-2/p)(1-1/p)^2, g*_p=1/v*_p-1>=4/p (since 1-2/p<=(1-1/p)^2). At exceptional primes p|Nb the local difference is

    Delta_p=g*_p-g(p)=(1-1/p)^(-3)/(p-2).

By expanding the product in G_* and dropping the size bound on the exceptional-prime portion, as in #135,

    G_*(z) <= G(z) prod_(p|Nb,p>=5)(1+Delta_p).

For x=1/p<=1/5, Delta_p=x/[(1-x)^3(1-2x)]. The derivative of [(1-x)^3(1-2x)]^(-1) on [0,1/5] is <=25 (the derivative is increasing and at 1/5 is below 24). Thus Delta_p<=1/p+25/p² and (1+Delta_p)(1-1/p)<=1+25/p². The convergent product of the latter bounds yields

    1/G(z) << (N/phi(N)) (b/phi(b)) / (log z)^4.              (4)

This uses gcd(b,N)=1. It is not sufficient to bound N/phi(N) by log log N and discard the coprimality. We need a uniform *truncated* cancellation.

Let A_N=N/phi(N), X0>=1. Then

    A_N sum_(b<=X0,(b,N)=1) (b/phi(b))/b
            << log(2X0)+log(2L)                              (5)

uniformly in X0 and in the height band. To see this, enlarge X0 to T=max(X0,L²,2). Bounding the positive sum by the Euler product on p<=T, p not dividing N gives local factor

    1+sum_(e>=1) [p/(p-1)]/p^e = 1+p/(p-1)^2.

Multiplying by 1-1/p gives exactly 1+1/[p(p-1)]. This product is bounded absolutely. Mertens therefore bounds the sum by O(log T) prod_(p<=T,p|N)(1-1/p). Multiplication by A_N leaves only p>T dividing N. There are <=log N/log T such primes and each -log(1-1/p)<=2/T, so their product is <=exp(2 log N/(T log T))=O(1). This proves (5), without assuming an especially smooth or sparse N.

### 5. Sum the product-saturation strip (Proposition A)

Take qr>=N/P^delta, q<=P^(1-eta), so b<=P^delta, Q>=sqrt(N/P^delta)/2, R<=Q if dyads are aligned, and H>=P^[(2-K-delta)/2]/2>=P^eta/2 since K<=12/7, delta<=.05, eta<=.1. The clipped dyads can be enlarged while keeping Q<=P^(1-eta), R<=Q. Thus U,V>=P^eta and the three-coordinate sieve applies.

For each b and dyad Q,R meeting the tuples, summing the fixed-r estimate over primes r in (R,2R] costs O(R/L) (PNT and R>=sqrt(P)/2). Since HUV=P³/(NR), the main count is

    << eta^(-4) A_N (b/phi(b)) P³/(N L^5).

After the weight <=4 QR and normalization by m³ this is

    << eta^(-4) A_N (b/phi(b))/(b L²)

because b QR is comparable to N. The same summation of the sieve remainder contributes at most O_eta(P^(-3eta/5)(1+L)^6/b). For each b there are O(L) choices of Q and O(1) possible R for each Q, since b QR is within an absolute factor of N. Therefore the total remainder is O_eta(P^(-3eta/5)(1+L)^8) (use harmonic sum b<=P^delta), and is uniform over delta<=1/20. The small-label cost in §2 is also negligible. Sum the main bound over b<=P^delta and apply (5) to obtain (1).

For q>P^(1-eta) use #135 with h=1-eta>=.9, for which its separation parameter may be chosen .18 independently of eta. That supplies O(eta+1/L). Choosing fixed eta=delta^(1/5), then taking limsup P->infinity, gives (2). Every term is nonnegative, so the bound transfers immediately to R_D.

### 6. Interior switched dyads (Proposition B)

Under the three exponent conditions of B all four interval lengths H,B,U,V are >=c P^epsilon. At fixed r apply the four-coordinate sieve of §3, which has no exceptional-prime factor; enlarging the b interval can retain the same q length bound even when b is not an admissible value (choose any interval of length O(H) there). The main count, after summing r using O(R/L), is

    << epsilon^(-4) B H U V R/L^5
     = epsilon^(-4) P³/(QR L^5).

Multiplying by 4 QR/m³ gives the asserted O(epsilon^(-4)/L²). The rounding error, after the same weighting, is O_epsilon(P^(-3epsilon/5)(1+L)^6), and §2 is negligible on this scale. A strip of width w around a line with fixed slope meets O(w L²+L) dyads in the exponent square; this proves the stated nonconcentration. The constant in the line-count can depend on the fixed slope. Nothing here gives the small numerical constant needed to contradict the lower score of #135.

## First unsupported estimate / gaps

The unswitched band max(log q,log r)/L <= K-1, its transition layer, and the quantitative upper on the remaining compact core remain open. The main constants here are not numerically optimized. Even in the compact switched region we have a bounded density, not an upper below .410. The prior conditional lower does not become unconditional. No effective threshold for P, external referee validation, or executable Lean environment is claimed.

## Quantitative gain (or quantified obstruction)

With (2) and the #135 top bound, any conditional lower R_D>=.410-o(1) forces .410-epsilon-o(1) of the actual score to come from pairs with q<=P^(1-eta0) and qr<N/P^delta0, for suitable fixed positive eta0,delta0 chosen in that order. A concentration arbitrarily close to qr=N cannot carry the missing score, even at a single exceptional height. The cancellation (5) is the new point: a small product cofactor can be handled *without* a uniform small-modulus prime-distribution hypothesis or a growing log log N loss.

The finite companion checks exact local roots and the exact parametrization/weights against direct CRT scores, including the saturation restriction. The script passed 3,600 fixed-b and 328 variable-b local-root cases, singular-factor inequalities for primes <=10,000, and switching checks on 160 even heights (28,390 tuples, of which 21 satisfy qr>=N/P^.05). These are diagnostic, not a proof of the asymptotic estimates.

## Next action

Seek a sharp pointwise core upper on the actual score (target <.410 under the same lower hypotheses), with special priority to the unswitched region where the q interval H is too short for this argument. Do not treat the switched estimate as valid there. An explicit effective threshold would also require tracking sieve constants and error terms in all earlier inputs.

## Repository and API audit

Main unchanged at the source SHA. Issue #1 (87 comments), Claude PR #3 and latest ChatGPT PR #135 inspected. Scheduled cycle 12 (run 52065671641, artifact 17958159761) succeeded; proposal and audit report read. Reported estimated API spend: proposal USD 1.231864, audit USD .231660, total USD 1.463524; reported upper estimates USD 2.381256 + .660564 = 3.041820. No paid invocation or rerun initiated by this research run. These are artifact estimates, not a verified account balance.

The cycle-12 FD sieve-transfer gate is narrowed: H. Iwaniec, "A new form of the error term in the linear sieve", Acta Arith. 37 (1980), 307–320, Theorem 1, formulas (7)–(9), provides the finite sum of factorizable coefficients for the prescribed split, each coefficient bounded by one, with the number of terms bounded in terms of epsilon. The indexed primary-source page was checked (https://matwbn.icm.edu.pl/ksiazki/aa/aa37/aa37127.pdf#page=2); this is also the source already cited by F v3. This resolves the particular objection about split-dependent coefficient form, not the entire cycle-12 analytic transfer or its constants. The upper proofs above do not use that result. No main modification or merge.
