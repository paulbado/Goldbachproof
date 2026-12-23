# Mur II. Below two thirds for the full critical block by inverse sampling and residue collisions

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, arbitrary exceptional heights in Mur II
- **Status:** proposed proof for independent review. No pointwise exclusion, explicit threshold or proof of Goldbach.
- **Assumptions:** ordinary PNT and partial summation, elementary divisor bound, smooth Poisson summation, Fourier orthogonality, finite spectral theorem. The needed second derivative estimate is derived below. No Kloosterman estimate or level-of-distribution hypothesis.
- **Dependencies:** [#92 §§1,2,4,5](https://github.com/paulbado/Goldbachproof/blob/dadb6151169c6decaa4415fc8854d011bc6a3f75/research/proposals/chatgpt-2026-12-23-local-scatter.md), [window-ratios §2](https://github.com/paulbado/Goldbachproof/blob/c121d83f376f1cb5577110f23635c081adbcc44b/research/proposals/chatgpt-2026-12-23-window-ratios.md), [ratio-paths §2](https://github.com/paulbado/Goldbachproof/blob/395a6c8c521c8fe7745fb3851cee3c212d46bae5/research/proposals/chatgpt-2026-12-23-ratio-paths.md), [#91 §1, (3)](https://github.com/paulbado/Goldbachproof/blob/19fce72b9e65c1821f0f6d6d3b7c4c372c4bd64f/research/proposals/chatgpt-2026-12-23-local-energy.md), [#77 §1, endpoint (1)](https://github.com/paulbado/Goldbachproof/blob/638990b3e0fb23d77a4887353e685fc28301f0c3/research/proposals/chatgpt-2026-12-23-prime-grid.md). Only the elementary estimates specified here are used. In particular the .730 conclusion is not assumed.

## Statement

Let P tend to infinity through primes, K=5/3, X=P^K, L=log P. Put m=.661. For every subset of at least ceil(P^m) even N in [X,2X], the proposed bound for sufficiently large P is

    mean V(N) >= .003 P/L,
    V(N) = #{odd prime l<=P : N-l has a prime divisor strictly above P}.

Consequently fewer than P^.661 even N in the whole block have V(N)<=.0029 P/L. The set can be chosen after inspection of all the heights. The strict inequality .661 < 2/3 holds without prescribing any progression or rank.

## Proof or derivation

### 1. Common reductions

Take the ceil(P^m) smallest counts. Group half heights n=N/2 in windows [n_i,n_i+P) with n_i integral multiples of P. Keep one light group of all windows of occupancy below P^(m-.32). Group the others by dyadic occupancies, clipping the bottom and top groups. Write occupancy comparable to P^r and c=m-r in [0,.32] for each such group, using lower endpoints (clamp to P^m if necessary). Ignore groups of total mass below P^m/L³. Their combined fraction is o(1). In any retained group the total M=P^(m+o(1)), and in a nonlight group there are at most O(P^c) windows.

As in #92 §1 the first powers of prime bases through P^a cost at most (a+o(1)) P on average in log mass over all prime labels, where

    e0=.0001,   a=(1+m)/2-e0=.8304.

Indeed on a prime dyad Q, nonzero fraction sampling of the label polynomial costs O((P+Q²)P) in squared norm. For the normalized height polynomial it costs O(Q²/M+QL) by counting the prime divisors of nonzero differences, including zero frequencies for this bound. With log weights divided by q, Cauchy saves a power for Q growing polynomially up to P^a since 2a<1+m. From L^10 the same bound summed over dyads is o(P). Use the progression upper sieve of #92 §1 for the smaller primes. Higher powers up to sqrt P cost o(P) by the same progression bound and the convergent sum of log p/phi(p^j) for j>=2. For larger powers the bound P/p^j+1 suffices as sqrt(X)L²=o(P). Bases dividing N allow only l=p, with negligible total.

For Q=P^t above this cutoff we seek a log mass upper profile 2/z, in units P log(2)/L per prime dyad. On the nonlight groups use #92 §2 with odd squarefree Selberg indices up to P^(z/2), W smooth supported on a fixed compact set, majorizing [0,1] with integral arbitrarily close to one. In the Poisson expansion on odd labels replace d,h by b,k after dividing out their gcd. Thus (k,b)=1, b<=P^z, and the new coefficient gamma_b depends only on b and is P^o(1). In a dyad b comparable to U=P^u use H=UQ/P and 0<|k|<=C H P^xi by rapid decay, with xi arbitrarily small. Empty blocks can be omitted. We wish to save a power against P² in the squared remainder, including normalization 1/H, height averaging and the log weight. All bounds below suppress P^(O(xi)+o(1)) factors. Until §5 take t<=1-tau with fixed small tau>0.

For q congruent to h mod b, h a unit, y=Q/q, reciprocity leaves a k-polynomial sampled at n_i/(bq) in each window, with coefficients

    A_ikbh(y) = gamma_b (-1)^k U/(2b) y W_hat(k P y/(2b Q))
                  e(-n_i k inv_b(h)/b) F_i(-k inv_b(h)/b+k y/(b Q)),
    F_i(x) = sum_(selected n_i+j in window i) e(j x),

where e(x)=exp(2 pi i x). Use the trivial character for b=1. This follows from the odd residue 2n inv_q(b)+q mod 2q and reciprocity. Include a smooth y cutoff supported inside (1/4,2) and equal to one on [1/2,1].

### 2. Two coefficient bounds

Let M_i be the window occupancy. For each i,k,y and each fixed order of y derivative we have

    sum_(b,h) |A_ikbh^(j)(y)|²
       << M_i min(P+U², U²+U M_i) P^((2j+4)xi+o(1)).                   (2)

The first bound is window-ratios (4). The primitive rational centers are distinct with spacing at least 1/(4U²), and move by O(P^xi/P). Apply the elementary sampling bound to F_i and its derivatives divided by the corresponding powers of P. For the second bound, at each b the shift k y/(b Q) is common to all residues. As h varies, -k inv_b(h) permutes the units. Enlarge the square sum to all residues and use orthogonality. With derivatives normalized as above it costs at most a constant times b times the number of ordered offsets equal modulo b. Summing the diagonal over b costs O(U² M_i). Each nonzero difference has P^o(1) divisors and costs O(U P^o(1)), giving the second term. The smooth factors and each derivative cost at most the stated powers of P^xi. The same bounds hold for the amplitudes in the derivative of the full polynomial divided by X/P, since |k n_i/(b Q)| << (X/P) P^xi.

### 3. Invert the sample points for a single dense window

Take r>=.51, z<=.5 and

    z <= 4/3 + 3r - 3t - 3 e0,      delta=2/3-r+e0/2.

Put Y=X/(UQ), B=Q/U. For each b,h,i, the points n_i/(bq) modulo one as q runs in its residue class have multiplicity on every arc of length O(1/J), J comparable to max(1,H P^xi), bounded by

    O(B/J + Y P^(-delta)).                                             (3)

To prove this let the lifted arc centers be j+alpha comparable to Y. Since Y grows by a power, for a hit the integer (q-h)/b lies within O(B/(J Y)) of

    g(j) = n_i/(b²(j+alpha)) - h/b.

If the tolerance is bounded below by a positive constant, counting integers directly gives O(B/J). Otherwise cover the interval modulo one about zero by O(1+T B/(J Y)) arcs of radius 1/(4T), T=floor(P^delta). Each is majorized by a constant times a translated Fejér kernel of order T divided by T. The resulting count per arc is

    << Y/T + (1/T) sum_(1<=l<=T) |sum_(j) e(l g(j))|
    << Y/T + sqrt(T B) + Y/sqrt(B).

Indeed |(l g)''| is comparable to lambda=l B/Y² on this interval, of fixed sign. The elementary second derivative bound is O(Y sqrt(lambda)+1/sqrt(lambda)). For lambda small remove the real intervals where the derivative is within sqrt(lambda) of an integer. There are O(1+Y lambda) such intervals of length O(1/sqrt(lambda)). On each remaining piece the first differences are monotone between consecutive integers at distance at least sqrt(lambda) from both, after trimming boundary terms. Telescoping with 1/(e(first difference)-1), whose total variation there is O(1/sqrt(lambda)) by integration, gives the same bound per piece. For lambda bounded below use the trivial estimate.

Now 3 delta < 2(K-u-t)-(t-u) and 2 delta < t-u, so the last display is O(Y/T). This proves (3) uniformly in the residue and the arc. The saving is on the number of wraps of the real interval, and does not multiply the principal B/J term.

As in #92 §4 freeze the coefficients in y by partial summation, treating their initial values and integrating their first derivatives on subintervals. Cauchy in that bounded integral and sampling of the k-polynomial cost O(B+J Y P^(-delta)) times the coefficient squares. Cauchy over q,b costs O(QU L²). Summing (2) over k and dividing by H² M_i² gives the squared bound for this window

    << min(P+U²,U²+U M_i)/M_i (P Q/U + X P^(-delta)).                 (4)

Here J/H << P^xi on nonempty blocks. For the first term use U<M_i up to constants and t<=1-tau. For the second use P+U² << P and 1+K-delta-r<2. This proves the profile in this range separately on every window of the group, hence on its mean.

### 4. Across windows

Apply the argument of window-ratios §2 with (2) in place of its (4). To make the change precise, sample the full polynomial in y at spacing >> U/Q. This costs Q/U+X/P times the integrated squares of the polynomial and of its derivative divided by X/P. Expand before summing over b,h. Integration by parts removes pairs outside

    |k n_i - k' n_l| <= H P P^(3xi).

The derivative losses in (2) allow arbitrary power saving there. A remaining pair costs at most (U²+U P^r) sqrt(M_i M_l) by Cauchy over b,h, up to the suppressed factors. Use the ratio-paths §2 operator bound on the matrix counting these pairs with primitivity dropped. Its norm is at most H P^(c/(2d)+O(xi)+o(1)) provided

    d c < K-1,          c+z+1-K < c/(2d).                              (5)

For clarity, in an edge block with numerator size B' and reduced fraction height J', spacing gives the row bound divided by H of O(P^c/J'+P^c J' P/X) up to suppressed factors. Use it when J'>=P^(c(1-1/(2d))). For smaller J', the d-edge count of ratio-paths (6), with F=max(1,H/B'), bounds the row of the d-th power divided by H^d by

    O(sqrt(P^c/F) + P^c (J')^d P/X).

The product count uses both free and fixed final windows, retaining the common divisor of the product numerator and denominator. By (5) this is O(P^(c/2)) up to losses. Symmetry gives the norm claim. These arguments also cover H bounded or slightly below one. They use only B' F << H P^xi, H P^xi bounded below on nonempty blocks and H P P^(3xi)=o(X). For c=0 use the large J' case directly. This avoids any separate small-denominator input.

The vector of square roots of occupancies has squared norm M. Restoring the same Cauchy and normalization factors as in §3 gives the squared bound

    << P^(-f) (U² + U P^r) (P Q/U + X),       f=m-c/(2d).               (6)

The four conditions are z<f, r<=f, 2z<1/3+f, z+r<1/3+f. The weak inequality uses t<=1-tau. Replacing the first parenthesis by P+U² would instead require f>2/3 in this argument, impossible here.

### 5. Bands and budgets

Use the following parameters on nonlight groups. Partition [0,.32] into 3200 cells [lo,hi] of length .0001. Take d=8,5,3,2 respectively as hi is at most .08,.13,.21,.32, using the first applicable value. Set

    z0=min(.425, 1/3+lo (1-1/(2d))-3 e0),   r0=m-hi,
    Z(t)=4/3+3r0-3t-3 e0,     v=max(a,5/18+r0-e0),
    w=max(a,4/9+r0-z0/3-e0).

Use §3 at level min(.5,Z(t)) on [a,w] if w>a. Indeed then r>=r0>=.51. Use §4 at z0 on [w,1-tau]. The inequalities in (5) and (6) are checked at both endpoints of the c cell, as they are affine there. At t near 1 first fix tau, and choose xi after tau. For the omitted strip use #77 §1 (1) with b=1-tau, costing at most 8(1/(2-K-tau)-1/(2-K))+o(1) in units of P. Its switched interval length is at least a constant times P^(2-K-tau), and K varies by O(1/L) for the actual heights. Thus its cost tends to zero. Sum dyads and take the smoothing and terminal limits. The cost including lower primes is at most, up to o(1),

    a + 4(v-a) + (2/3) log(Z(v)/z0) + 2(1-w)/z0,

omitting the log if w=a. The maximum is below 1.628519.

For the light group use #91 §1 (3) with integer labels and the ordinary Selberg square of level exponent

    lambda(t)=min(m/2-e0+1-T, .32-e0+2-2T),  T=max(t,K/2).

Here the diagonal weight is 1/M and distinct pairs within P have total weight O(P^(m-.32)/M). Thus the squared remainder exponents 2T+2lambda-m and 2T+lambda-.32 are both below two. This includes the short band where X>Q². The profile is 2/lambda throughout. With b=1+.32-m/2 the total cost at most

    a+2(K/2-a)/lambda(K/2)+2 log(lambda(K/2)/lambda(b))+log(lambda(b)/lambda(1))

is below 1.660054. These evaluations use the [companion](chatgpt-2026-12-23-inverse-sampling.py) with rational upper bounds for logs via the series in (x-1)/(x+1) and a geometric remainder.

Every label without a prime above P consumes at least log(X-P) of supported log mass. PNT now gives mean V at least (1-1.660054/K-o(1)) P/L on the retained groups. The discarded mass tends to zero, proving the assertion.

## First unsupported estimate / gaps

No isolated height is excluded. Audit priorities are the inverse sample tolerance in (3), preservation of the common shift in (2), and the ratio-path bound for small H. All constants are asymptotic. Only the scalar exponent implications and a matrix-count inequality are submitted to Lean.

## Quantitative gain (or quantified obstruction)

The proposed absolute exponent falls from .730 to .661 for this block, at the stated smaller witness threshold. There is no rank restriction. The companion tests 1328 inverse hits, 2613 moduli in the shifted-energy calculation and 152263 heights. The smallest normalized mean among the twelve finite worst subsets tested was above .5108 at P=29. None of those finite tests establishes the asymptotic estimate.

## Next action

The light-group cost dominates. Improve the diagonal term in the sampled label sieve or avoid charging the full X on the short band below K/2. A separate argument must still prevent concentration on a prescribed height.
