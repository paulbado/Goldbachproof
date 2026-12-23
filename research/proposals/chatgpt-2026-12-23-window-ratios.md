# Mur II. Fewer than P^.766 exceptional even heights in the entire critical block

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, uniform deterministic concentration and dispersion beyond individual windows
- **Status:** proposed proof for audit. Uncapped absolute count in a dyadic block, no exclusion of a prescribed height, no explicit starting threshold.
- **Assumptions:** as in [local-scatter, #92](https://github.com/paulbado/Goldbachproof/blob/dadb6151169c6decaa4415fc8854d011bc6a3f75/research/proposals/chatgpt-2026-12-23-local-scatter.md). In particular H++ as rederived there from the squarefree Weil bound (Iwaniec–Kowalski, Cor. 11.12 per the repository audit), ordinary PNT, elementary divisor and harmonic sum bounds, Poisson and Parseval.
- **Dependencies:** #92 §§1–3,5, including [the two-form endpoint of #77 §1](https://github.com/paulbado/Goldbachproof/blob/638990b3e0fb23d77a4887353e685fc28301f0c3/research/proposals/chatgpt-2026-12-23-prime-grid.md), and [#91 §1, estimate (3)](https://github.com/paulbado/Goldbachproof/blob/19fce72b9e65c1821f0f6d6d3b7c4c372c4bd64f/research/proposals/chatgpt-2026-12-23-local-energy.md). Only the elementary kernel lemma of #91 is used. No reliance on its packing corollary, the complete progression estimate, #81, the factorable linear sieve or the API pair bound.

## Statement

Take X=P^(5/3), L=log P. For each even N let V(N) count the odd primes l<=P such that N-l has a prime factor strictly above P. For all sufficiently large prime P the proposed bound is

    #{N even in [X,2X] : V(N) <= .004 P/L} < P^.766.                   (1)

A prime above P is private since distinct labels differ by less than P. This bounds in particular the number of restricted-support BadFamily heights. The bound holds for the whole block simultaneously. It gives no pointwise contradiction, and is weaker on a single prime rank than the .658 bound of #85.

## Proof or derivation

### 1. Separate by occupancy before choosing the sieve

Suppose (1) fails. Choose exactly ceil(P^m) exceptions with m=.766. Partition the HALF heights N/2 into intervals [n_i,n_i+P), n_i integral multiples of P. Group occupied intervals by their selected counts in the ranges [1,P^.569), [P^.569,P^.584), and so forth with the final range unbounded as in the table. Keep one group carrying at least one sixth of the selected mass. Denote its C occupied intervals by windows, their counts by M_i, and the total by M. Thus P^m/6<=M<=2P^m. Give all retained heights equal weight. With r,R from the chosen row,

    C <= 2 P^(m-r),      max M_i <= 2 P^R.

| r | R | v | w | upper cost (rounded up) |
|---|---|---|---|---|
| 0 | .569 | .8829 | .984 | 1.658459 |
| .569 | .584 | .9169 | .975 | 1.646112 |
| .584 | .599 | .9225 | .966 | 1.654949 |
| .599 | .614 | .9281 | .957 | 1.656309 |
| .614 | .629 | .9338 | .948 | 1.648633 |
| .629 | .766 | .9394 | .9394 | 1.630919 |

As in #92 let the cost be the mean log mass of prime factors at most P in all rows, with multiplicity, divided by P. Put a=.8829. The first powers through P^a cost a+o(1) by #92 §1 since 2a<1+m. That argument uses only the number and polynomial size of distinct heights. We use successively

* the new estimate below for a<=t<=v at level exponent 1/2,
* the Fejér estimate for v<=t<=w at exponent lambda(t)=2+m-R-2t-.0002,
* H++ for w<=t<1 at limiting exponent (5-5/3-2t)/6.

Here Q=P^t is the lower scale of a clipped prime dyad. Omit empty bands. The first and last rows therefore need only two high-modulus arguments each.

### 2. Primitive frequencies across many windows

Consider a<v. Use the exact Poisson expansion and primitive reduction of #92 §2 with z=1/2. Treat reduced denominators b<=P^u by #92 §3 at each height, where

    u=(5-5/3-2v)/6-.0002.

This step uses the primitive restriction before Cauchy and 2u+v<5/3. The remaining dyads U<=b<2U have P^u<=U<=P^(1/2). Set H=UQ/P, which grows by a fixed power here. Use an arbitrarily small fixed xi>0. Restrict to 1<=|k|<=A H P^xi, (k,b)=1 with A an absolute constant as in #92. All O(xi) losses below have fixed multipliers independent of xi.

**Claim.** With the same normalization as #92 (log q weights and mean over heights), the squared contribution of this dyad is bounded by

    P^(O(xi)+o(1)) (P+U²)/M (Q²/H+X) (sqrt(C)+C H P/X).               (2)

The point is the square root of the number of windows where a direct sum of local bounds would cost C. To see it, write each half height as n_i+j, 0<=j<P, and let F_i be the sum of e(j x) over its selected offsets, with NO normalization. For q=c mod b, (c,b)=1, put y=Q/q and let c* denote the inverse modulo b. By reciprocity the polynomial to be sampled, before the factors 1/(H M) and the q weight, is

    G_(b,c)(y)= sum_(i,k) e(k n_i y/(bQ)) A_(i,k,b,c)(y),
    A_(i,k,b,c)(y)=gamma_b (-1)^k U/(2b) y W_hat(k P y/(2bQ))
                   times e(-n_i k c*/b) F_i(-k c*/b + k y/(bQ)).

Here gamma_b is the primitive coefficient bounded by P^o(1) in #92 §2. Multiply G by a smooth cutoff equal to one on [1/2,1] supported in (1/4,2), included in A. Cauchy over q,b costs O(QU L²) before summing the sampled squared moduli over b,c,q.

For fixed b,c the points y have spacing at least a constant times U/Q. Set B0=X/P. The elementary integral estimate obtained by averaging |G|² over disjoint arcs of length comparable to U/Q and integrating 2|G G'| gives

    sum_q |G(y_q)|² << (Q/U+B0) integral (|G|²+|G'/B0|²) dy.          (3)

The integral here is on the real line. No spacing of the points modulo one is needed. In G'/B0 the same exponentials occur with amplitudes A'/B0+2 pi i k n_i A/(b Q B0).

For fixed i,k,y and either family of amplitudes, the sum over b,c of the squared magnitudes of derivatives of order j0>=0 is at most

    O_(j0)(P^((2j0+4)xi+o(1)) (P+U²) M_i).                            (4)

Indeed the unshifted rational centers -k c*/b are all distinct modulo one and spaced by at least 1/(4U²) by primitivity. Their shifts are O(P^xi/P). The multiplicity per arc of length 1/P is O(1+U² P^xi/P). Apply sampling to F_i and to each derivative of order j divided by P^j, of integrated squared norm at most (2 pi)^(2j) M_i. Each differentiation in y costs at most O(P^xi) after this normalization, and |k n_i/(b Q B0)|<<P^xi. This proves (4).

Expand the integrals in (3) before bounding them. For a pair (i,k),(l,k') with

    |k n_i - k' n_l| > S := U Q P^(3xi),

integrate by parts in y. The phase derivative has magnitude at least a constant times P^(3xi). By (4) and Cauchy in b,c the product derivative of order j0 costs at most P^((j0+4)xi+o(1)) times O_(j0)((P+U²)sqrt(M_i M_l)). Taking j0 sufficiently large in terms of xi makes the entire far contribution negligible, including all polynomially many indices. For the remaining pairs the bound per integrated pair summed over b,c is

    P^(O(xi)+o(1)) (P+U²) sqrt(M_i M_l).

### 3. Count near ratios, including repeated fractions

For fixed i, let D_il count ordered pairs of allowed nonzero integers k,k' with |k n_i-k' n_l|<=S, dropping coprimality and keeping the size restriction only. This matrix is symmetric. We claim

    max_i sum_l D_il << P^O(xi) H (sqrt(C)+C H P/X).                   (5)

Here n_i are comparable to X and separated by at least P. Since S=o(X) by 1/2+v<5/3, the signs agree and the sizes are comparable. Restrict to positive k in [B,2B), k' comparable to B. Write k'/k as a reduced fraction of denominator in [J,2J). Each such fraction has O(B/J) possible multiples.

For fixed i there are O(J²) fractions in the bounded range. For each, the centers n_l must be in an interval of length O(S/B), so at most O(1+S/(BP)) choices occur. Including multiples this gives O(P^(3xi) H J) since B<<H P^xi. Conversely for fixed i,l the fraction lies within O(S/(BX)) of n_i/n_l. Spacing gives O(1+J² S/(BX)) possibilities. Over all l with multiples this gives O(C B/J+C J S/X).

Take the minimum of the first bound and the first term of the second bound, then add its last term. The geometric mean bounds the minimum by O(P^(2xi) H sqrt(C)). The last term is O(P^(4xi) C H² P/X) since J<=2B. Summing logarithmically many dyadic cases proves (5), absorbing logarithms into P^O(xi). In particular a count of distinct reduced fractions alone would miss the multiples even on the diagonal.

By symmetry and 2 sqrt(M_i M_l)<=M_i+M_l the weighted count is bounded by M times (5). Put this in (3)–(4) and restore the squared factors. The resulting expression, up to the stated losses, is

    Q U/(H² M²) (Q/U+X/P) (P+U²) M H (sqrt(C)+C H P/X).

Using H=UQ/P gives (2).

### 4. Exponents, the other bands and contradiction

In every row using (2),

    (m-r)/2 + v - 1/2 < 2/3.

Hence sqrt(C) H P/X=o(1), so the last parenthesis is O(sqrt(C)). Write f=(m+r)/2. Since U²<=P the squared bound in (2) now has exponent at most

    1-f + max(1+v-u,5/3) + O(xi)+o(1).

The table gives f>2/3 and f>v-u with strict margins. Thus choosing xi sufficiently small saves a fixed power compared with P². Together with the small b argument this proves profile 4 over the first band by the Selberg square of #92.

For the middle band apply #91 (3) to the original heights 2(n_i+j) and uniform probability weights. The diagonal mass is 1/M. The mass of ordered distinct pairs at distance at most P is O(P^R/M) because each height sees at most three windows. For d<=Z=P^lambda the sum of absolute integer-label discrepancies is therefore at most

    P^o(1) [Z + sqrt((X+Q²) Z (Z+P^R)/M)].

Here a>5/6, so X<Q². We have 0<lambda<.5, 2t+2lambda-m<2 and 2t+lambda+R-m<2. This saves a power. This middle-band sieve uses ALL integer labels and the corresponding unrestricted Selberg square, with denominator at least log(sqrt Z), exactly as in #91 §3. It need not use the odd Poisson normalization. Thus the profile is 2/lambda.

On the last band use #92 §§3,5 up to 1-tau, with arbitrarily small fixed level slack, then its switched bound over the terminal strip. The higher powers are o(P) pointwise by the same section. Taking the limits in that order gives cost at most

    a + 4(v-a) + log(lambda(v)/lambda(w)) + 6 log(1+3(1-w)/2) + o(1).

When v=w the quotient is one. The rational upper checks in the companion give a strict upper bound below 83/50 in all six cases. But every retained height has at least (#labels)-.004 P/L rows supported on primes at most P, each costing at least log(X-P). By PNT this requires at least (5/3)(1-.004)-o(1)=83/50-o(1), a contradiction.

## First unsupported estimate / gaps

Independent review is needed in particular for the derivative sampling (3)–(4), the two different counts in (5), and the switch between the two sieve normalizations. For a prescribed height neither the number M nor the ratio count supplies a sufficient gain. The proof is only for [X,2X] with X=P^(5/3), with no numerical P0. No assertion of closure of Lemma Omega, Wall II or Goldbach follows.

## Quantitative gain (or quantified obstruction)

This gives a proposed uncapped exponent .766 compared with .8082 from the earlier dispersion route in the critical block. It uses no exponent-pair optimization. The proof retains every frequency in the near-pair count and so is independent of any conjectural cancellation between prime phases.

The companion checks all budgets with rational series tails, 496,688 near pairs across 1,662 rows and 4,958 dyadic tests. It scans 744,987 heights for eleven small primes. Selecting the worst ceil(P^.766) heights gives minimum scaled mean approximately .530805 at P=29. These are finite consistency tests only. The scalar Lean lemmas in #92 do not formalize this new argument.

## Next action

Improve the weighted quadratic form of D_il rather than bounding it by the maximal row. A center with satellites at distinct rational ratios of height O(R) can have order R² neighbors each contributing order H/R pairs. For example take reduced ratios in [3/4,5/4] with both components in [R,2R), a central half height near .72X and round its multiples to the nearest P lattice sites. They remain separated when R² is sufficiently small compared with X/P. For the pairs in the correct orientation, rounding costs at most HP, within S. There are order R² such ratios by elementary Möbius inversion on that fixed polygon. Thus one should not expect to replace sqrt(C) by a subpower loss via a uniform row bound alone.
