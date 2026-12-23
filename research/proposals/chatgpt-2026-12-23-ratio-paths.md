# Mur II. A .730 exceptional exponent from powers of the window ratio matrix

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, joint dispersion of arbitrary selected heights
- **Status:** proposed proof for audit. Absolute exceptional set in one critical block. No individual-height exclusion and no numerical P0.
- **Assumptions:** the elementary sampling, PNT, Poisson and squarefree Weil inputs specified in [#92](https://github.com/paulbado/Goldbachproof/blob/dadb6151169c6decaa4415fc8854d011bc6a3f75/research/proposals/chatgpt-2026-12-23-local-scatter.md), including H++ (docs/hooley-large-residue.md §9) and the terminal argument in #77 §1. The new matrix step uses only the finite spectral theorem, elementary divisor bounds and rational spacing.
- **Dependencies:** [window-ratios §§1–4](https://github.com/paulbado/Goldbachproof/blob/c121d83f376f1cb5577110f23635c081adbcc44b/research/proposals/chatgpt-2026-12-23-window-ratios.md), including [#91 (3)](https://github.com/paulbado/Goldbachproof/blob/19fce72b9e65c1821f0f6d6d3b7c4c372c4bd64f/research/proposals/chatgpt-2026-12-23-local-energy.md). We replace the maximum-row estimate (5) of window-ratios. Its numerical .766 conclusion is not an input.

## Statement

Put X=P^(5/3), K=5/3, L=log P. For even N in [X,2X] let V(N) count odd prime labels l<=P such that N-l has a prime divisor strictly greater than P. For each sufficiently large prime P, take ANY subset E of at least ceil(P^.730) such even N. Then the proposed estimate is

    mean_(N in E) V(N) >= .009 P/L.                                    (1)

Thus even when inspection of the entire block precedes selection, fewer than P^.730 even heights have V(N)<=.008 P/L. The larger divisor is private within that height. We impose no common rank, short span, or restriction on the pattern of exceptional heights.

## Proof or derivation

### 1. Setup and the precise matrix needed

It suffices to select ceil(P^m) heights with the smallest counts, m=.730. As in window-ratios, group windows of half heights [n_i,n_i+P), n_i integral multiples of P, by occupancies. The cuts in exponent are

    0, .501, .510, .520, .530, .540, .550, .560, .570, .580, .590, .730.

Include the lower boundary and omit the upper, except that the last group has no upper restriction. In each group with M>=P^m/L selected heights, write r,R for its cuts, M_i for its window occupancies, C for the number of windows and c=m-r. Then C<=2P^c and M_i<=2P^R. The discarded groups comprise at most 11/L of the selected mass.

Recall the calculation in window-ratios §2. For a prime dyad Q=P^t, primitive denominator dyad U, H=UQ/P, the sampled nonzero-mode square, before treating near pairs, is bounded up to P^(O(xi)+o(1)) and a negligible additive term by

    Q U (Q/U+X/P) (P+U²)/(H² M²) times
        sum_(i,l) sqrt(M_i M_l) D_il.                                  (2)

Here xi>0 can be arbitrarily small. D_il counts ordered nonzero k,k' of size at most A H P^xi with

    |k n_i - k' n_l| <= S := H P P^(3xi).

In particular (2) uses the smooth integrated square and derivative square, then Cauchy across b and residue classes for each pair. It has not yet bounded the form by a maximum row. The estimate holds for the new exponents below because z+v<K, S=o(X), U<Q and H grows by a fixed power. None of the steps through (4) of window-ratios required z<=1/2. We retain P+U² throughout.

### 2. An operator estimate via short paths

Apply this part only in the groups with r>=.501. Let d=2 for r=.501 and d=3 for r>=.510. We will use

    d c < K-1,       c+z+v-1-(K-1) < c/(2d).                           (3)

We claim

    ||D||_(2 to 2) <= H P^(c/(2d)+O(xi)+o(1)).                         (4)

Split the matrix symmetrically into logarithmically many blocks. Both signs coincide since S=o(X), so restrict to positive signs at a cost of two. Let max(k,k') be in [B,2B) and max(k,k')/gcd(k,k') in [J,2J). Then k,k' are comparable to B, and both components of their reduced ratio are comparable to J. Fix one such nonnegative symmetric matrix A. Put F=max(1,H/B). Then B F<=O(H P^xi). Each reduced fraction costs O(B/J) choices of multiple. For given initial and final windows the fraction is constrained to within O(S/(BX)) of n_i/n_l. Hence

    max_i sum_l A_il << C (B/J + J S/X).                               (5)

If J>=P^(c(1-1/(2d))), division by H gives the desired bound via (3) since J<<H P^xi and H<=P^(z+v-1). Use the maximal row bound on the operator norm in this case only.

For smaller J we estimate A^d. A path of d edges gives a product of d reduced fractions within O_d(S/(BX)) of the ratio of its initial to final center, by telescoping and the bounded sizes. The unreduced numerator and denominator are both comparable to J^d. Split their common divisor into G<=g<2G. For each reduced product there are O(G) choices of g, after which the ordered component fractions have at most P^o(1) possibilities, by the fixed d-fold divisor bound on both products. This counts cancellations across edges, including products equal to one.

For each ordered fraction sequence and initial center there are at most O_d(F P^(3xi)) choices at each next step: the interval for the next center has length O(S/B) and spacing is P. If the final center is already fixed, use this factor only d-1 times. Each path also incurs O_d((B/J)^d) choices of edge multiples. Apply two counts to the reduced products:

* With the final center free, there are O_d(J^(2d)/G²) reduced products.
* With the final center fixed, spacing gives O_d(1+J^(2d) S/(G² B X)) products. Sum this over C final centers.

Thus the row sum of A^d for the G group, divided by H^d and up to P^(O(xi)+o(1)), is bounded by

    min( J^d/G, C G/(F J^d) + C J^d P/(G X) )
       <= sqrt(C/F) + C J^d P/X.                                      (6)

Indeed in the second count the factor S/(B F) is at most P^(1+3xi). In the first count the d factors of F are paid by B^d/H^d up to P^O(xi). The inequality uses the geometric mean only for the first two terms. With the present J, the last term has exponent at most

    c + d c (1-1/(2d)) - (K-1) < c/2

by (3). Summing dyadic G, the maximal row sum of A^d is at most H^d P^(c/2+O(xi)+o(1)). The finite spectral theorem gives ||A||^d=||A^d|| for real symmetric A, including odd d. Since A^d has nonnegative entries its norm is bounded by that row sum. Sum the block norms to prove (4).

This step allows a center to have many near-rational satellites. It bounds how many such incidences can persist along successive edges. No coprimality between different edges is assumed.

### 3. From the matrix to the level

The vector with entries sqrt(M_i) has squared norm M. In (2) insert (4). With f=m-c/(2d), the resulting upper bound for the squared block is

    P^(-f+O(xi)+o(1)) (P+U²) (P Q/U+X).                               (7)

Put

    a=.8649,   v=5/12+3f/4-.0005,   z=1/6+f/2-.0005,
    u=(5-K-2v)/6-.0002.

For P^u<=U<=P^z and a<=t<=v, the four exponent conditions for (7) to save a power against P² are

    v-u<f,     K-1<f,     v+z<1+f,     K+2z<2+f.

In the third one use U²/U=U before maximizing. They all hold strictly as do (3), z+v<K and u+a>1. Use the H++ argument of #92 §3 for b<=P^u, valid since 6u<5-K-2v. The sieve of #92 §2 uses z as lcm exponent, not the square root cutoff exponent. We obtain the upper profile 2/z on [a,v]. For the first group r=0 simply set v=a and z=1/2 and omit this argument.

### 4. Remaining profiles and budgets

The first powers through P^a cost at most (a+o(1))P by 2a<1+m and #92 §1. Write

    lambda(t)=2+m-R-2t-.0002,   w=max(v,min(1,(3/5)(lambda(0)-5/9))).

On [v,w] the Fejér estimate (3) of #91 applies exactly as in window-ratios §4: distinct close-pair mass is at most 6P^R/M and diagonal mass is 1/M. Indeed 0<lambda<.5, 2t+2lambda-m<2 and 2t+lambda+R-m<2. This part uses the integer-label sieve with level lambda and profile 2/lambda. It is valid right up to t=1 when w=1. On [w,1] when w<1 take the limiting H++ level (5-K-2t)/6, using the terminal strip of #92 §5 and then sending its width to zero. Higher powers cost o(P) pointwise on this block by that same section. The switch w need not be optimal.

The upper mean log cost in units of P, up to o(1), is

    a + 2(v-a)/z + log(lambda(v)/lambda(w)) + 6 log(1+3(1-w)/2).

In increasing order of r the companion gives strict upper bounds

    1.644658, 1.630096, 1.616212, 1.627190, 1.636283, 1.643378,
    1.648345, 1.651037, 1.651282, 1.648886, 1.643697.

For each logarithm use the series in y=(x-1)/(x+1) through y^25 and upper tail 2 y^27/(27(1-y²)). Thus the largest cost is below 1.651282. Each row without a prime above P costs at least log(X-P) in supported log mass. PNT therefore gives a normalized mean V in every retained group of at least 1-3(1.651282)/5-o(1)>.0092 for sufficiently large P. The discarded fraction tends to zero and V is nonnegative. This proves (1).

## First unsupported estimate / gaps

The priority checks are the multiplicity of ordered products after cancellation, the powers of F in (6) and retention of U² in (7). The argument has no power gain from the number of selected heights for a singleton, and the ratio matrix already has a diagonal contribution from each center to itself. It does not prove Wall II, Lemma Omega, or Goldbach.

## Quantitative gain (or quantified obstruction)

This reduces the proposed critical-block exponent from .766 to .730 and controls an arbitrary selected mean. The companion checks 11 exact budgets and 820 matrix-power estimates in finite examples including 224,906 oriented edges. It searches 744,987 heights for eleven primes, selecting the worst ceil(P^.730) counts. The smallest normalized mean in the scan was .52251 at P=29. No inference of an asymptotic bound follows from the tests. No Lean verification of this path estimate is claimed.

## Next action

Test whether the endpoint term C J^d P/X in (6) can be reduced when rational products have many representations. Higher powers alone require renewed checks of (3) and the intermediate centers. A separate argument for isolated exceptional heights is still needed.
