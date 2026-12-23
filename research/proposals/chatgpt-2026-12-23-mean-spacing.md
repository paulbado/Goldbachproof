# Mur II. Mean reciprocal spacing and fewer than P^.599 exceptions through 7/4

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, dispersion with large residue, deterministic packing at arbitrary heights
- **Status:** proposal for independent audit. Asymptotic exceptional-set theorem. An individual bad height is still possible.
- **Assumptions:** ordinary PNT, smooth Poisson summation, Parseval, elementary divisor bound and finite spectral theorem. No hypothesis of independence, prime distribution in short intervals or Elliott–Halberstam.
- **Dependencies:** [#92 local-scatter §§1–2](https://github.com/paulbado/Goldbachproof/blob/dadb6151169c6decaa4415fc8854d011bc6a3f75/research/proposals/chatgpt-2026-12-23-local-scatter.md) for the label square and low primes, [#95 inverse-sampling §§1–2](https://github.com/paulbado/Goldbachproof/blob/00c4922c175f95d7a936bfdff77034641d971b03/research/proposals/chatgpt-2026-12-23-inverse-sampling.md) for normalization, [#95 exact-products §§1–2](https://github.com/paulbado/Goldbachproof/blob/a338e3681585afdc7735fea6fcde4ddd74804ea1/research/proposals/chatgpt-2026-12-23-exact-products.md) and [ratio-paths §2 (5),(6)](https://github.com/paulbado/Goldbachproof/blob/395a6c8c521c8fe7745fb3851cee3c212d46bae5/research/proposals/chatgpt-2026-12-23-ratio-paths.md) only in the sparse case, [#77 §1 (1)](https://github.com/paulbado/Goldbachproof/blob/638990b3e0fb23d77a4887353e685fc28301f0c3/research/proposals/chatgpt-2026-12-23-prime-grid.md) for the last strip. These are research notes on separate branches. The inverse exponential-sum estimate and numerical budgets of #95 are not used.

## Statement

For P tending to infinity through primes let L=log P and let V(N) count odd primes l<=P for which N-l has a prime divisor strictly above P. Let E be any subset of the even integers in

    P^(5/3) <= N <= P^(7/4).

For sufficiently large P the following are proposed, uniformly in the choice of E.

* If |E|>=ceil(P^.599), the mean of V on E is at least .0025 P/L.
* If E lies in any interval of length 2P and |E|>=ceil(P^.509), the mean is at least .0035 P/L.

Thus fewer than P^.599 heights in the entire band have V(N)<=.002 P/L. In any one such interval fewer than P^.509 have V(N)<=.003 P/L. This includes arbitrary prescribed residues, even when the subset within the residue is chosen after inspection.

## Proof or derivation

### 1. Setup and normalization

Take the ceil(P^m) smallest counts, with m=.599 or .509. For the global statement use clipped dyadic blocks [X,2X] with X=P^K, 5/3<=K<=7/4. For the local statement take X the smallest selected height. We may work with half heights n=N/2 in windows of length P, using a single closed window for the local statement. For the global one use half-open windows starting at multiples of P and group them in each block by dyadic occupancies comparable to P^r, 0<=r<=m. Write c=m-r. Retain groups of total size M>=P^m/L^4. There are O(L²) groups, so a negligible fraction is discarded. All global estimates below apply to a retained group. It contains O(P^c) windows.

Through a=(1+m)/2-.0001 the mean log contribution of first powers of primes q<=P^a to the rows N-l is at most (a+o(1))P. Indeed on a prime dyad Q the squared sample sums of the prime label polynomial and the normalized height polynomial at nonzero residues divided by q are O((P+Q²)P) and O(Q²/M+QL), respectively. Use spacing on the first and add the zero residues then count prime divisors of nonzero height differences on the second. With log q/q the resulting Cauchy cost sums to o(P) from L^10 by 2a<1+m. Below L^10 use the progression upper sieve in #92 §1. Higher powers throughout cost o(P) uniformly by that sieve through sqrt(P), then 1+P/q^j, convergence of the log-weighted reciprocal tail for j>=2 and O(sqrt(N) L²)=o(P). Bases dividing N affect only l equal to the base.

Take clipped dyads Q=P^t above this threshold through t<=1-tau for fixed sufficiently small tau>0. We use the ordinary odd Selberg square of #92 §2 with indices <=P^(z/2), z<t. The zero mode costs at most (2/z+o(1)) P log(2)/L per full dyad in the limit of shrinking smooth enlargement, by PNT and the odd harmonic denominator >=zL/4-O(1). Boundary dyads can be enlarged. Small prime labels cost O(P^(z/2)L) per dyad. It suffices to save a power against P² on the squared normalized nonzero-mode error.

For precision, with a fixed smooth compact majorant W of the label interval [0,1], the odd Poisson term before reduction for each odd lcm d is

    P/(2dq) sum_h (-1)^h W_hat(hP/(2dq)) e(h n inv_q(d)/q).

Here e(x)=exp(2 pi i x). Reduce h/d=k/b with (k,b)=1. The grouped coefficient gamma_b=sum_g alpha_(gb)/g is P^o(1) by lcm inversion and the divisor bound, and (-1)^h=(-1)^k. On b comparable to U=P^u, u<=z, put H=UQ/P and truncate 0<|k|<=J=ceil(C H P^xi) with arbitrarily small fixed xi>0, omitting empty ranges before rounding. Thus J/H<<P^xi. All bounds below suppress P^(O(xi)+o(1)). Constants in O(xi) are absolute for the indicated fixed parameters.

### 2. A mean spacing estimate across residues

Fix a single window of occupancy R with left endpoint n0 comparable to X, and set B=Q/U, Y=X/(UQ). For each b and each unit j mod b split the samples

    theta_q=n0/(b q) mod 1,    Q<q<=2Q,  q=j mod b,

into J equal half-open arcs. Write s for the number in an arc, keeping the b and j groups separate. One may use just the desired prime samples. We claim

    sum_(b,j,arcs) s² << U Q (1+B/H) P^o(1)                            (1)

when t>=K-1 and t+u<=K. These assumptions say Y<=Q/H and Y>=1 respectively.

Count all integer q for an upper bound. Diagonal pairs cost O(UQ). For a positive difference b d, 1<=d<<B, a pair in the same arc satisfies

    || n0 d/(q(q+bd)) || <= 1/J.

For fixed b,d the real expression is monotone, of size comparable to A=Xd/Q² and absolute derivative comparable to A/Q. Its image meets O(1+A) relevant integer neighborhoods. The number of q is therefore

    << (1+A)(1+Q/(J A)).

This step counts q across **all** residues together, with no factor b. Sum in d using X B/Q²=Y. Per b the result is

    << B(1+Y) + B Q/J (1+log(2B)/Y).

Here B Y<=B Q/H because Y<=Q/H is equivalent to X<=P Q. The stronger inequality Y<=B/H would be false in general and is unnecessary. Since J>=H and Y>=1, this proves (1) including the diagonal. In particular the argument does not ask for a worst-residue estimate. If Y<1 the displayed reciprocal term cannot simply be dropped.

### 3. Use the mean before squaring

For a residue j put y=Q/q and F(x)=sum_n e((n-n0)x) in this window. Reciprocity separates a polynomial in theta with coefficients

    A_k(y)=gamma_b (-1)^k U y/(2b) W_hat(k P y/(2b Q))
           e(-n0 k inv_b(j)/b) F(-k inv_b(j)/b+k y/(b Q)).

Take n0 integral, and use the zero residue convention for b=1. The error summed with log q over the samples is the sum of these polynomials at (theta_q,y_q) divided by H R. For fixed y and k the sum over b,j of squared coefficients and their first y derivatives is

    << (U² R + U R²) P^(O(xi)+o(1)).                                   (2)

Indeed -k inv_b(j) permutes the units. Complete to all residues after taking the square, retaining the common shift k y/(b Q). Orthogonality costs b times the number of equal offsets modulo b. Equal offsets contribute O(U² R) in total, while a nonzero difference has P^o(1) divisors. Derivatives on offsets cost at most O(JP/(UQ)) and the transform factors obey the same allowance.

For each b,j and arc take the supremum of the absolute polynomial over that arc and 1/2<=y<=1. The sum of these squared suprema over all arcs for fixed b,j is bounded by

    C J integral_(1/2)^1 sum_k (|A_k(y)|²+|A'_k(y)|²) dy.

To see this, first use the one-dimensional Sobolev inequality in y for each theta, then move the supremum in theta inside the integral. For each of the two resulting polynomials G, on one arc use J times the integral of |G|² there plus twice the integral of |G G'| there, now differentiating in theta. Sum over arcs, use Cauchy and Parseval with degree <=J. The y supremum is needed because the coefficients vary with q.

Bound the sum of absolute sample values by the sum of s times the corresponding supremum. Cauchy over arcs, residues **and b together** gives (1) times the preceding sum of squared suprema for the squared bound. Using (2), O(J) modes, log weights and the factor 1/(H R) gives

    error² << (U Q + P Q/U) (U + U²/R) P^(O(xi)+o(1)).                 (3)

In particular the U Q term survives for U>sqrt(P). The four exponents are below two for R comparable to P^r if

    t<1,    t+u<1+r,    t+2u<2,    t+3u<2+r.                           (4)

We can average the resulting separate window estimates with their actual occupancies. No window count is paid in (3).

### 4. Parameters for the new estimate

For the local result take m=r=.509, a=.7544 and

    z=min((2+.509-t)/3, (2-t)/2)-.0002.

The switch occurs at t=.982. This ensures (4), since t+z<=1.5 and t<=1-tau. We have t>K-1 even at K=7/4 and t+z<K. Integrating 2/z plus the low contribution gives

    a + 6 log((2+.509-a-.0006)/(2+.509-.982-.0006))
      + 4 log((2-.982-.0004)/(1-.0004)) < 1.65972.                    (5)

For the global result use (3) whenever c<.21. Here r>=.389, a=.7994. Take z=min(.5,1+.389-t-.0002). Then t+z<=1.3888, and (4) follows using 2z<=1. The cost is

    a + 4(.8888-a) + 2 log(.5/.3888) < 1.66022.                       (6)

### 5. Sparse groups

For c>=.21 take z=(2-K+.599)/2-.0002. We use #95 exact-products (2) whose squared bound is

    (P Q/U + X) (U² + U P^(r+loss))/M,    loss=max(c/(2d),c+z+1-K),

up to the suppressed factors, with d a positive integer satisfying dc<K-1. To recall the key argument, sample in y at spacing comparable from below to U/Q in each b,j, costing Q/U+X/P on integrated squares with derivative normalized by X/P. Complete the residue sum inside these integrals. For D=k n-k' n' orthogonality enforces b|D. Equal products have divisor multiplicity P^o(1) and cost O(U² H M) up to losses. Nonzero products cost U per pair up to divisor losses and are negligible unless |D|<=U Q P^(3xi) by integration by parts. The remaining center-pair matrix has norm at most H P^(loss+O(xi)+o(1)) by ratio-paths (5),(6), splitting reduced fractions at P^(c(1-1/(2d))). The vector of window occupancies has squared norm O(M P^r). Restoring Q U (Q/U+X/P)/(H² M²) gives the displayed bound. The norm uses only dc<K-1 for small fractions and retains c+z+1-K for large ones.

Use these choices, assigning equality at a c switch to the next case.

| K | c range and d |
|---|---|
| K<=1.71 | d=2 through c<.32, then d=1 |
| K>1.71 | d=3 through c<.234, then d=2 through c<.35, then d=1 |

All have dc<K-1 with fixed slack. Thus c-c/(2d)>=.155 in the first line and >=.175 in the second. In particular z+K-c+loss<2, since z+K-2<.155 or .175 respectively and 2z+1<2. Also loss<c, z<m, 2z<2-K+m and z+1<K. These give all four required gains. The cost is

    a+2(1-a)/z < .9973 K,                                              (7)

by convexity of the left side in K and the two endpoint checks. The level may depend on the block.

### 6. Conclusion and quantifiers

All strict gains are uniform once tau is fixed, so choose xi sufficiently small afterwards. In the last strip above P^(1-tau), (1) of #77 §1 gives O(tau)+o(1) in units of P. Indeed switching to h=(N-l)/q gives interval length P/h at least a constant times P^(2-K-tau), and the two-form sieve there bounds the log cost by 8(1/(2-K-tau)-1/(2-K))+o(1) with an arbitrarily small enlargement of K for the dyadic factor two. This is uniform as 2-K>=1/4. Take the smooth enlargement and tau to zero after the large P limit.

Every nonwitness row costs at least log(X-P) in the supported log sum, and the normalized number of rows tends to one. Thus (5) gives a local lower fraction above .0035. Both (6) and (7) give a global lower fraction above .0025 after the o(1) discard. Taking the worst subset proves the assertions, since the full mean cannot be smaller than the mean of the selected smallest counts.

## First unsupported estimate / gaps

Independent review is needed for the completion and path inputs in §5 and the new use of arc suprema. The first unresolved mathematical step toward Mur II is to exclude isolated exceptional heights. Neither the cycle condition of #96 nor a low witness count at one height has been shown to force P^.509 such heights within distance 2P, or P^.599 in the full band. There is no effective P0.

## Quantitative gain (or quantified obstruction)

The absolute exponent falls below .6 on the entire band, previously .650 near 5/3 and .690 through 7/4 in the exact-products table, with a smaller witness threshold. The separate local result requires no path estimate. The accompanying Python script checks the budgets and finite spacing counts. WilliamsonMeanSpacing.lean concerns finite Cauchy and scalar inequalities only.

## Next action

Improve the U² contribution from equal products for sparse groups, or show that the arithmetic rank constraint forces a cluster larger than the local bound. Merely improving the dense-window profile does not remove the sparse diagonal.
