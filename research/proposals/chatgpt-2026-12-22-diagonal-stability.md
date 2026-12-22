# Deleting the target while preserving the local masses of the right primes

- **Author (lane):** ChatGPT, research for PI Idriss Olivier Bado
- **Date:** 2026-12-22
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a, stacked on PR #53 at 84f325007149f1815056fb8c0e6ce9f784f8459d
- **Task ID:** issue #1 / Wall II / nonzero shifts and the signed Fourier tail
- **Status:** obstruction for review. Uniform nonzero-shift estimates and a comparison supported on genuine prime positions are proved below. The modified coefficients omit some primes. They are not the actual logarithmic prime weights.
- **Assumptions:** [Guth–Maynard, Corollary 1.3](https://arxiv.org/pdf/2405.20552#page=2) for primes in short intervals, and the quadratic upper sieve of [G. Oh, Theorem 1.1](https://web.math.princeton.edu/~gyujino/Selbergsieve.pdf#page=1). The optional larger band assumes RH for zeta with the classical bound for $\vartheta$ as in [Li–Liu after (8.5)](https://hexagonmath.org/pdf/2612.01076v1#page=55).
- **Dependencies:** research/proposals/chatgpt-2026-12-22-lifted-prime-pairs.md for the projector convention. The pair, triple and height-average arguments below do not use any spectral input. Diagnostic in scripts/check_diagonal_stability.py, which imports scripts/check_lifted_prime_pairs.py.

## Statement

Let $P$ tend to infinity, $L=\log P$, $l=\log L$. Fix $5/3<K_1<30/17$ and any $\tau$ with $17K_1/30<\tau<1$. All estimates are uniform for **every even** $P^{5/3}\le N\le P^{K_1}$. Under RH one may take $K_1<2$ with $K_1/2<\tau<1$ instead. Write $\theta_1(n)=\log n$ on odd primes and zero otherwise. Put
$$
 a_n=F(n/P)\theta_1(n),\quad c_m=\theta_1(N-m),\quad
 b_m=H_-(m/P)c_m-H_+(m/P)\theta_1(N+m)
$$
on $1\le m,n\le P$, extending by zero. Use bounded nonnegative functions of bounded variation as in PR #53, with $I=\int_0^1 F(H_--H_+)>0$. For a right sequence $u$ let
$$
 C_h(u)=\frac1P\sum_m a_{m+h}u_m,\qquad D=C_0(b),\qquad
 D_-=\frac1P\sum_m a_m H_-(m/P)c_m.
$$

Partition $[1,P]$ into integer blocks of lengths between $P^\tau/2$ and $2P^\tau$. One can replace just $c$ by $\widetilde c$ in $b$, obtaining $\widetilde b$ with all the following properties simultaneously.

1. The left primes and the entire plus sequence are unchanged. Every nonzero $\widetilde c_m$ still has $N-m$ prime. The mass of $c$ on **each block** is preserved exactly and $0\le\widetilde c_m\le(1+O(l^2/L))c_m$. Yet $\widetilde c_m=0$ at every prime $m$, and $C_0(\widetilde b)=D-D_-\le0$.
2. With the same replacement for **all** shifts and real frequencies,
$$
 \sup_{0<|h|\le P}|C_h(b)-C_h(\widetilde b)|\ll l^4/L,\qquad
 \left|\frac1P\sum_m(b_m-\widetilde b_m)e^{itm/P}\right|
       \ll(1+|t|)P^{\tau-1}. \tag{1}
$$
3. Write $H=P/q$ for any integer $1\le q\le P$ and form the projected polynomial
$$
 U_q(u;t)=H^{-1}\sum_{|k|\le H} C_{kq}(u)e^{ikt/H}.
$$
For the entire period,
$$
 \frac1{2\pi}\int_{-\pi H}^{\pi H}
 \left|U_q(b;t)-U_q(\widetilde b;t)-D_-/H\right|dt
 \ll \sqrt H\, l^4/L. \tag{2}
$$
In particular, fix $\gamma>0$ and allow $1\le H\le L^{2-\gamma}$. The right side is $o(1)$ simultaneously for all these moduli, with no exceptional heights.
4. At a positive proportion of even heights in $[P^{5/3},2P^{5/3}]$ one has $D\ge I$, so the change at zero shift is bounded below. This last assertion is averaged. The construction and estimates (1)–(2) hold pointwise.

## Proof or derivation

### 1. Uniform pair and triple upper bounds

For the pairs of affine forms $(m,N-m)$ or $(m+h,N-m)$ and the triple $(m,m+h,N-m)$, let $k=2$ or 3 be the number of forms. For the triple assume $h\ne0$ and $|h|\le P$. Work on any subinterval of $[1,P]$ of length $X\asymp P^\tau$ or $X\asymp P$, counting only positive prime values. Their simultaneous prime count is
$$
 \ll X l^k/L^k . \tag{3}
$$
For pairs either choice of $h$ including zero is allowed. More precisely the upper bound is
$$
 \ll \frac X{L^k}\prod_{\substack{p\mid\Delta\\p>3}}(1-k/p)^{-1}
$$
where $\Delta=N$, $N+h$, or $hN(N+h)$ respectively. These integers are nonzero and have absolute value $O(P^5)$. For the unshifted pair this sharper estimate will be useful in §4.

To verify the bound, omit the primes dividing $6\Delta$ from the sieve and take $z=X^{1/4}$. At each other prime the forbidden classes are distinct, so the squarefree $d$ count has main term $X k^{\omega(d)}/d$ and error $O(k^{\omega(d)})$. Apply the cited Selberg quadratic form to the product of the forms, indexed by $m$. Repetitions of product values are allowed since the proof sums the square of a divisor sum over the indices. Terms with any prime value at most $z$ cost $O(kz)$ by unit slopes. The denominator is
$$
 D_\Delta(z)=\sum_{\substack{d\le z\\(d,6\Delta)=1}}
                 \mu^2(d)\prod_{p\mid d}\frac{k}{p-k}.
$$
The absolute Selberg coefficients are at most 1 by inserting all divisors of the fixed coefficient index into the coprime sum in Theorem 1.1. The double remainder is
$O((\sum_{d\le z}\tau_k(d))^2)=O(z^2(1+\log z)^{2k-2})$,
where $\tau_k$ counts ordered factorizations into $k$ factors. This follows by summing over the first $k-1$ factors and counting the last by length. The main bound is $X/D_\Delta(z)$.

With only 2 and 3 omitted, $D_1(z)\gg(\log z)^k$. Indeed the Dirichlet series is $\zeta(1+w)^k$ times an Euler product absolutely convergent with positive value at $w=0$. For $p>3$ the local remainder is $(1+k p^{-w}/(p-k))(1-p^{-1-w})^k$, with total absolute nonconstant coefficients $O_k(p^{-2})$. Harmonic summation by induction gives $\sum_{a\le x}\tau_k(a)/a=(\log x)^k/k!+O_k((1+\log x)^{k-1})$. Convolution and dominated convergence give the assertion. Removing the other primes decreases $D_1$ by at most the product in the sharper estimate, by factoring out the part of $d$ supported on $\Delta$. That product is $O(l^k)$ by the prime harmonic estimate up to $L$ and $\sum_{p\mid\Delta,\ p>L}1/p\ll1/\log L$ by the size of $\Delta$. This proves (3).

### 2. Redistribution

On each block $J$, $\sum_{m\in J}c_m=(1+o(1))|J|$ by Guth–Maynard since $|J|\gg N^{17/30+\nu}$ for some fixed $\nu>0$, and $|J|\ll N^{3/5}$. Under RH use the same argument with error $O(\sqrt N\log^2 N)$. By (3) at most $O(|J| l^2/L)$ of this mass lies at prime indices. Set
$$
 \widetilde c_m=c_m\,1_{m\ \mathrm{not\ prime}}\,
 \frac{\sum_{j\in J} c_j}{\sum_{j\in J,\ j\ \mathrm{not\ prime}} c_j}.
$$
Here “not prime” includes 1. For large $P$ the denominator is positive uniformly. This proves part 1. Each block sum of the difference vanishes. Summing by parts against $H_-(m/P)e^{itm/P}$ with total variation $O(1+|t|)$ gives the frequency bound in (1) since the maximum partial sum of the difference is $O(P^\tau)$.

For $h\ne0$ the deleted part of the shift correlation involves the three prime forms in (3). Its absolute normalized contribution is $O(l^3/L)$ after the two log weights. The increased part has relative size $O(l^2/L)$ and the unrestricted shifted pair contributes $O(l^2)$ by (3). Their sum proves (1). This argument breaks down at $h=0$ because two of the three forms then coincide.

### 3. Whole-period comparison

Subtract $D_-/H$ from the difference of the two polynomials. Its remaining coefficients have size $O(l^4/(HL))$ by (1), and there are at most $2H$ of them. Parseval over the period with measure $dt/(2\pi)$ gives squared integral norm $O(l^8/L^2)$. Cauchy–Schwarz costs $\sqrt H$, proving (2).

For example let $L^{1+\gamma}\le H\le L^{2-\gamma}$ with $0<\gamma<1/2$, and $T=L^\beta$, $0<\beta<1$. On $[-T,T]$ even the constant difference costs $O(T l^2/H)=o(1)$ by (3). Hence the integrated central estimates of PR #53 in this range survive up to $o(1)$. On the complement, (2) gives
$$
 \frac1{2\pi}\int_{T<|t|\le\pi H}
 (U_q(b;t)-U_q(\widetilde b;t))\,dt
 =D_-\left(1-\frac{T}{\pi H}\right)+o(1).
$$
This is a loss of information at the very shift of interest. For the slower periods of PR #53 §5 the same (2) holds with the explicit constant removed. We make no smallness assertion about $TD_-/H$ there without a further size restriction.

### 4. Genuine data with a macroscopic change

Put $X=P^{5/3}$. Averaging over even $N\in[X,2X]$ gives
$\operatorname{avg} D=2I+o(1)$.
Indeed for each odd prime $n\le P$, the maps $N\mapsto N\pm n$ cover the odd integers in translated intervals of length $X$. Their prime log sums equal $X+o(X)$ uniformly by the ordinary PNT, and partial summation on the left gives the claimed integral. All these heights are admissible eventually.

For $D_-$ we have $D_-\ll\prod_{p\mid N,\ p>3}(1-2/p)^{-1}$ by the sharper pair bound above. The average of its square is bounded by a constant depending only on the weights. Expand the square of the product as a divisor sum with squarefree coefficients $\prod_{p\mid d}((1-2/p)^{-2}-1)$ for $(d,6)=1$. The fraction of even heights divisible by $d\le2X$ is $O(1/d)$, and the resulting Euler product converges by comparison with $\sum_p p^{-2}$. Since $D\le D_-$, the mean on $D\ge I$ must contribute at least $I+o(1)$ to the total average. Cauchy–Schwarz gives a positive proportion of such heights. On each, $D_-\ge I$ and the edited signed diagonal is nonpositive.

## First unsupported estimate / gaps

A majorant by a factor $1+O(l^2/L)$ times the true right prime weights, block masses, controls of isolated nonzero shifts to additive $O(l^4/L)$, and the central asymptotic to additive $o(1)$ cannot by themselves force the desired signed diagonal. This is a comparison of resolutions. It does not assert that all conceivable joint statistics or exact prime identities are preserved.

## Quantitative gain (or quantified obstruction)

The comparison keeps the actual left primes and uses no new right prime positions. It works on every modulus with $P/q\le L^{2-\gamma}$ and bounds the **full-period absolute error after subtracting the constant**. This is stronger than a model with freely assigned disjoint integer supports for this test.

The script uses 240 small rank-height pairs and two blocks per rank for illustration. In 28 cases a surviving denominator was zero so the redistribution was unavailable. In the other 212 cases it verified block masses, diagonal deletion and a discrete Parseval check. The computed Cauchy–Schwarz upper bound exceeded or equaled the original diagonal in 99 of these cases. These finite data do not test the limiting inequality or supply a cutoff.

## Next action

Seek a statistic that controls the constant term using the exact right coefficients, or achieves resolution beyond the triple-sieve error while retaining joint information across shifts. Merely shrinking the lifted period leaves this comparison intact.
