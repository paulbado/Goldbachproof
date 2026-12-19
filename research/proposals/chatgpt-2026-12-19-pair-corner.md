# Positive distribution level on the entire lower prime triangle

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, original weighted pair incidence
- **Status** Pointwise estimates proposed for independent review. The multiplier 2.27 remains open.
- **Inputs** [Hybrid setup and upper square](chatgpt-2026-12-19-hybrid-pairs.md), [mixed second moment](chatgpt-2026-12-19-grouped-dual.md), the classical second derivative test and the hybrid large sieve as in those notes.

## Result

Write $K=\log_P N$, $5/3\le K<7/4$, with $N$ even. For the smaller and larger prime exponents $u,v$, respectively, take
$$
    1/2<u\le v\le K-1,\qquad
    \lambda_0=1-4K/7.
$$
The distribution estimate (1) of the hybrid setup holds **without an auxiliary prime** at every level strictly below $\lambda_0$. In particular the limiting upper multiplier for prime-pair incidence against $du\,dv/(uv)$ is at most $2/\lambda_0$. The estimates are uniform on compact subintervals of $[5/3,7/4)$ with fixed level slack. On portions where the mixed second moment gives a better level, use the larger one.

This fills the gap $(3-K)/2\le u\le v\le K-1$ of the original hybrid calculation when $K>5/3$. Together with the separate upper sieve for $v>K-1$, it gives a bounded pair density on the whole open domain, even across the old gap. The constants near the gap can be large.

## 1. Shifts by a multiple of the conductor

Use the notation of the mixed second moment with $R=P^u$, $Q=P^v$, $B=N/(RQ)$ and a primitive character $\chi$ of conductor $h\asymp H=P^s$ appearing at modulus $he$. The free variable has smooth compactly supported weight $\psi(b/B)$ supported inside $(0,\infty)$. As there, $B_\chi^*(t)$ denotes the cofactor polynomial with $(b,eN)=1$, after subtraction of the continuous term for the principal character. For $s\le\lambda_0$, $P^{.16}\le |t|\le P^{K-1+\xi}$, we have
$$
 \frac{|B_\chi^*(t)|}{B}
 \ll P^{o(1)}\left(\frac{(H|t|)^{1/6}}{\sqrt B}
                             +(H|t|)^{-1/6}\right).               \tag{1}
$$

Expand coprimality by $l\mid eN$ and set $Y=B/l$. It suffices to bound a sum of $\chi(n)n^{it}$ on any subinterval of $n\asymp Y$ since partial summation restores the smooth weight. If $Y<(h|t|)^{1/3}$ use the trivial estimate $O(Y)$, which is $O(\sqrt Y(h|t|)^{1/6})$ whenever the interval contains a term. Otherwise put $D=\lfloor Y/(h|t|)^{1/3}\rfloor$. We have $hD\le Y$ for large $P$, since $|t|\ge h^2$ by $\lambda_0\le 1/21$. A translation average by $h,2h,\ldots,Dh$, followed by Cauchy, bounds the square of the absolute sum divided by $Y^2$ by
$$
 \ll D^{-1}+\frac1{DY}\sum_{j=1}^{D}
   \left|\sum_{\substack{n\in I\cap(I-jh)\\(n,h)=1}}
      e\left(\frac{t}{2\pi}\log(1+jh/n)\right)\right| .
$$
Here $I$ is the original interval, $e(x)=\exp(2\pi i x)$ and periodicity removes the character apart from coprimality. The second derivative of the phase has absolute value comparable to $\Delta_j=|t|jh/Y^3$. Inclusion-exclusion for $(n,h)=1$ and the second derivative test give an inner bound
$$
 \ll \tau(h)\big(Y\sqrt{\Delta_j}+1/\sqrt{\Delta_j}\big).
$$
Indeed the step $d\mid h$ multiplies the second derivative by $d^2$ while dividing the length by $d$. Averaging and using the choice of $D$ gives
$$
 \ll P^{o(1)}\big((h|t|)^{1/3}/Y+(h|t|)^{-1/3}\big)
$$
for the normalized square. Take square roots, multiply by $Y$ and sum over $l\mid eN$. The subtracted principal integral is negligible here by rapid decay. This proves (1).

For $|t|\le P^{.16}$, Euler summation on the conductor classes gives instead
$$
           |B_\chi^*(t)|\ll P^{o(1)} H(1+|t|).
$$
The complete character sum is zero for a nonprincipal primitive character. In the principal case the integrals sum to the subtracted density integral. Each of the $P^{o(1)}$ divisors $l$ costs at most $O_\psi(h(1+|t|))$ in error.

## 2. The two prime polynomials

If $u+v\le5/4$, use the mixed second moment directly. Indeed $2(u+v)\le5/2<1+K$, $2u+v\le15/8$ and $\lambda_0<\min(1/8,1-K/2)$.

Suppose $u+v\ge5/4$. We have $B\ge P^{2-K}>P^{1/4}$. Below $P^{.16}$ the preceding Euler estimate saves a fixed power relative to $B$ because $.16+1/21<1/4$. The hybrid large sieve and Cauchy on the two prime polynomials lose no power here since $H^2P^{.16}<P^{1/2}$.

For a dyadic height $|t|\asymp V\ge P^{.16}/2$, normalize the integral over characters and heights by $HN$ as in the mixed moment. Using (1) and Cauchy on the prime polynomials bounds it up to $P^{o(1)}$ by
$$
 \frac1H \sqrt{(1+H^2V/Q)(1+H^2V/R)}
      \left(\frac{(HV)^{1/6}}{\sqrt B}+(HV)^{-1/6}\right).
$$
Every term after expanding the square-root bound into four monomials is increasing in $V$ except for $H^{-1}(HV)^{-1/6}$, already power saving at the bottom. At the top $V=P^{K-1+\xi}$, $H^2V\ge Q,R$. The two exponents at this endpoint, up to $O(\xi)$, are
$$
 \frac{7s+4K-7}{6},\qquad
 \frac56(s+K-1)-\frac{u+v}{2}.
$$
The first is strictly negative for a level below $\lambda_0$. The second is at most $5K/14-5/8<0$. Taking $\xi$ sufficiently small proves the distribution estimate by the hybrid setup. The proof includes the diagonal with ordered prime boxes for upper approximation. No separation of the two primes is used.

## 3. A numerical bound on the formerly uncovered triangle

Take $5/3\le K\le1.68$ and $a=2671/2000$ as in the original question. Write $T_{\rm gap}$ for the part of its weighted sum with $(3-K)/2\le u<v\le K-1$. Then
$$
 \frac{T_{\rm gap}}{P/\log P}
 \le \frac{1-a(2-K)}{\lambda_0}
      \log^2\left(\frac{2(K-1)}{3-K}\right)+o(1)
 <.0128
$$
for sufficiently large $P$. Indeed $w_K(u)=w_K(v)=0$ and the maximum of $c_K$ there is $1-a(2-K)>1/3$. The triangle has harmonic area half the displayed logarithm squared. All three factors in the upper bound are nonnegative and increasing. At $1.68$ the logarithm is $\log(34/33)$, bounded above by $1/33-1/(2\cdot33^2)+1/(3\cdot33^3)$, and $\lambda_0=.04$. Boundary strips in $u$ or $v$ away from 1 cost $O(\text{width})+o(1)$ by Brun–Titchmarsh and bounded multiplicity, and the diagonal can be covered by overlapping boxes. The estimates therefore also apply along sequences with varying $K$.

This gives a quantitative upper bound on one portion of the original sum at every height. The multiplier on this portion can be as high as 50. The estimate does not give 2.27 on that portion or on the full sum.
