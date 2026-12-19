# Large values for two prime factors on the same row

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, common moduli
- **Status** Analytic proposal for review. Exclusion at one height remains open.
- **Inputs** [Hybrid pairs](chatgpt-2026-12-19-hybrid-pairs.md) through the character reduction, [the old corner estimate](chatgpt-2026-12-19-pair-corner.md) for comparison, [Koukoulopoulos, Lemma 3.2](https://arxiv.org/pdf/1405.6592#page=9), [Heath-Brown, Theorem 1](https://arxiv.org/pdf/1601.04493#page=3). The optional last extension uses [Guth and Maynard, Theorem 1.1](https://arxiv.org/pdf/2405.20552#page=1).
- **Checks** [Rational exponent checks](../../scripts/pair_values_20261219.py)

## 1. Distribution on the lower triangle

Let $N=P^K$ be even, $5/3\le K<75/41$. Put $L=\log P$, $M=P/L$. Consider blocks of primes $r\asymp R=P^u$ and $q\asymp Q=P^v$ in
$$
              1/2\le u\le v\le K-1,\qquad w=K-u-v .
$$
The two coefficient sequences on the primes may be **chosen separately and arbitrarily** at each height, with absolute values at most one. In particular one can select the common moduli of [the simultaneous tests](chatgpt-2026-12-19-common-moduli.md) for one label and any subset of the partner primes for the other. We start with product weights $a_r b_q$. Section 7 also gives adaptive intervals and matching labels.

The distribution estimate (1) in the hybrid setup holds without auxiliary primes with a power saving at any level strictly below a positive entry in this table.

| Level | Input |
|---|---|
| $1-K/2-u/8$ | Hybrid large values and the cofactor square |
| $1-11K/20$ | Same inputs, optimizing also for large $u$ |
| $(75-41K)/100$ for $9/5\le K<75/41$ | Additional large-value estimate of Guth and Maynard |

Uniformity holds with fixed slack, including along varying heights and dyadic scales in the indicated range. The second entry is positive through $K<20/11$. At $K=5/3$ the whole lower triangle has level at least $1/12$, improving $1/21$ in the previous uniform corner estimate. At $K=1.8$ the last entry gives $.012$. The upper multiplier $2/\lambda$ at a limiting level $\lambda$ still exceeds the original target.

For precision, take a fixed nonnegative smooth window $W_0$ supported in a compact interval and a block of each prime label. For $d$ coprime to $N$ write
$$
 A_d=\sum_{r,q}a_r b_q
     \sum_{m\ge1,\ (mrq,N)=1,\ mrq\equiv N\bmod d}
          W_0((N-mrq)/P),\quad
 X=P\int W_0\ \frac{\varphi(N)}N
              \sum_{r,q,\ (rq,N)=1}\frac{a_r b_q}{rq}.
$$
At a level $\lambda'$ with the specified slack we prove for some $c>0$
$$
       \sum_{d\le P^{\lambda'},\ (d,N)=1}|A_d-X/d|\ll P^{1-c}.     \tag{1}
$$
The indices in the inner sum run over all integers in the window, before sieving. In particular this result controls actual simultaneous divisibility by $r$ and $q$.

## 2. Character reduction and the free cofactor

Use the argument of the hybrid note with $B=N/(RQ)=P^w$ and a fixed smooth cofactor cutoff $\psi(m/B)$ equal to one on the window. Write $d=he$ for primitive conductor $h$ and hold $e$ fixed. Include the restrictions of coprimality to $eN$ in the coefficients. For $h\asymp H=P^s$, $0\le s\le\lambda'$, put
$$
             T=K-1,\qquad V=T+2s .
$$
Here $T$ and $V$ are exponents. Write $\int_*$ for integration over $|t|\le P^{T+\xi}$ summed over these primitive characters, with $\xi>0$ arbitrarily small after the fixed level slack. Normalize the prime polynomials by dividing by their lengths $R$ and $Q$, respectively, writing $F_u,F_v$ for the results. Their terms before division are $a_r\chi(r)r^{it}$ and $b_q\chi(q)q^{it}$. Normalize the cofactor polynomial by $B$ and subtract the continuous principal term to get
$$
 G=\frac1B\left(\sum_{(m,eN)=1}\psi(m/B)\chi(m)m^{it}
     -\mathbf1_{h=1}\frac{\varphi(eN)}{eN}\int_0^\infty\psi(y/B)y^{it}\,dy\right).
$$
As in the hybrid reduction, Mellin inversion of $W_0$ and the factor $1/\varphi(he)$ reduce (1) to a power saving for
$$
                   P^{-s}\int_* |F_u F_v G| .                     \tag{2}
$$
The principal term gives $X/d$ since $r,q>d$. The dyads and the sum with weight $1/e$ cost only powers of $L$. In the following estimates a loss $P^{O(\xi)+o(1)}$ is allowed.

For $|t|\le P^{.01}$, inclusion-exclusion over $l\mid eN$ and Euler summation in the conductor classes give $G\ll P^{o(1)} H(1+|t|)/B$. The complete character sum is zero except at conductor one, where the integrals add up to the term subtracted. Thus this part of (2) is $\ll P^{2s+.02-w+o(1)}$. Here $w\ge2-K$ and $2s\le 2-K-1/8$ for the first level or $2s\le2-K-K/10$ for the second. At the optional third level $s\le.012$. All give a power saving.

At $|t|\ge P^{.01}$ the continuous term is negligible by rapid decay. In this range for $s\le.001$ one has
$$
                              G\ll P^{-c_0}                       \tag{3}
$$
for an absolute $c_0>0$. To verify this, in the inclusion-exclusion remove $l>P^{.005}$ trivially at normalized cost $P^{-.005+o(1)}$. For the rest split into classes modulo $h$. Each interval has scale $Z=B/(lh)\ge P^{.16}$ for large $P$ since $w\ge2-K>7/41$. On that scale the logarithmic phase has sixth derivative of fixed sign and absolute size comparable to $|t|Z^{-6}$. By Heath-Brown's derivative estimate with $k=6$, the exponential sum on subintervals after division by $Z$ is
$$
 \ll P^{o(1)}
       \big((|t| Z^{-6})^{1/30}+ Z^{-1/30}+|t|^{-1/90}\big).
$$
The same estimate holds for shorter subintervals by using their length in his theorem with the same derivative scale and bounding the positive powers of length by the full scale. Partial summation restores the smooth weight. Each term saves a power since $|t|\le P^{.84}$ for small $\xi$. Summing the residue classes and the $P^{o(1)}$ divisors proves (3).

## 3. Simultaneous large values

For the remaining range fix dyadic absolute sizes of the three polynomials $P^{-a_u},P^{-a_v},P^{-c}$, respectively. Values smaller than $P^{-5}$ are harmless in (2), so logarithmically many dyads suffice. The polynomials are bounded, and their exponents may be taken nonnegative up to $o(1)$. If the measure of a block (summed over characters) is at most one, it saves a power by the factor $P^{-s}$ or by (3). Otherwise write its measure as $P^{V-x}$, $0\le x\le V$, allowing an $O(\xi)+o(1)$ adjustment at the lower end. We suppress errors of this size in exponent inequalities. For each character a maximal $1$-separated set of times in the block has cardinality at least half its measure. Thus bounds for well-spaced large values apply to these measures.

For a polynomial of length $P^z$ normalized by its length, with coefficients of size $P^{o(1)}$, write $P^{-a}$ for the size on the block. For each of the two prime polynomials and the **square** of the cofactor polynomial, Koukoulopoulos's formulation of the hybrid large sieve and Huxley bound gives
$$
 V-x\le \min\{\max(V,z)-z+2a,\
                  \max(2a,V-2z+6a)\}.                             \tag{4}
$$
Indeed insert a threshold $P^{z/2-a-o(1)}$ on the critical line in Lemma 3.2, multiplying the coefficients by $\sqrt{n/P^z}$ to obtain that normalization. If this threshold falls below one, the resulting bounds hold trivially for $a\ge z/2$. On the square of the cofactor polynomial $z=2w$, $a=2c$ since the pole term was negligible. Its coefficients are divisor-bounded by convolution. The character and time variables remain the same. The support intervals need only be within constant multiples of the length.

As $u\le v\le T\le V$, (4) on a prime polynomial of length exponent $z=u,v$ gives
$$
 a_z\ge (z-x)/2+J_z(x),\qquad
 J_z(x)=\min\left((V-z)/2,\ (2x-z)_+/6\right).                    \tag{5}
$$
For the free cofactor we also have the fourth moment
$$
                              c\ge w/2-x/4.                       \tag{6}
$$
To justify (6) when $2w>V$, use the **dual** cofactor polynomial as in the [mixed second moment](chatgpt-2026-12-19-grouped-dual.md) §1. After inclusion-exclusion over $l\mid eN$ its length before dyadic decomposition is at most $P^{\epsilon}lD$, $D=HP^{T+\xi}/B$. A dyad of length $Y$ on the critical line has fourth moment at most $P^{o(1)}(P^{V+\xi}+Y^2)$ by the hybrid large sieve on its square and the divisor bound. For this assertion the square of its coefficient norm after convolution is $P^{o(1)}$ because each initial coefficient is $O(Y^{-1/2})$. The Mellin shift supplies prefactor $(Bl)^{-1/2}$ after normalization. Thus this dyad contributes at most
$$
       P^{2\epsilon+O(\xi)+o(1)} B^{-2}(P^V+D^2)
$$
to the fourth moment, and $D^2\le P^{V+2\xi}$ since $2w>V=T+2s$. Minkowski over the rapid transform, divisors and dyads gives (6) on taking $\epsilon$ arbitrarily small. For $2w\le V$ the first part of (4) applied to the original cofactor square gives (6) directly.

Write $\mathcal L=w/2-c$. The exponent of a block in (2) is at most
$$
        s+K/2-1+\mathcal L-J_u(x)-J_v(x).                           \tag{7}
$$
When $x\ge3V/2-u$, we also have $x\ge3V/2-v$, so the cap in (5) is attained at both lengths. Then $a_u,a_v\ge(V-x)/2$ and the block exponent is at most $-s-c$, strictly negative with fixed slack by (3). Otherwise $J_u(x)=(2x-u)_+/6$. By (6)
$$
       \mathcal L-J_u(x)\le x/4-(2x-u)_+/6\le u/8.                \tag{8}
$$
This proves the first level.

## 4. Optimizing in the prime lengths

If $u\le2K/5$, (8) gives at most $K/20$. Otherwise $w\le K-2u\le K/5$. Use the second part of (4) on the cofactor square to get
$$
 c\ge \min((V-x)/4,(4w-x)/12),\qquad
 \mathcal L\le\max((2w-V+x)/4, w/6+x/12).
$$
After subtraction of $(2x-u)_+/6$ both terms are largest at $x=u/2$. There their maxima are bounded by
$$
 \frac{2K-7u/2-V}{4},\qquad \frac K6-\frac{7u}{24}.
$$
Both decrease with $u$, and at $u=2K/5$ each is at most $K/20$ by $V\ge K-1$ and $K\ge5/3$. This proves the second level.

## 5. An optional improvement using Guth and Maynard

Assume $9/5\le K<75/41$ and $s<(75-41K)/100$. Put $A=(1-9K/25)/4$. It suffices to show that the correction in (7) is at most $A$ because $1-K/2-A=(75-41K)/100$. We keep the treatment of both capped terms as before. If $u\ge.755$, the two bounds at the end of §4 are less than $.085$, smaller than $A$. If $u\le.755$ and $x\ge.49$, (8) gives at most $.755/6-.49/12=.085$. We are left with $u\le.755$ and $x\le.49$.

Apply Guth and Maynard's Theorem 1.1 separately for each character to the polynomial of length $P^z$. There are $O(H^2)$ characters. The coefficient sequence can absorb the character. Divide by an upper bound $P^{o(1)}$ to make the coefficients at most one in absolute value. A fixed number of dyadic intervals cover its support, and conjugation treats negative times. The theorem applied to a block of size $P^{z-a}$ before normalization gives
$$
           V-x\le 2s+\max(2a,\ 4a-2z/5,\ T+4a-8z/5).
$$
Consequently for $z\le.755$ and $x\le.49$ we have
$$
 a\ge(z-x)/2+(x-\theta_z)_+/4,\qquad
              \theta_z=\max(8z/5-T,2z/5),                        \tag{9}
$$
using also the first bound of (4). Indeed the possible cap from $2a$ adds $(T-z)/2$, at least $(x-\theta_z)/4$ since $x\le.49<T-2z/5$. Here $T\ge.8$.

If $u\le2K/5$, apply (9) at $z=u$. The correction in (7) is then at most $\theta_u/4\le A$, since $T=K-1$ and $K\le25/13$. Otherwise $2w\le2K/5\le u$. Apply (9) also at $z=2w$ and $a=2c$. Since $\theta_{2w}\le\theta_u$, the correction is at most
$$
       x/4-(x-\theta_u)_+/4-(x-\theta_{2w})_+/8
           \le(\theta_u+\theta_{2w})/8 .
$$
Here $\theta_u=8u/5-T$ because $u\ge2K/5$ and $K\le25/13$. Using $w\le K-2u$ and $u\ge2K/5$, both choices for $\theta_{2w}$ give a sum of the two thresholds at most $2(1-9K/25)$. This proves the last level.

## 6. Partner counts on prescribed modulus sets

Let $\mathcal U,\mathcal V$ be arbitrary sets of primes in fixed exponent intervals forming a rectangle strictly inside $1/2<u<v\le K-1$. They may depend on $N$. Let $\lambda$ be a positive uniform lower bound for the available limiting levels on that rectangle. The upper square of the hybrid note applied to (1), with nonnegative indicator coefficients and a smooth majorant of the index interval, gives
$$
 \frac1M\#\{(i,r,q): i\le P\text{ odd prime},\ r\in\mathcal U,\ q\in\mathcal V,
                     \ rq\mid N-i\}
 \le \frac2\lambda\sum_{r\in\mathcal U}\frac1r
                 \sum_{q\in\mathcal V}\frac1q+o(1).                \tag{10}
$$
Each prime index dividing $N$ is negligible and each $N-i$ has bounded prime-pair multiplicity. The same proof allows the two rectangular sides in reverse order. The error in (10) is uniform over the sets because the distribution bound is additive and uniform for all the product coefficients.

In particular fix $\mathcal V$, write $\pi_r(\mathcal V)$ for the number of prime-index incidences in (10) at a given $r$, and let $b=\sum_{q\in\mathcal V}1/q$. Taking $\mathcal U$ to be the moduli with positive excess yields
$$
   \sum_r\left(\pi_r(\mathcal V)-\frac{2bM}{\lambda r}\right)_+=o(M) . \tag{11}
$$
The sum is over all primes on the first side of the rectangle. Formula (11) permits a common-modulus selector in either coordinate. The next step allows variation of the partner set with the modulus.

## 7. Matching labels and adaptive partner intervals

Give the two sets of primes arbitrary labels $f(r)$ and $g(q)$ in a common finite set. Estimate (1) still holds with the additional restriction $f(r)=g(q)$ on both $A_d$ and $X$. Indeed assign independent uniform signs $\epsilon_j$ to the labels. The restriction is the expectation of $\epsilon_{f(r)}\epsilon_{g(q)}$. Apply (1) to each product of the signed coefficients and use the triangle inequality after averaging. The error is independent of the number of labels. For example, if the joint reciprocal sum of the matching pairs is $O(P^{-\eta})$ with fixed $\eta>0$, the number of corresponding prime-index incidences is $O(P^{1-c'})$ for some $c'>0$. Apply (1) at $d=1$ with a smooth majorant and sum the logarithmically many blocks, discarding prime indices dividing $N$ separately.

Order the possible partner primes in **any one common ordering**. For each first prime $r$ choose an arbitrary interval $I_r$ of that ordering, possibly empty. The restriction $q\in I_r$ in (1) costs only $O(\log P)$ in the error. To verify this for prefixes, let $g(q)$ denote the rank in $1,\ldots,n$ and $f(r)\in[0,n]$ the integer prefix length. Expand $\mathbf1_{[0,n]}(f(r)-g(q))$ by Fourier inversion on $\mathbb Z/(2n+1)\mathbb Z$. Each character separates into two factors of absolute value one. The normalized coefficients are $O(1/(1+|j|))$ for $|j|\le n$ by the geometric sum formula. Since $n\le P$, their absolute sum is $O(\log P)$. Subtract two prefixes **before** applying the upper sieve, so the original restricted counts remain nonnegative.

Consequently the same proof as (10), followed by independently choosing an interval attaining the maximum for each $r$, gives
$$
 \boxed{\quad
 \sum_r\max_{I\ \mathrm{interval}}
       \left(\pi_r(I)-\frac{2M}{\lambda r}\sum_{q\in I}\frac1q\right)_+
       =o(M).\quad}                                               \tag{12}
$$
One can order partners by their own observed deficits or by their other test values at this height. The ordering is common to all $r$ but the two endpoints can vary freely. The analogous assertion for one arbitrary label class per $r$ follows from the matching argument.
