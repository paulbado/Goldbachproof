# A signed budget for the small factors and an upper sieve on smooth rows

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II
- **Status** Pointwise bounds for independent review. The required exclusion is open.
- **Checks** [Rational polynomial and convolution bounds](../../scripts/smooth_budget_20261219.py)
- **Inputs** [Consecutive gaps](chatgpt-2026-12-19-adjacent-gaps.md), [window unions](chatgpt-2026-12-19-window-union.md), [cofactor selection](chatgpt-2026-12-19-cofactor-selection.md), [small parts](chatgpt-2026-12-19-cofactor-cdf.md), Bombieri–Vinogradov, Mertens, Brun–Titchmarsh, the hybrid large sieve and the logarithmic-conductor prime supremum from [prime fourth moment](chatgpt-2026-12-19-prime-fourth.md) §1.

For every sufficiently large $P$, every even $N=P^K$ with $5/3\le K\le1.68$ and the full lists of the consecutive test, the proposed estimates are
$$
 \boxed{\quad S=\frac1M\sum_d v_d B_d<.431660,\qquad
            G_8(I)<.431027,\qquad G_{36}(I)<.431521 .\quad}            \tag{1}
$$
There is no restricted-support assumption. A polynomial in the small factors can be negative on some $\sqrt P$-smooth rows. We pay specifically for this negative part using a sieve on products of primes. The smaller bound targeted by the consecutive test is still open.

## 1. The row polynomial

Write $L=\log P$, $M=P/L$, $t_p=\log_P p$ and $n=N-i$ for an odd prime index $i\le P$. Put
$$
 X=\sum_{p\le\sqrt P}v_p(n)t_p,\qquad
 Z=\sum_{p\le P^{1/4}}v_p(n)t_p,\qquad J=\#\{p\mid n:1/4<t_p\le1/2\}.
$$
Use the polynomial
$$
 Q(z,x,j)=\frac{74561-115584 z+69830 z^2-7809 x-9518 j}{100000}.
$$
Let $s_i$ be the contribution to $MS$ from index $i$, with zero assigned off the lists. A listed index occurs once and $s_i=K-.954-X\le .726-X$. We have
$$
            s_i\le Q(Z,X,J)+\mathbf1_{P^+(n)\le\sqrt P}
                                (-Q(Z,K,J))_+.                         \tag{2}
$$
Indeed $X\ge Z+J/4$. Subtract $.726-X$ from the polynomial and use this lower bound on $X$. The resulting coefficient of $J$ is positive and the remaining quadratic in $Z$ has negative discriminant and positive leading term. On rows having at least one prime above $\sqrt P$, we have $X\le1.18$, $J\le4$ and $Z\le1.18-J/4$. For each such $J$ the minimum of $Q(z,1.18,J)$ on that interval is positive, by taking the smaller of the right endpoint and the vertex. On smooth rows use $X\le K$. The checker verifies these inequalities. It also checks that the correction in (2) vanishes for $J\le1$, or for $J=5$ and $Z\le.063$.

The limiting means of $X,Z,Z^2,J$ in units $M$ are $1/2,1/4,3/32,\log 2$. For distinct prime divisors this is the calculation of §3 of consecutive gaps, adding the unweighted count on $(1/4,1/2]$. Trim at both upper endpoints by a fixed small amount, use Bombieri–Vinogradov for individual primes and products of two distinct primes in the smaller range, then restore the strips by Brun–Titchmarsh and bounded log mass. For higher powers through $P^{.6}$ Brun–Titchmarsh gives a cost $O(1/L)$ by $\sum_{p,j\ge2}(\log p)/\varphi(p^j)<\infty$, with $p$ prime and $j\ge2$. Larger powers affect $O(\sqrt P(1+P^{.4}))$ rows by taking the least such power of each base. Indices dividing $N$ cost $o(M)$ and primes of $N$ have negligible harmonic log mass after normalization. Thus the mean of $Q$ is less than $.41709688$ for large $P$.

## 2. Upper bound for the smooth correction

Write $\tau=K-1$, $\lambda=1-K/2$, $W_j(z,K)=(-Q(z,K,j))_+$. Let $r(y)$ be the Dickman function, equal to one on $[0,1]$, zero on negative arguments, and satisfying $y r'(y)=-r(y-1)$ for $y>1$. We show that the normalized correction in (2) is at most
$$
 \frac{2}{\lambda}\sum_{j=2}^{6}\frac1{j!}
 \int_{(1/4,1/2]^j}
 W_j(z,K) r(4z)\prod_{l=1}^j\frac{dt_l}{t_l}+o(1),
 \qquad z=K-\sum_{l=1}^j t_l .                                    \tag{3}
$$
The integrand is taken to be zero for $z<0$. There are at most six primes in this range. The factor $2/\lambda$ comes from sifting $i$, with the full cost of the small conductors included below.

### A. Obtaining two groups

Fix $0<\eta<.001$, then $0<\delta<\eta/10$. On smooth rows discard any prime with exponent in $(.5-\eta,.5]$ by discarding its entire row, at cost $O(\eta)M+o(M)$ by Brun–Titchmarsh. Rows with a repeated prime above $P^\delta$ cost $o(M)$ by $\sum_{P^\delta<p\le\sqrt P}(1+P/p^2)=o(M)$. Factor the remaining rows as
$$
             n=b\prod_{l=1}^m p_l,\qquad P^+(b)\le P^\delta,
                \quad \delta<t_{p_l}\le .5-\eta .
$$
Allow $b=1$. We may suppose $\log_P b\le.001$, since the mean of $\log_P b$ over all prime rows is $\delta+o(1)$ by §1. Also require at least one listed prime factor to have exponent in $(\delta,\eta/4)$. Over all prime rows the mean count in this interval tends to $D_0=\log(\eta/(4\delta))$ and its variance to $D_0$, by Bombieri–Vinogradov for single primes and distinct pairs. Thus the two further deletions together cost $O(1000\delta+1/D_0)M+o(M)$. Here and below the cost of discarded rows is bounded by their count times an absolute constant. We take $P\to\infty$ at fixed parameters, then $\delta\downarrow0$ and finally $\eta\downarrow0$.

On every remaining row of positive correction there is a subset of the $m$ exponents with sum in
$$
                          (\tau+\eta,1-\eta).                       \tag{4}
$$
To prove this, call factors above exponent $.31$ large for this paragraph and put $s$ equal to the sum of the other displayed exponents, excluding $b$. If $s>\tau+\eta$, successively adding these smaller exponents crosses the lower endpoint while staying below $1-\eta$. Otherwise at least two large factors are needed since $\log_P n=K+o(1)$ and $\log_P b\le.001$. Every pair of large factors has sum at most $1-2\eta$. If a pair together with $s$ exceeds $\tau+\eta$, start with that pair and again add smaller exponents until the lower endpoint is crossed. If no pair works, $s<\tau+\eta-.62\le.061$ and each large factor has exponent below $\tau+\eta-.31\le.371$. Four or fewer cannot reach $\log_P n$ and six exceed $K$. Hence there are exactly five and $J=5$, $Z\le.062$, where the correction vanishes. This proves (4).

### B. Sifting on the resulting boxes

Separate the $j$ factors with $1/4<t_p\le1/2$ from the $m-j$ with $\delta<t_p\le1/4$. Count all orders within each set, dividing by $j!(m-j)!$. For fixed $\delta$ the number $m$ is bounded. Partition the exponents into sufficiently small rectangles and use smooth dyadic partitions for each prime. On each rectangle meeting the retained configurations choose a grouping as in (4) from a representative point and choose a factor $f$ of exponent in $(\delta,\eta/4)$. With a sufficiently fine mesh the first group has exponent between $\tau+3\eta/4$ and $1-3\eta/4$ and $f$ has exponent below $\eta/3$ throughout, allowing arbitrarily small enlargements for the dyads. The complementary group includes $b$. Since $n=N+O(P)$, both groups have length exceeding $P^\tau$ by a fixed power, even after deleting $f$ from its group. Take the supremum of $W_j$ on the corresponding range of $K-\sum_{l\le j} t_l$, numbering the higher factors first. The difference of this argument from $Z$ is $o(1)$ on retained rows. We may now drop all other restrictions on the prime variables for an upper bound, allowing repetitions inside these boxes.

Here is the distribution argument to justify using the common square of [cofactor selection](chatgpt-2026-12-19-cofactor-selection.md) §5. The cofactor coefficients are the indicator of $P^\delta$-smooth $b$ with $\log_P b\le.001$ and $(b,N)=1$. On a dyad of relevant lengths the product of all lengths is comparable to $N$. Use the same smooth window, character expansion and normalized polynomials as in §2 there, with one polynomial per factor. For any fixed $\theta<\lambda$, the desired analogue of (3) there has principal term for modulus $d$ coprime to $N$
$$
 \frac1{\varphi(d)}
 \sum_{(b,d)=1}\alpha_b
 \int w\left(\frac{N-b\prod p_l}{P}\right)
           \prod_l U_l(p_l/P_l)\frac{dp_l}{\log p_l},             \tag{5}
$$
where $P_l$ are the dyadic lengths and $U_l$ the smooth weights. In (5) the $p_l$ are real integration variables. For conductors $h\asymp H$ above $L^{C_0}$ use Cauchy and the hybrid large sieve on the two groups of lengths $Y_1,Y_2$. Their product coefficients have bounded multiplicity for fixed $\delta$, since each displayed prime exceeds a fixed power of $P$ and the remaining integer $b$ is determined. At integration height $T=P^\tau P^\xi$ this bounds the normalized error integral divided by $H$ by a logarithmic power times
$$
        H^{-1}+\sqrt{T/Y_1}+\sqrt{T/Y_2}+HT/\sqrt N .
$$
Use $\xi>0$ sufficiently small in terms of the fixed margins and then $C_0$ sufficiently large. For $H\le L^{C_0}$ and outside the central principal range $|t|\le L$, first take out the polynomial of $f$ in supremum norm. This saves arbitrary logarithms by the smoothed explicit formula in §1 of prime fourth moment. In that argument $P_l\ge P^{\delta/2}$ suffices, since the zero-free saving $L^{-E/2}$ there can be replaced by $L^{-E\delta/2}$ for arbitrary fixed $E$. Cauchy and the same hybrid large sieve on the remaining groups cost at most powers of $L$ since both remaining lengths still exceed $T$ by a fixed power. In the central principal range replace every prime sum by its continuous integral by the prime number theorem and partial summation, keeping $b$ discrete. Primes dividing $dN$ that must be removed cost a power saving at fixed $\delta$. Smooth decay extends the principal integrals to the whole line and gives (5). Summing over the complementary divisor of the modulus and dyads costs only logarithmic factors, as in cofactor selection. This gives arbitrary logarithmic savings on the summed absolute errors up to $P^\theta$.

For the square coefficients the elementary estimate $O_\delta(L^{O(1)}P/d)$ holds for the count and (5) by bounded multiplicity and integration in one variable respectively. This absorbs divisor weights as in §5 there. Rows with index dividing $N$ or below $P^{\theta/2}$ have negligible count. The square uses the density $\mathbf1_{(b,d)=1}/\varphi(d)$ in (5) and therefore costs at most $(2/\theta+o(1))\mathfrak S(Nb)/L$ per continuous term. Eliminate one prime variable using the window, and write the others in exponent coordinates. In units $M$ the resulting measure, as the window integral decreases to one and $\theta\uparrow\lambda$, is bounded above by
$$
 \frac2\lambda\frac{\mathfrak S(Nb)}{bL}
        \frac1{t_m}\prod_{l<m}\frac{dt_l}{t_l},\qquad
 t_m=K-\log_P b-\sum_{l<m}t_l .                                   \tag{6}
$$
This is the change of variables of §5 there with $m$ prime variables. Fixed cutoff boundaries can be enlarged before taking limits and then shrunk. At fixed $\delta$ all relevant prime exponents are bounded away from zero. The limiting measure for $b$ below has a bounded density, so boundary strips have vanishing total mass. Along converging subsequences of $K$ the margins in (4) persist after halving them, proving uniformity.

### C. The harmonic law for the remaining small part

Under the measure $\mathfrak S(Nb)/(bL)$ on $(b,N)=1$, restricting to $P^+(b)\le P^\delta$ gives limiting density $r(x/\delta)\,dx$ for $x=\log_P b$ on bounded intervals. Indeed use inclusion-exclusion on primes above $P^\delta$ in (4) of the small-part note. On any fixed exponent interval this requires only finitely many terms. For a product $a$ of the chosen distinct primes, the substitution $b=ae$ multiplies the singular factor at $e$ by $1+O_\delta(P^{-\delta})$. The omitted primes dividing $N$ have negligible reciprocal mass. Mertens and (4) of that note therefore give the density
$$
 r_\delta(x)=\sum_{l\ge0}\frac{(-1)^l}{l!}
    \int_{t_i>\delta,\ \sum t_i\le x}\prod_{i=1}^l\frac{dt_i}{t_i}.
$$
The harmonic estimate there applies up to $P^K$ by the identical inclusion-exclusion proof, or by using $P^2$ as its scale. The density is nonnegative, equals one through $\delta$, and satisfies $x r_\delta'(x)=-r_\delta(x-\delta)$ for $x>\delta$ by differentiating the boundary integral and writing $x=\sum t_i$ there. Thus $r_\delta(x)=r(x/\delta)$.

Insert this law into (6) and exchange $x$ for $t_m$. The bounding measure is now nonnegative. Enlarge to all shapes and all $x\ge0$ by dropping the grouping, marked-prime, endpoint and small-cofactor restrictions in the integral. For fixed higher exponents with residual $z=K-\sum_{l\le j}t_l$, summing over the remaining factors gives exactly
$$
 \sum_{l\ge0}\frac1{l!}
     \int_{\delta<t_i\le1/4}
         r_\delta(z-\sum t_i)\prod_{i=1}^l\frac{dt_i}{t_i}
       = r(4z).
$$
This follows by inserting the finite inclusion-exclusion sum. Every variable in $(\delta,1/4]$ cancels by the binomial theorem, leaving exclusions above $1/4$. The enlargement is only in the resulting integral. No sieve estimate is needed outside the boxes proved in §B. Restoring the discarded rows by the iterated limits in §A proves (3).

## 3. Numerical check

The checker uses $n=6000$ and cells $[l/n,(l+1)/n]$ with harmonic mass at most $1/l$. Integer convolution bounds the product masses grouped by the sum of the lower endpoints. If this sum is $m/n$ on a $j$-fold cell and $k/n\le K\le(k+2)/n$, use the interval
$$
              \max(0,k-m-j)/n\le z\le(k+2-m)/n
$$
or discard an empty interval. Use the lower endpoint for the nonincreasing $r(4z)$ and maximize the quadratic for $W_j$ at the upper $K$ on this interval. The level denominator is smallest at the upper $K$. For $u>1$ use $u r(u)=\int_{u-1}^u r(t)\,dt$, obtained by differentiation and the value at one. The checker uses the left sum on mesh $4/n$ with upward rounding in units of $10^{-14}$. It bounds the expression (3) by less than $.01456271$ and the base polynomial by less than $.41709688$. Finally apply (1) and (2) of window unions with the weighted second moment bound $294$. This proves (1).
