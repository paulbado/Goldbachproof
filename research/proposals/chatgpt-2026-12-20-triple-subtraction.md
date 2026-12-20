# Exact triples and the cost of global subtraction

**Wall II · 20 December 2026 · limitation of the marked lower sieve**

## Why charging the unwanted multiplicities globally cannot isolate triples

Consider an attempted lower bound for actual log mass on exact triples, hence an upper bound for their deficit. Fix one or two marked primes with total exponent $a$ to base $P$ and write $m$ for the remaining cofactor. Let $w(t)\ge0$ be any bounded step weight on $1/2<t\le1$, let $z(t)>0$ be the rough cutoff on $m$, and let $z$ be its minimum on the active cells. The choices may depend on the marked exponents. This covers, in particular, the original profile $b_4$. The comparison below concerns the limiting main terms after factoring out the common reciprocal measure of the marks.

Give the lower linear sieve its full credit at a total level $d(t)\le1/2$ before inserting the marks. With $f_0,F_0$ the normalized sieve functions, its credit is
$$
 I=\int_{1/2}^1 \frac{w(t)}{z(t)} f_0\left(\frac{d(t)-a}{z(t)}\right)dt .
$$
If $I>0$, some active cell has $d(t)-a>2z(t)$, whence $y=(1-a)/z>4$. Write $H(y)=\sum_{j\ge1}H_j(y)$ using the rough count recurrence. There is an exact identity
$$
 H(y)=\tfrac12 y(F_0(y)+f_0(y))\qquad(y>1).
$$
Both sides equal one for $1<y\le2$. For $y>2$ their derivatives are the respective values at $y-1$ divided by $y-1$, by the delay equations. Since $f_0$ is nondecreasing and $f_0\le F_0$, the credit satisfies
$$
 I\le \frac{H(y)}{1-a}\int_{1/2}^1w(t)\,dt .
$$

A triple requires $j=2$ factors in $m$ after one mark, or $j=1$ after two. In either case $H_j(y)<H(y)/2$. Indeed $H_2(y)=\log(y-1)>1=H_1(y)$ at $y>4$. Also
$$
 H_3(y)=\int_2^{y-1}\frac{\log(v-1)}v\,dv
 >2\log\frac{y-1}{2}+\frac4{y-1}-2
$$
by $\log(v-1)\ge2(v-2)/v$. Hence $1+H_3(y)-H_2(y)>r-1-\log r\ge0$ for $r=4/(y-1)$.

Suppose the unwanted cofactors above $P^z$ are charged at a common global upper bound $C_w$ per unit of normalized count. To obtain a positive margin one needs
$$
 C_w\frac{H(y)-H_j(y)}{1-a}<I,
 \qquad\text{so necessarily}\qquad
 C_w<2\int_{1/2}^1 w(t)\,dt .
$$
This already rules out the usual charge $(K-1/2)\max w$ and even $\max w$. If $I=0$, there is no positive margin either.

The same obstruction holds if the cap is optimized using only the product bound and the mean log mass above $\sqrt P$. Here is a witness in the relaxed problem for every $5/3\le K\le2$. With probability measure $dt/t$ on $(1/2,K/2)$ take two exponents $t,K/(4t)$, and with probability measure $2dt/t$ on $(K/2,1)$ take a single exponent $t$. Use no exponent otherwise. The specified probability is $\log(4/K)<1$. The involution $t\mapsto K/(4t)$ preserves $dt/t$ on the first interval. The pair is distinct almost surely and its sum is at most $(1+K)/2<K$. The expected log mass is $1\le K-1/2$, whereas the expected weighted mass is $2\int w$. If equality of the mean log mass is required, use part of the unused probability for a single exponent in $(1,K)$, invisible to $w$. This is possible because
$$
 K-3/2<K(1-\log(4/K)),
$$
as $K\log(4/K)$ decreases on this interval and $(5/3)\log(12/5)<3/2$. Thus no cap derived solely from these relaxed constraints can give the required strict inequality.

The witness is the same for every index. Thus even optimizing the charge separately on each unwanted class gives no gain under just these constraints. Indeed replace $w$ for each unwanted cofactor $m$ by $w(t)\mathbf1_{P^-(m)>P^{z(t)}}$. Sum the expectations using the rough counts on each cell. With $y_t=(1-a)/z(t)$, the resulting cost is at least
$$
 \frac{2}{1-a}\int w(t)\left(H(y_t)-H_j(y_t)\right)\,dt>I
$$
when $I>0$. On every cell contributing to $I$ one has $y_t>4$, so the same strict half-mass inequality and the identity for $H$ apply separately there. On all other cells the cost is nonnegative. The comparison adds over arbitrary nonnegative combinations of such marked sums, even when a row is marked several ways, provided the same multiplicity conventions are used in the credits and charges.

The witness satisfies only the specified constraints. It does not provide an integer complement or realize simultaneous congruences. This obstruction does not apply to bounds using further arithmetic information on the unwanted classes.

### At the critical height one can also enforce the small-factor identities

At $K=5/3$ the same obstruction holds even with the small-factor factorial identities of [conditional marginals](chatgpt-2026-12-19-conditional-marginals.md) §2 and its pair multiplier bound 5. Use exactly that probability law on partitions of $5/3$ with the following replacement step heights, in order of increasing $K-h$ on the fifteen intervals of width $1/30$ above $1/2$,
$$
 (9734,6516,3982,1980,392,51,602,954,1189,1351,1466,1550,1612,1659,1694).
$$
Only the partition construction in §2 is used. The normalization and delay-equation argument there are valid for these positive heights and give the ordinary ordered factorial densities $\prod dx_i/x_i$ whenever $\sum x_i\le1/2$. The [directed checker](../../scripts/triple_mark_tilt_20261220.py) reuses the earlier enclosures for the Dickman function and the primitive, then recomputes the new normalizing integral, pair density and log intensity by the same rectangle bounds. It gives $A(s)<4.993$ for the multiplier of the unordered pair density and $m(t)>2.245$ almost everywhere on $(1/2,1)$. Thus the weighted mass exceeds $2\int w$ for every nonnegative step weight with positive integral. The law can be used on every unwanted class in the subtraction comparison. It makes no assertion about the distribution of index divisors against those complement classes.
