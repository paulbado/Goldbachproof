# A smaller tail in the lower bound for the full-range test

**Wall II · 20 December 2026 · analytic proposal for independent review**

[Directed calculation](../../scripts/profile_floor_20261220.py) · [Definitions and distribution inputs](chatgpt-2026-12-20-full-range-transfer.md) · [Extended level](chatgpt-2026-12-20-semiprime-floor.md) · [Marked pairs](chatgpt-2026-12-20-marked-pairs.md)

## 1. Bounds at a fixed height

Use the original fifteen-cell profiles $b_j$, the actual masses $X_j$, and the references $R_j$ of the full-range test. Here $D_j=R_j-X_j$ uses all $\sqrt P<q\le P$ and multiplicities $2$ through $j$. The fixed-cutoff deficit on the shorter interval is a separate quantity. Let $N=P^K$ be even with $5/3\le K\le 2$ and $M=P/\log P$.

Under the distribution estimates used below, for sufficiently large $P$ the following strict bounds hold uniformly up to the indicated height. No failure hypothesis is needed.

| Maximum $K$ | $X_4/R_4>$ | $D_4<$ | $X_5/R_5>$ | $D_5<$ | $X_6/R_6>$ | $D_6<$ |
|---|---|---|---|---|---|---|
| $5/3$ | .53706 | 1.14014 | .67815 | .85382 | .71602 | .76413 |
| $1.68$ | .52319 | 1.17429 | .66980 | .87596 | .70886 | .78341 |
| $1.80$ | .41429 | 1.44250 | .59286 | 1.08006 | .63905 | .97125 |
| $2$ | .20861 | 1.94907 | .43651 | 1.49484 | .49877 | 1.34874 |

These estimates leave a gap to the thresholds for excluding smoothness of every odd prime row.

## 2. A cut on the omitted multiplicities

In the lower bound only, replace $b_j(t)$ by $z(t)=\max(b_j(t),a)$ with $a=.079,.069,.064$ for $j=4,5,6$ respectively. This retains a subset of the desired incidences. For a height cap $k\ge K$ put
$$
 c=\min_{1/2<t\le k/2} z(t),\qquad T_j(x)=\sum_{m>j} H_m(1/x),
$$
using the rough counts of [residual band](chatgpt-2026-12-20-residual-band.md). Split the unwanted $\Omega(i)>j$ at $P^-(i)=P^c$.

* If $P^a<P^-(i)\le P^c$, any counted modulus has $t=\log_Pq>k/2$. Two distinct such moduli have product greater than $N$. This part costs at most one unit of log mass per index.
* For $P^-(i)>P^c$ the total normalized log mass over all $q>\sqrt P$ is at most $(K-1/2)T_j(c)+o(1)$. This uses the small-prime calculation of [full range](chatgpt-2026-12-20-full-range-transfer.md) §2 for each fixed product class. Each has all prime factors exceeding $P^{.064}$.

The combined cost is thus at most
$$
 T_j(a)+(k-3/2)T_j(c)+o(1).
$$
For instance $j=4$ and $k=5/3$ give $c=.086$. The same bound applies along $K=5/3+o(1)$ by first deleting a fixed small interval immediately above $5/6$ from the lower bound and then sending its width to zero.

## 3. Keeping the signed level on the last cells

Use $d=d(K,t)$ of the extended level in [semiprime floor](chatgpt-2026-12-20-semiprime-floor.md) §2, including below $2/3$. We claim that the actual log mass on all indices with $P^-(i)>P^{z(t)}$ is bounded below by
$$
 \int_{1/2}^1 \frac{f_0(d(K,t)/z(t))}{z(t)}\,dt-o(1).
$$
Here $f_0,F_0$ are the normalized linear sieve functions of the full-range calculation. For $d>3z$ its lower sieve applies directly. The checker verifies $d>2z$ everywhere. Where $d\le3z$, it also verifies $t\ge13/15$ and $r=d+t-1>z$. It suffices to check these implications at $K=2$ by monotonicity in $K$. On these last intervals the signed bounds in [two frequencies](chatgpt-2026-12-19-v-two-frequencies.md) (4) and [third derivative](chatgpt-2026-12-19-third-derivative.md) §§1 and 4 allow a first factor of exponent $r$ with unrestricted prime support. The other factor has exponent $1-t-\eta$ and allows primes through $P^{d/3}$. The squarefree mask is retained.

For $2z<d<3z$, first apply the lower sieve through exponent approaching $d/3$ from below. Subtract the indices whose least prime $p$ has exponent $u$ between that cutoff and $z$. Bound these marked indices from above by writing $i=pm$ and sifting $m$ only through exponent approaching $(d-u)/3$ from below. This exponent is smaller than $u$ for $u\ge d/3$. The upper sieve has level approaching $d-u$. To justify its remainder, divide $u$ into cells $(\alpha,\beta]$, shorten the first factor exponent by $\beta$ and reinsert $p$ into the first coefficient by convolution. This is possible since $r>z$. The coefficients remain divisor-bounded. Sift below both $\alpha$ and $(d-\beta)/3$ with a small fixed loss. Thus $p$ is coprime to every sieve divisor and the squarefree mask on the product is unchanged. This is the marked sieve argument of [adaptive residual](chatgpt-2026-12-20-adaptive-residual.md) applied on the unrestricted side. The main term acquires $1/p$, giving $du/u$ after summation.

Work first on compact pieces of the open ranges, using the local lower endpoint of the level and the available factor lengths with arbitrarily small losses, as in the full-range argument. Shrink the cells and losses after taking the limit in $P$. The result per unit $dt$ is at least
$$
 \frac3d f_0(3)-\int_{d/3}^{z}\frac{2}{d-u}\frac{du}{u}
 =\frac2d\log\frac{d-z}{z}=\frac1z f_0(d/z).
$$
The equalities use $3F_0(3)=2$ and $3f_0(3)=2\log 2$. Discard small neighborhoods of transitions and the terminal endpoint by positivity, then let their widths tend to zero. Uniformity follows by passing to convergent subsequences of heights as in [combined levels](chatgpt-2026-12-19-combined-levels.md) §2.

Finally the prime indices cost at most $K-1/2+o(1)$ by the full-range calculation. Since $d$ is nonincreasing in $K$ and $f_0$ nondecreasing, we obtain
$$
 X_j\ge \int_{1/2}^1\frac{f_0(d(k,t)/z(t))}{z(t)}\,dt
 -(k-1/2)-T_j(a)-(k-3/2)T_j(c)-o(1).
$$
The checker uses the existing lower enclosure of $f_0$ on affine cells and upper enclosures of the two tails and $R_j$. It certifies the numerical comparisons with strict slack. The analytic inputs remain subject to review.

## 4. How much of the former gap remains?

At $K=5/3$ apply the same extended level in the upper comparison, with the original cutoff throughout. Under the all-smooth hypothesis, $W_1=o(1)$, so
$$
 X_j \le \int_{1/2}^1 F_0(d/b_j(t))\,\frac{dt}{b_j(t)} - K+\tfrac12+o(1).
$$
For the original four-factor test this gives $X_4/R_4<.81619$ and $D_4>.45267$ at failure. For the original six-factor test we get $X_6/R_6<.78359$ and $D_6>.58230$ at failure. Combining with §1 leaves less than $6.757$ percentage points between the two bounds on the six-factor ratio. The previously rounded bounds were $.7121$ and $.787$.

Here is a separate comparison with **a different set of indices**. Keep all six multiplicities from one through six when bounding the total rough mass, and use a single cutoff $b=.055$. Use primes only in the prime term and count multiplicities two through six in $X,R,D$. For this cutoff, $3b<1/6$ and the direct lower sieve applies throughout. The rough count mesh is $1/36000$ through multiplicity 18 since $19b>1$. The lower-prime log argument applies to these fixed product classes by [deficit upper](chatgpt-2026-12-19-deficit-upper.md) §3, which already allows factors above $P^{.05}$. The comparisons are
$$
 \int_{1/2}^1 f_0(d/b)\,\frac{dt}{b} -(K-1/2)(1+T_6(b))-o(1)
 \ \le X-W_1\le\
 \int_{1/2}^1 F_0(d/b)\,\frac{dt}{b} -K+1/2+o(1).
$$
The lower inequality keeps $W_1$ when subtracting the prime term. At $K=5/3$ the checker gives $4.58601<R<4.58615$ and
$$
 .84835<\frac{X-W_1}{R}<.85961,\qquad
 .64387<D+W_1<.69548 .
$$
Before rounding the endpoints the ratio interval has width less than $.01125$. In particular $X\ge .86R$ would suffice. This would require an independent arithmetic estimate. A narrow interval for $X-W_1$ alone is consistent with $W_1=0$. The two six-factor references and the respective deficits cannot be interchanged.

