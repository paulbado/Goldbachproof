# A pointwise improvement from the two least prime factors

- **Date** 2026-12-20
- **Status** Proposed analytic deduction for review, conditional on the distribution inputs of [combined levels](chatgpt-2026-12-19-combined-levels.md).
- **Check** [Integer and rational calculation](../../scripts/least_two_20261220.py)

Let $N=P^K$ be even, $5/3\le K\le2$, $M=P/\log P$ and $t_x=\log_P x$. Write $A_j$ for the count of squarefree indices $1<i\le P$ coprime to $N$, having exactly $j$ prime factors, all above $P^{.10}$, with $P^+(N-i)>P$. The following improvements hold at a prescribed height for all sufficiently large $P$:
$$
 A_1+A_2>.3436M,\qquad A_1=0\ \Longrightarrow\ A_2>.3448M.
$$
The second implication permits a zero prime count. The estimate for the deficit on indices with two through six factors is still open.

## 1. A deduction from the medium-prime cost

For $K\ge1.68$ the last 960 cells of the existing checker already give $A_1+A_2>.3528M$. For the rest put $z=41/400$ and use indices as above with least factor above $P^z$. Let $W$ denote the sum of $t_q/M$ on these witnesses of either type, with $q=P^+(N-i)$. By the calculation of combined levels §3 with this fixed cutoff, before the last division by $K$,
$$
 W\ge .3402555K-o(1).
$$
Here the new checker uses the same upper costs and the same lower estimate for $1+\log((1-z)/z)$ as in that calculation, on its first 40 cells. The cost bounds work for this $z$ since the sieve argument is at most $1/(2z)<5$ and the sifting exponent can be capped at one third of the available level.

The cost for $\sqrt P<q\le P$ in this calculation is an upper bound on **all** $P^z$-rough indices $i\le P$ with $q\mid N-i$. It includes every index with at least three prime factors. We can deduct a positive quantity by counting a subset of these last indices from below.

Write $i=prm$ with $p<r$ prime, $m>1$, $P^-(m)>r$, and put $t=t_q,u=t_p,v=t_r,h=1-t-u-v$. Use the open region
$$
 t>1/2,\qquad z<u<v,\qquad h>2v.
$$
Then $t<.59$, $v<.133$, $r<q$, and $p,r$ are uniquely determined by $i$. For a fixed $p,r,q$ the variable $m$ lies in one residue class modulo $q$. On imposing $e\mid m$ with prime divisors of $e$ below $r$, the count is $P/(prqe)+O(1)$ by the Chinese remainder theorem. The linear lower sieve therefore applies at level $P^{h-\epsilon}$, for fixed small $\epsilon>0$, on compact subsets of the region. The remainders summed up to that level are smaller than $P/(prq)$ by a power. One may use the cutoff just above $r$ to exclude $r$ itself. Excluding $m=1$ costs $O(1)$ per triple. The limiting sieve argument $h/v$ lies between 2 and 3, so the lower main term is
$$
 \frac{M}{prq}\frac{2}{h}\log\left(\frac{h-v}{v}\right)
$$
as the sieve tolerance and level loss tend to zero after $P$ tends to infinity. This is the normalization of the lower function in [deficit upper](chatgpt-2026-12-19-deficit-upper.md) §2. Weight by $t_q$, sum by Mertens and exhaust the region by compact subsets. The resulting deduction from the normalized upper cost is at least
$$
 R=\iiint \frac{2\log((h-v)/v)}{huv}\,dt\,du\,dv.
$$

Put $a=t-1/2$, $b=u-z$, $c=v-u$, $w=1/2-4z$ and $H=w-a-4b-3c=h-2v$. This gives the simplex $a,b,c,H>0$. Since $\log x\ge2(x-1)/(x+1)$ for $x\ge1$, the integrand is at least $4H/(h^2uv)$. On this simplex $\int H=w^4/288$. Under the probability density proportional to $H$ the means of $a,b,c$ are $w/5,w/20,w/15$. Consequently the means of $h,u,v$ are $131/500,107/1000,113/1000$. The function $(h^2uv)^{-1}$ is log-convex. Jensen's inequality gives
$$
 R\ge R_0=\frac{455625}{414987302},\qquad
 W\ge .3402555K+R_0-o(1).
$$

## 2. Conversion to counts

Let $x$ be the normalized count of the witnesses defining $W$, and $m_0=1+\log(359/41)$. If $A_1=0$, take $m_0=\log(359/41)$. For each of these witnesses put $d_i=(N-i)/q$. By [small parts](chatgpt-2026-12-19-cofactor-cdf.md) §§1–2 for primes and the extension in [semiprime witness mass](chatgpt-2026-12-19-semiprime-witness-mass.md) §4 for semiprimes,
$$
 \frac1M\#\{i:t_{d_i}\le s\}\le-2m_0\log(1-2s)+o(1)
 \qquad(0\le s\le .04).
$$
Indeed $d_i$ in this range is the entire part supported on primes through $\sqrt P$. The semiprime proof works unchanged with $P^{.10}$ replaced by $P^z$ since both factor lengths are still at least $P^{.10}$ and their count constant is now $\log(359/41)$.

Use $t_q\le K-t_{d_i}$, integrate this bound on the cumulative count through $s=\alpha$ and obtain
$$
 W\le (K-\alpha)x+
 2m_0\big[\alpha+(1/2-\alpha)\log(1-2\alpha)\big]+o(1).
$$
Choose $\alpha=.026$ generally and $\alpha=.037$ if $A_1=0$. In the comparison with the two claimed thresholds the worst endpoint is $K=1.68$, since both thresholds exceed $.3402555$. The checker uses an upper bound for each logarithm by the odd series for twice the inverse hyperbolic tangent. The two lower bounds on $x$ exceed $.3436$ and $.3448$, respectively. This proves the claims by inclusion of the indices selected at $z$ in the original ones.

## 3. Using the Dirichlet GRH input for actual witnesses

Keep $5/3\le K\le 1.68$, $z=41/400$, $x$ and $W$ as above. Use [Dirichlet GRH and the mass of the entire weighted prime-pair sequence, §6](chatgpt-2026-12-20-grh-full-pairs.md) in addition to the level inputs in §1. Here $z>(1-K/2)/2$. If $t_{d_i}\le sK$ then $t_q\ge K(1-s)-o(1)$. Enlarging to all $P^z$-rough indices coprime to $N$ gives
$$
 \frac1M\#\{i:t_{d_i}\le sK\}\le\frac4{2-K}\log\frac1{1-s}+o(1)
 \quad(0\le s\le .027).
$$
For the lower endpoint of the prime interval use a vanishing enlargement to include equality. The bound is uniform and $K(1-.027)>1$. Integrating the cost of $(a-t_{d_i}/K)_+$ up to $a=.027$ gives
$$
 .3402555+\frac{R_0}{K}\le \frac WK+o(1)
 \le (1-a)x+\frac4{2-K}\big(a+(1-a)\log(1-a)\big)+o(1).
$$
The least favorable endpoint on this interval is $K=1.68$. There the resulting lower bound on $x$ rounds down to $.34564358$. For $K\ge1.68$ retain the independent $.3528$ bound in §1. Consequently with the stated inputs,
$$
            \boxed{A_1+A_2>.3456M\quad(5/3\le K\le 2).}
$$
This estimates the two classes together. Even with the GRH input there is no positive lower bound on $A_1$ alone in this calculation.
