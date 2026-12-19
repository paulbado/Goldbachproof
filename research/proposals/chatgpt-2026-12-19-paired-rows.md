# An excess on deficient rows that have a second large prime factor

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main, following 544553b6e4b91eef35ebef769bff9a6e9c1f16fe on the review branch
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** New necessary condition for independent review. The contradiction at a prescribed height remains open.
- **Assumptions** The elementary dispersion argument and the terminal-block input described in [the collision note](chatgpt-2026-12-19-collisions.md), §§2–3. No signed dispersion, distribution hypothesis for pairs or assumption on a first failure.
- **Dependencies** [Many deficits](chatgpt-2026-12-19-many-deficits.md) for the removal of nondeficient rows and prime powers, [rational checker](../../scripts/collective_20261219.py) for constants.

## Statement

Assume $P^{5/3}\le N\le P^2$, $N$ even, and every $N-\ell$ for an odd prime index $\ell\le P$ has all its prime divisors at most $P$. This includes [BadFamily](../../Goldbach/WilliamsonMurII.lean). Let $K=\log_P N$, $L=\log P$, $t_q=\log_P q$ and let $D$ be the deficient indices. Each prime power dividing a deficient row divides at least one other row. All letters $q,r$ indexing factors below are primes.

For a subfamily $C\subset D$ write $m_C(q)=\#\{\ell\in C:q\mid N-\ell\}$. Put
$$
 s=0.500001,\qquad b=0.999998,\qquad \gamma=0.00002,\qquad \alpha=10^{-6}.
$$
For all sufficiently large $P$ there must be a **single set** $C$ of more than $0.136P/L$ deficient indices satisfying all the following conditions.

1. Each row $N-\ell$ in $C$ contains two or three distinct primes $q>\sqrt P$. All such primes belong to $(P^s,P^b]$. Every prime power on the row is at most $P^b$.
2. Let $V$ be the set of large primes occurring on these rows. We have
$$
\begin{aligned}
 m_C(q)&\ge\gamma P/(qL) &&(q\in V),\\
 \frac1L\sum_{q\in E}\frac{\log q}{q}&\ge0.000004,
 & E&=\{q\in V:m_C(q)\ge1.001\,P/(qL)\}.
\end{aligned} \tag{1}
$$
3. Every positive divisor $d\le P^b$ of a row in $C$ divides at least $\alpha P/(dL^2)$ rows in $C$. This includes each full prime power on any row.
4. For **every** pair $q<r$ of large primes on any such row, set $d=(N-\ell)/(qr)$. At least $\alpha P/(dL^2)$ distinct rows in $C$ admit a representation $N-i=dq'r'$ with $\sqrt P<q'<r'$ prime and this very same $d$.

Each count in (1) counts an index just once even for triples. Every $q\in V$ has at least $m_C(q)$ distinct partners. A repeated partner on two rows would give a nonzero difference of magnitude less than $P$ divisible by $qr>P$. Each partner in turn participates on at least $\gamma P^{0.000002}/L$ distinct rows in $C$. In particular $E$ has at least $0.000004P^s$ vertices. The reference level $P/(qL)$ is for **all** prime indices in the class $N\bmod q$. The excess in (1) must already be reached by rows in the smaller family.

## 1. A row inequality that counts distinct rows

Set $a=0.94$. Take $z=0.615$ for $5/3\le K\le1.71$ and $z=0.75$ for $1.71<K\le2$. Define
$$
 f_K(t)=\min(t,a)-\frac a2+\frac{a(z-t)_+}{2(3z-K)},\qquad 1/2\le t\le1 .
$$
Here $3z>K$ and $0\le f_K\le1/2$, as follows by checking the breakpoints at the maximum $K$ in each range for the upper bound. Let $V_0$ consist of all primes between $\sqrt P$ (excluded) and $P$ (included). For a single row write $A$ for its set of distinct divisors in $V_0$. Since $N\le P^2$, $|A|\le3$. We have
$$
 \sum_{q\in A} t_q\le
 a+\sum_{q\in A}(t_q-a)_+
 +\mathbf1_{|A|\ge2}\sum_{q\in A}f_K(t_q). \tag{2}
$$
After truncation at $a$ the statement is immediate for zero or one prime. For two primes the two subtractions of $a/2$ use exactly the allowance $a$. For three primes the additional cost $a/2$ is paid because
$$
 \sum_{q\in A}(z-t_q)_+\ge3z-\sum_{q\in A}t_q\ge3z-K .
$$
Thus the correction uses the total size of a triple without having to count that row twice at a vertex.

## 2. Integrated gain

Let $C_0$ be all deficient indices with at least two distinct large prime divisors. For $C\subset C_0$ put
$$
 W(C)=\frac L P\sum_{q\in V_0}f_K(t_q)m_C(q).
$$
The log mass divided by $P$ on distinct primes above $\sqrt P$ over deficient indices is at least $K-1/2-o(1)$. Indeed small primes cost at most $1/2+o(1)$ by Bombieri–Vinogradov and Brun–Titchmarsh. Extra powers and nondeficient rows cost $o(1)$ by the many-deficits argument. Sum (2), using $|D|\le(1+o(1))P/L$. With $n_N(q)$ counting all prime indices in the class, we obtain
$$
 W(C_0)\ge K-\tfrac12-a-\frac1P\sum_{P^a<q\le P}
 \left(1-\frac{a}{t_q}\right)(\log q)n_N(q)-o(1).
$$
Use (6a) of the collision note. For $a\le t\le1$, $5/3\le K\le2$,
$$
 \frac{16}{5-K-2t}\le12-16(1-t)+16(K-5/3).
$$
At $K=5/3$ the difference of $12$ and the left side is $18(1-t)/(1+1.5(1-t))\ge16(1-t)$. The derivative in $K$ is at most $16$. Also $1-a/t\ge t-a$ and $\int_a^1(1-t)(t-a)\,dt=(1-a)^3/6$. Consequently
$$
\begin{aligned}
 W(C_0)&\ge T(K)-o(1),\\
 T(K)&=K-\tfrac12-a-[12+16(K-5/3)](1-a-a\log(1/a))
             +16(1-a)^3/6.
\end{aligned} \tag{3}
$$
The integral for the reference profile $P/(qL)$ is
$$
 \begin{aligned}
 I(K)&=\int_{1/2}^1 f_K(t)\frac{dt}{t}\\
 &=a-\tfrac12-\frac a2\log(2a)+\frac a2\log(1/a)
 +\frac a2\,\frac{z\log(2z)-z+1/2}{3z-K}.
 \end{aligned}
$$
On each of the two ranges the difference $T(K)-\kappa I(K)$ is concave for $\kappa>0$, so the minimum is at an endpoint. At $5/3$ the checker gives $T\ge0.2051972206$ and $I\le0.2048366710$. For the full band, checking both one-sided choices at $1.71$ gives
$$
 T(K)-I(K)>0.000360,\qquad T(K)-1.001 I(K)>0.000155. \tag{4}
$$
The rational checker uses $y=(x-1)/(x+1)$ for $1\le x\le2$. The log series through $2y^{21}/21$ has positive remainder at most $2y^{23}/(23(1-y^2))$. Only rational comparisons are used in assertions.

## 3. Removing whole rows while retaining the excess

A deleted row decreases $W$ by at most $(3/2)L/P$. First discard the following rows from $C_0$.

- Rows with a prime above $P^b$. By (6a) the number removed divided by $P/L$ is at most $16(1-b)/b+o(1)$ since $g_K\le16$ there.
- Rows with a prime in $(\sqrt P,P^s]$. By Brun–Titchmarsh and Mertens the corresponding proportion is at most $\int_{1/2}^s 2\,dt/(t(1-t))+o(1)\le8.1(s-1/2)+o(1)$. The primes dividing $N$ contribute at most one row each.
- Rows with a prime power $p^j>P^b$, $j\ge2$. For $p\le P^{b/2}$ count occurrences of the least such power. This costs at most $P^{b/2}(1+P^{1-b})=o(P/L)$ rows. For $p>P^{b/2}$ count occurrences of $p^2$ among the bases that occur. There are $o(P/L)$ occurring bases in all by the many-deficits note, and $\sum_{p>P^{b/2}}P/p^2\ll P^{1-b/2}=o(P/L)$.

Now repeat the following operations on the current row set $C$ until none applies. Always require a positive count before deleting.

1. For any large prime $q$ with $m_C(q)<\gamma P/(qL)$ remove all rows containing $q$.
2. For any $1\le d\le P^b$ dividing fewer than $\alpha P/(dL^2)$ rows remove all those rows.
3. For any $1\le d\le P^b$ occurring as the complement of a large pair on fewer than $\alpha P/(dL^2)$ rows remove those rows. Here this means $N-i=dq'r'$ with distinct large primes $q',r'$. The same $d$ determines the pair on a given row. All such cofactors are at most $P^{K-2s}\le P^b$.

Each prime or integer can incur the cost of each corresponding operation at most once because rows only disappear. By Mertens the first operation deletes at most $(\gamma\log 2+o(1))P/L$ rows in total. Each of the other two costs at most $(\alpha+o(1))P/L$ by the harmonic sum up to $P^b$. Consequently
$$
 W(C_0)-W(C)\le \frac32\left(\frac{16(1-b)}b+8.1(s-1/2)
                     +\gamma\log2+2\alpha\right)+o(1)<0.000085+o(1).
$$
In particular $W(C)\ge T(K)-0.000085-o(1)>0.204$ since $T$ increases on the full interval. Hence $|C|>0.136P/L$.

Mertens gives $\sum_{q\in V_0}f_K(t_q)/q=I(K)+o(1)$ uniformly since these piecewise linear functions have uniformly bounded slopes. From (3)–(4) and the joint rational comparison in the checker,
$$
 \frac LP\sum_{q\in V} f_K(t_q)
 \left(m_C(q)-\frac{1.001P}{qL}\right)_+>0.000070 . \tag{5}
$$
On $E$ use $m_C(q)\le n_N(q)$ and $f_K(t_q)\le1/2\le t_q$. Section 3 of the collision note gives the selected-prime bound
$$
 \frac1P\sum_{q\in E}(\log q)n_N(q)\le
 \frac{16}{L}\sum_{q\in E}\frac{\log q}{q}+o(1)
$$
with fixed terminal cutoff $b<1$. The left side of (5) is at most the left side of this last inequality. This proves (1).

## 4. Many disjoint pairs for each cofactor

Fix a $d$ in condition 4. Use the unordered prime pairs as edges at this fixed $d$, with the corresponding indices as labels. There are at least $\alpha P/(dL^2)$ edges. At a given vertex $q$ the indices are in a single class modulo $dq$, so the maximum degree is at most $1+P/(d\sqrt P)$. A greedy matching deletes at most twice that many edges at each step. Thus at least
$$
              \frac{\alpha}{4L^2}\min(P/d,\sqrt P)
$$
pairs can be chosen with all their prime factors distinct across the chosen pairs. In particular at $K=5/3$ this is at least $P^{1/3}/(4\cdot10^6 L^2)$ for **each** occurring cofactor, since $d\le P^{K-2s}$. The pairs satisfy $N-P\le d q'r'<N$, with $N-d q'r'$ prime. For $d\ge\sqrt P/2$ all the pairs at that $d$ are already disjoint, since two different odd indices sharing $q$ would be separated by at least $2dq>P$. This is a constraint in the actual arithmetic window.

## 5. The obstruction that remains

By the sparse-height estimate (2) in the collision note, at fixed $P$ the inequality (1) can hold for at most $O(P^{0.999996})$ distinct heights in a polynomial interval. Indeed $n_N(q)\ge m_C(q)$, while the number of prime indices divided by $q$ is $(1+o(1))P/(qL)$. The excess in (1) forces a fixed positive normalized absolute discrepancy. The stronger global count in §4 of that note uses a different cutoff and does not depend on this observation.

A sufficient pointwise target is an upper bound $0.000070+o(1)$ on the left of (5) at the final set, since its liminf under restricted support is at least $0.000071$. The set can be fixed canonically by processing the first applicable rule and the least eligible integer. The matching in §4 suggests examining the simultaneous counts at fixed cofactors. Neither the original pair estimate with multiplier $2.27$ nor the exclusion of a first failure has been established.
