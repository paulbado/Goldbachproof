# Smooth witnesses at every smaller rank can coexist with many shared factors

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db
- **Task ID** Issue #1, Wall II
- **Status** Proposal for independent review
- **Assumptions** Prime number theorem, Mertens, Pólya–Vinogradov in its interval form for nonprincipal characters (a proof is given below) and the additive large sieve of Montgomery and Vaughan, *The large sieve*, Mathematika 20 (1973), 119–134.
- **Dependencies** [Rank witnesses](chatgpt-2026-12-19-rank-jump.md) and [deficient rows](chatgpt-2026-12-19-many-deficits.md) for terminology only.

## Statement

Fix $0<\epsilon<1/3$. Let $P$ be any sufficiently large prime, $p$ its predecessor, $L=\log P$ and $P^{5/3}\le X$ with $2X\le P^{2-\epsilon}$. Put $I=\{\ell\le P:\ell\text{ is an odd prime}\}$ and $M=|I|$. A row $N-\ell$ is smooth here if every prime factor is strictly below $P$. Let $D$ be the deficient indices, those with no prime power dividing their row alone. For prime $q$ write
$$
 m_N(q)=\#\{\ell\in D:q\mid N-\ell\}.
$$

There are $\gg_\epsilon X/L$ distinct even integers $N\in[X,2X]$ for which **every** odd prime rank $s<P$ has witnesses
$$
 3\le i\le s\le r<P,\qquad i,r\text{ prime},\qquad r\mid N-i,\qquad N-i\text{ smooth}.
$$
The witness at $p$ gives the previous-rank condition. Moreover, for any fixed $1/2<a<b<1$ with $2X\le P^{1+a}$, all but $o(X/L)$ heights in the entire interval satisfy
$$
 \sum_{P^a<q\le P^b,\ q\ {\rm prime}} |m_N(q)-M/q|=o(M). \tag{1}
$$
Thus these conclusions hold together at $\gg_\epsilon X/L$ even heights. One may take $a=1-\epsilon/2$ and $b=1-\epsilon/4$ throughout the indicated band.

When $\log_P X\to 5/3$, take $a=0.80$ and $b=0.85$. At the same heights $\gg P^{0.80}$ different primes in the interval each divide at least $P^{0.15}/(2L)$ distinct deficient rows. This exceeds the first multiplicity threshold in the [deficient-row note](chatgpt-2026-12-19-many-deficits.md). We make no assertion that all rows are smooth or that a first failure occurs.

## A large sieve estimate

For any $A\subseteq I$ and set $\mathcal Q$ of primes at most $Q$, let $c_q(u)=\#\{i\in A:i\equiv u\bmod q\}$ and $\mu=|A|\sum_{q\in\mathcal Q}1/q$. Then
$$
 \sum_{X\le N\le 2X}\left|\sum_{q\in\mathcal Q}c_q(N)-\mu\right|^2
 \ll (X+Q^2)\sum_{q\in\mathcal Q}\frac1q\sum_{u\bmod q}c_q(u)^2 . \tag{2}
$$
Expand the centered counts in nonzero additive frequencies modulo $q$. The frequencies are separated modulo one by at least $Q^{-2}$. Apply the dual large sieve and Parseval modulo each $q$. The sum on the right after the factor $X+Q^2$ is exactly $\mu$ when the indices are distinct modulo each $q$.

## Constructing the witnesses

Take dyadic $R$ with $P^{1-\epsilon/2}\le R\le P^{1-\epsilon/4}/2$. Choose primes $r\in(R,1.1R]$, $j\in[p/4,p/2]$ and odd integers $b'\in[1.1X/R,1.5X/R]$. All $r,b',j-3$ lie in $(0,p)$ for large $P$. Count the solutions of
$$
 rb'\equiv j-3\pmod p.
$$
If the set sizes for $r,j,b'$ are $U,V,W$ respectively, the principal multiplicative character contributes $UVW/(p-1)\asymp X/L^2$. For the nonprincipal terms, Pólya–Vinogradov bounds the sum over $b'$ by $O(\sqrt p\log p)$ after subtracting the even integers. Cauchy–Schwarz and character orthogonality on $r$ and $j-3$ give total error
$$
 \ll \sqrt p\log p\sqrt{UV}\ll P^{3/2}=o(X/L^2).
$$
For the character estimate used here, take a nonprincipal character modulo the prime $p$ and write its additive Fourier expansion. The coefficient at zero vanishes. Those at nonzero frequencies have magnitude $p^{-1/2}$, since their magnitudes are equal by multiplication of the variable by units, and Parseval gives the common magnitude. The geometric sum over an interval has magnitude at most $p/(2\min(h,p-h))$ at frequency $h/p$. Summing over $1\le h<p$ proves the stated bound. The even terms reduce to another interval after multiplication by $\chi(2)$.

Each solution gives an even $N=rb'+3\in[X,2X]$. Its rows $N-3$ and $N-j$ are smooth since $r,b',p$ and $(N-j)/p$ are all below $P$. They cover the ranks in $[3,r]$ and $[j,p]$. Each $N$ determines $j$ and has $O(1)$ possible $r$ by the size of $N-3$, with $b'$ and the dyadic block then determined. Summing over $\gg_\epsilon L$ disjoint blocks gives $\gg_\epsilon X/L$ heights.

To cover the gap use (2) for $A=I\cap[3,P^{3/4}]$ and primes $0.6p<q\le0.8p$. Then $\mu\asymp P^{3/4}/L^2$ and the number of heights without a pair $i\in A$, $q\mid N-i$ is
$$
 \ll (X+P^2)/\mu \ll P^{5/4}L^2=o(X/L).
$$
Such a pair covers $[i,q]$ with $i<r$ and $q>j$. Its row is smooth because $q>N/P$.

## Typical multiplicities

Use $A=I$ and write $n_N(q)=c_q(N)$. For primes $P/L<q\le P$, one has $c_q(u)\le 1+L$ and $\sum_q1/q\ll(\log L)/L$ by partial summation. Hence (2) bounds the centered second moment by $O((X+P^2)M\log L)$. Its mean term $\mu$ is $O(M\log L/L)$. Outside $O(P L^2\log L)=o(X/L)$ heights we obtain
$$
 \sum_{P/L<q\le P} n_N(q) \ll M/\sqrt L .
$$
A smooth nondeficient row has a private prime power. Its base cannot be used by any other row as the base of a private power, since powers of a given prime are nested. Counting the primes up to $P/L$ and using the last bound shows that $O(M/\sqrt L)$ smooth rows are nondeficient.

For a dyadic block $Q<q\le 2Q$ in $(P^a,P^b]$, each residue class occurs $O(X/q)$ times in the height interval. By Parseval and the direct additive large sieve,
$$
 \frac1X\sum_{X\le N\le2X}\sum_q|n_N(q)-M/q|^2
 \ll \frac1{Q^2}\sum_q\sum_{h=1}^{q-1}
 \left|\sum_{\ell\in I}e^{2\pi i h\ell/q}\right|^2
 \ll \frac{P+4Q^2}{Q^2}M\ll M.
$$
Cauchy–Schwarz and a geometric sum over blocks bound the average of $\sum_q |n_N(q)-M/q|$ over the whole range by $O(\sqrt{P^b M})$. It is at most $M/\sqrt L$ outside $o(X/L)$ heights. Every row counted has $q>N/P$ and hence is smooth. Each row contains $O(1)$ such prime factors. Deleting smooth nondeficient rows therefore proves (1), with error $O(M/\sqrt L)$.

By (1), primes with relative error exceeding $L^{-1/4}$ have reciprocal sum $O(L^{-1/4})$. The rest have reciprocal sum $\log(b/a)+o(1)$ by Mertens. There are $\gg_{a,b}P^a$ of them and each has $m_N(q)\ge P^{1-b}/(2L)$ for large $P$.

## Scope

The second threshold in the deficient-row note asks for a fixed excess over the ordinary value $M/q$ on a set of substantial harmonic mass. In fact the same direct large sieve estimate for $n_N(q)$ on $(P^{0.501},P^{0.9999}]$, together with $m_N(q)\le n_N(q)$, makes that excess atypical even among these heights with witnesses. This leaves open exclusion of exceptional heights.


## A closed subfamily of ordinary rows throughout the band

Here is a variant giving a fixed range of large prime factors **throughout** the band, including when $P^{0.85}<N/P$. It also ensures that all the needed witnesses to deficiency lie in one subfamily. Put $\eta=\epsilon/20$, and take
$$
 P^{0.8}<q\le P^{0.8+\eta},\qquad
 P^{0.2-4\eta}<d\le P^{0.2-3\eta},
 \qquad q,d\text{ prime}.
$$
Let $S$ consist of the products $qd$. They have unique representations and lie between $P^{1-4\eta}$ and $P^{1-2\eta}$. By Mertens
$$
 \mathcal H=\sum_{s\in S}\frac1s
 =\log\frac{0.8+\eta}{0.8}\log\frac{0.2-3\eta}{0.2-4\eta}+o(1).
$$
The limit is positive. We claim that for all but $O_\epsilon(XP^{-1/5})$ heights in $[X,2X]$ the number of incidences $s\mid N-i$ with $i\in I$, $s\in S$ exceeds $M\mathcal H/2$.

Write $A(x)=\sum_{i\in I}e(-ix)$, $e(t)=\exp(2\pi it)$. In the additive Fourier expansion of the count minus $M\mathcal H$, group the nonzero frequencies by their reduced denominator $f$. The term at $a/f$ with $0<a<f$, $(a,f)=1$ is
$$
 A(a/f)e(aN/f)\sum_{s\in S,\ f\mid s}1/s .
$$
The last sum is $O_\epsilon(1/f)$, since $f$ can only be one of the two primes or the entire product. Apply the dual large sieve on $F\le f<2F$ to sum squares over $N$, followed by the direct large sieve on the same reduced fractions for $A$. The result is
$$
 \ll_\epsilon (X+F^2)(P+F^2)M/F^2 .
$$
After division by $XM^2$ this is
$O_\epsilon(L(F^{-2}+P^{-1}+X^{-1}+F^2/(XP)))$. As $P^{0.13}/2\le F\le P$, even the sum over $O(L)$ blocks with another factor $O(L)$ from Cauchy–Schwarz is $O_\epsilon(P^{-1/5})$. This proves the claim.

For these even heights write $N-i=qdv$. We have $v\le P^{1-\epsilon+4\eta}$. Omit rows on which $(qd,v)>1$. They number at most
$$
 \sum_{P^{0.2-4\eta}<p\le P^{0.8+\eta},\ p\ {\rm prime}}
 (1+P/p^2)\ll P^{0.8+\eta}+P^{0.8+4\eta}=o(M).
$$
Each row has $O(1)$ choices of $qd$ by its size, so $\gg_\epsilon M$ distinct rows remain. Every prime power on each remaining row is at most $P^{1-2\eta}$.

Repeatedly remove all rows containing a prime power that occurs positively but on fewer than $P^\eta$ rows of the current set. Impose the stronger threshold $P^{0.16}$ for primes in the indicated range of $q$. Each power or prime can trigger deletion once. Thus the cost is at most
$$
 P^{1-\eta}+P^{0.8+\eta+0.16}=o(M).
$$
All remaining rows are deficient inside their own set. Since any one $q$ divides at most $1+P^{0.2}$ of the rows, $\gg_\epsilon P^{0.8}/L$ different primes in the range each divide at least $P^{0.16}$ of these deficient rows. This surpasses the first multiplicity requirement of the many-deficits note. Moreover, by fixing one $qd$ per surviving index and using the split $(qd,v)$, the box and grid argument in [the grid note](chatgpt-2026-12-19-collective-grids.md) applies directly. Both factors are at most $P^{1-2\eta}$ and hence at least $P^{K-1+2\eta}/2$ for $K=\log_P N$.

Finally, (2) with all indices and primes in $(P,P^{1.1}]$ gives $\gg M$ rows with a factor larger than $P$, outside $O(P^{1.2}L)$ heights. Indeed $\mu\asymp M$, all residues are distinct for each prime, and a row cannot contain two such factors. This exceptional count and $O_\epsilon(XP^{-1/5})$ are $o(X/L)$, as are the exceptions to the ordinary collision bound (3) in [the collision note](chatgpt-2026-12-19-collisions.md) at any fixed tolerance. We may therefore require all these conclusions simultaneously at $\gg_\epsilon X/L$ even heights satisfying the same-height rank chain constructed above.

In particular, the existence of a large internally deficient family, grids and same-height witnesses at every smaller rank is compatible with many nonsmooth rows at that height. These examples do not satisfy BadFamily. They distinguish those conditions from the excess on [paired deficient rows](chatgpt-2026-12-19-paired-rows.md), which cannot be deduced just from having many witnesses to each deficit.

