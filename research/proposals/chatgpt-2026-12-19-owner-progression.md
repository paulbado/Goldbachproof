# A power saving for each fixed predecessor and owner

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 85aab2a661434ecc770fb99331f55f61a96849e2 on the review branch
- **Task ID** Issue #1, Wall II, progression of a prescribed owner
- **Status** Proposed analytic bound for review. Sections 1 and 5 use the proposed upper profile. Section 6 gives an independent alternative. No exclusion of a prescribed individual height.
- **Checks** [Exponents and finite Fourier tests](../../scripts/owner_progression_20261219.py)

**Independent conclusion (§6).** Write $N=pb+u$ with $p$ the prime immediately before $P$. For each prescribed $1\le u\le p$ and $0<\epsilon<1/3$, consider even heights in $[P^{5/3},P^{2-\epsilon}]$. Outside a set of at most $B p^{-\epsilon^2/80+o(1)}$ quotients in each $[B,2B)$, more than $p/(3\log p)$ odd prime indices $i\le p$ have a prime $r\ge P$ dividing $N-i$. Through $P^{1.68}$, weakening the required number to $.01p/\log p$ gives at most $p^{.672+o(1)}$ exceptions in total for this $p,u$. These conclusions use the discrepancy proof in §§2–3, its period extension in §5 and a direct upper sieve. They are independent of the earlier proposed profiles. All counts here bound exceptional sets from above, and may include zero exceptions.

## 1. A bound along one progression using the earlier upper profile

Let $P$ be a large prime, $p$ its predecessor. Fix any $u\in[1,p]$ integral, in particular $u=3$, and put $N=pb+u$. On each dyadic range $B\le b<2B$ the number of even heights
$$
 P^{5/3}\le N\le P^{1.68}
$$
at which every $N-i$, for $i\le P$ an odd prime, has every prime factor **strictly** below $P$, is at most
$$
                         B\,p^{-.089+o(1)}.                    \tag{1}
$$
The implied estimates are uniform in $p,u,B$. Summing gives at most $p^{.591+o(1)}$ such $b$ for each fixed $p,u$. For a list of at most $p^\alpha$ possible owners, where $\alpha<.089$, even the number of $b$ with any of those owners is at most $B\,p^{\alpha-.089+o(1)}$ on a dyad. One may fix the list after choosing $p$.

The estimate is independent of first-rank minimality. It applies to the whole previous-owner progression before imposing shifts or multiple deficits. The older count over all ranks and all heights in [first rank](chatgpt-2026-12-19-first-rank.md) has exponent above $.68$ and would allow every one of these $b$ for a given $p,u$. Conversely, (1) counts one progression at a time. It does not improve that global count by summing over predecessors.

### What is used about the primes

Write $I$ for the odd primes through $p$, $m_I=|I|$, $L=\log p$, and $n_b(q)=\#\{i\in I:q\mid pb+u-i\}$. The required implication of the previous single-prime work is
$$
       \sum_{\sqrt p<q\le p^\theta}(\log q)
          \left|n_b(q)-m_I/q\right|>\eta p,\qquad
       \theta=.911                                                   \tag{2}
$$
for some fixed $\eta>0$, summing over prime $q$. In fact [sparse local](chatgpt-2026-12-19-sparse-local.md) §1 gives the signed version on the absolute upper profile of [unweighted prime pairs](chatgpt-2026-12-19-unweighted-prime-pairs.md) §2 and the log-mass inputs of [first rank](chatgpt-2026-12-19-first-rank.md). Here the cutoff is $p$ and every retained complement has prime factors at most $p$ by consecutivity. Also $K'=\log_p N\in[5/3,1.68+O(1/L)]$ by Bertrand, so the strict signed margin at the endpoint survives. Equivalently, the bound from those inputs is
$$
 K'\le \theta+\frac1p\sum_{\sqrt p<q\le p^\theta}(\log q)
              (n_b(q)-m_I/q)
       +6\log\left(1+\frac{2(1-\theta)}{3-K'}\right)+o(1).
$$
The same argument below works with $\theta=.9006$ and exponent $-.0994$ in (1) if the stronger [signed dispersion](chatgpt-2026-12-19-dispersion.md) §4 is used.

**Independent discrepancy theorem.** For either $\theta$, (2) itself holds for at most $B p^{\theta-1+o(1)}$ integers in $[B,2B)$, whenever $p^{2/3}/4\le B\le 4p^{.68}$. This range includes every dyad needed above, for sufficiently large $p$. The proof even permits **any fixed subset** $I\subseteq[1,p]$ in the definition of (2), with no density condition. It uses the additive large sieve, elementary Fourier analysis and a one-variable mixed character estimate. It does not require a prime distribution hypothesis.

## 2. Short shifts of a cofactor

By dyadic subdivision it suffices to bound the set $E$ of integers $b\in[B,2B)$ such that on a given block $Q<q\le2Q$ of prime moduli,
$$
    \sum_{q}\left|n_b(q)-m_I/q\right|\gg_\eta p/L^2.                \tag{3}
$$
Intersect the block with the range of (2). For the union through $p^{.78}$ one can use [the collision bound](chatgpt-2026-12-19-collisions.md) §1, with threshold $\eta/2$ in (2). It gives $O_\eta(p^{.56})$ exceptions, which is sufficient since $.56<2/3-.0994$. To see explicitly why the estimate allows arbitrary $I$, at scale $Q\ge\sqrt p$ the sum of squared centered class counts over primes and residues, weighted by $\log q$, is $\ll p Q L$ by Parseval and the ordinary additive large sieve on the fractions $h/q$, $1\le h<q$. The analogous sum for the actual multiplicities of $pb+u\bmod q$ among $J$ selected heights is $\ll JQ L+J^2L$ by counting the prime divisors of nonzero differences. Cauchy and dyadic summation thus give $O_\eta(p^{.56}L^2)$ in this generality, with a negligible second term as $Q\le p^{.78}$. This extra logarithm does not affect the exponent.

For the remaining blocks take $p^{.78}\le Q\le p^\theta$ and put
$$
 H=p/Q,\quad R=\lfloor p^{1-\theta}L^{-12}\rfloor,\qquad
 M=\lceil (2B+1)p/Q\rceil .
$$
Here $R/H\le L^{-12}$, $M+R<p$ for large $p$ and $QM\asymp Bp$. Work on $\mathbb F_p$, identifying residue zero with $p$ when referring to $I$. Write
$$
 f(x)=\mathbf 1_{u-x\in I\bmod p}-m_I/p,\quad
 e_p(y)=\exp(2\pi i y/p),\quad
 \widehat f(k)=\sum_{x\bmod p} f(x)e_p(-kx).
$$
Then $|f|\le1$ and $\widehat f(0)=0$. Let
$$
 J_{bq}=\{n\in\mathbb Z:pb+u-p\le qn\le pb+u-1\}.
$$
For a fixed $q$, the sets $J_{bq}$ are disjoint as $b$ varies and lie in $[1,M]$. Each is a consecutive interval with cardinality $p/q+O(1)$ and the identity
$$
 n_b(q)-m_I/q=\sum_{n\in J_{bq}}f(qn)+O(1)
$$
follows by using the exact index $i=pb+u-qn$.

Write $|h|_p$ for the absolute value of the least signed residue. Remove from $f$ the additive frequencies
$$
 \mathcal A=\{k\bmod p:\ \exists d\in[1,R]\cap\mathbb Z,\ |dk|_p\le H/8\}
$$
and denote the remaining function by $g$, so $\widehat g=\widehat f\,\mathbf1_{k\notin\mathcal A}$. There are $O(RH)$ removed modes, and
$$
       \sum_x |g(x)|^2\le p,\qquad
       p^{-1}\sum_{k\in\mathcal A}|\widehat f(k)|\ll \sqrt{RH}.
$$
For each $1\le a\le R$ and every $b$ we have
$$
 \sum_{q}
 \left|\sum_{n\in J_{bq}}g(q(n+a))-\sum_{n\in J_{bq}}f(qn)\right|
                 \ll QR+Q L\sqrt{RH}=o(p/L^2).                    \tag{4}
$$
Indeed translating the interval with $f$ costs at most $2a$ per $q$. To bound the removed frequencies fix $0\ne k\in\mathcal A$. After reduction, write
$$
       k/p=c/d+w/(dp),\qquad d\le R,\qquad
       (c,d)=1,\qquad |w|\le H/8.
$$
For $d>1$ the phase increment is $cq/d+wq/(dp)$, within $1/(4d)$ of $cq/d$. As $q$ is prime and $q>R$, this last fraction is nonintegral. The geometric sum over $J_{bq}+a$ is bounded by a constant times $1/\|cq/d\|$. Summing over $q$ costs $O((Q+d)\log(2d))$ by grouping the nonzero residues, at most $O(Q/d+1)$ times each. For $d=1$, $w$ is a nonzero integer and $|w|q/p\le1/4$. The geometric sum is $O(1)$ since $|J_{bq}|=p/q+O(1)$ makes its numerator $O(|w|q/p)$, matching the denominator. Summing the Fourier coefficients proves (4).

Average (4) over $a$, apply the triangle inequality and then Cauchy over the triples $b,q,n$. By disjointness of the intervals at fixed $q$ we obtain
$$
 \left(\frac{|E|p}{L^2}\right)^2
 \ll_\eta |E|p\,\mathcal W,\qquad
 \mathcal W=\sum_{Q<q\le 2Q}\sum_{1\le n\le M}
          \left|\frac1R\sum_{a=1}^R g(q(n+a))\right|^2.            \tag{5}
$$
In $\mathcal W$ the variable $q$ now runs over **all integers** in the block. The extension is made only on a nonnegative square, after removing the modes that required primality.

## 3. Multiplicative character separation

We prove
$$
         \mathcal W\ll \frac{B p^{1+o(1)}}R+p^{3/2}L^2.                \tag{6}
$$
For each diagonal shift $a$, the integer $q(n+a)$ is positive and $O(Bp)$. Each residue modulo $p$ thus has $O(B)$ possible integer lifts and each lift has $p^{o(1)}$ factorizations by the elementary divisor bound. The diagonal contribution to (6) follows from the squared norm of $g$.

For $a\ne a'$ put $z=a'-a$, and complete the $q$ interval by
$$
       \mathbf 1_{Q<q\le 2Q}=\sum_{h\bmod p}c_h e_p(hq)
       \qquad (q\in\mathbb F_p^\times),
$$
where $q$ on the left is the representative in $[1,p-1]$. We have $|c_0|\ll 1/H$ and $|c_h|\ll\min(1/H,1/|h|_p)$ for $h\ne0$, so $\sum_h|c_h|\ll L$. At fixed $n$ put
$$
      x=q(n+a),\qquad y=q(n+a'),\qquad
      \gamma_n=(n+a')/(n+a)\in\mathbb F_p^\times .
$$
Since $M+R<p$, $x$ runs through the nonzero residues with $q$, and $y=\gamma_n x$. The essential identity is $e_p(hq)=e_p(h(y-x)/z)$, with division in the field. Thus on putting $G_h(x)=g(x)e_p(-hx/z)$ the completed correlation is
$$
  \sum_{n=1}^M \sum_{x\ne0}G_h(x)\overline{G_h(\gamma_n x)}
     =\frac1{p-1}\sum_{\chi\bmod p}
        \left|\sum_{x\ne0}G_h(x)\overline{\chi(x)}\right|^2
        \sum_{n=1}^M\overline{\chi(\gamma_n)}.                    \tag{7}
$$
Here the characters are those of the multiplicative group.

For nonprincipal $\chi$, completing $n$ gives
$$
                   \left|\sum_{n=1}^M\chi(\gamma_n)\right|
                             \ll \sqrt p\,L.
$$
Indeed at additive frequency zero the complete sum is $-1$ since the fractional linear map is bijective from $\mathbb F_p\setminus\{-a\}$ onto $\mathbb F_p\setminus\{1\}$, with $\chi(0)=0$. At nonzero frequency $k$ use [Katz, *Estimates for Nonsingular Mixed Character Sums*, Theorem 1.2](https://web.math.princeton.edu/~nmk/nsingmixedfinal.pdf#page=3) with $n=1$, the three linear polynomials $kX,X+a',X+a$ and the two nontrivial characters $\chi,\overline\chi$. Their degrees are all one, with nonzero leading terms, and no higher-dimensional transversality condition is required. This gives $2\sqrt p$. The interval completion costs $O(L)$ by the geometric sum. By multiplicative Parseval the nonprincipal contribution to (7) is $O(p^{3/2} L)$, producing the second term in (6) after summing $|c_h|$ and averaging the pairs.

For the principal character in (7), write
$$
          \sum_{x\ne0}G_h(x)=\widehat g(h/z)-g(0).
$$
The $|g(0)|^2$ cost after the elementary square inequality and summation over $h$ is $O(ML)$ per pair, since $|g(0)|^2\le p$. It is absorbed by (6). The remaining principal contribution to $\mathcal W$ is at most a constant times
$$
       \frac{M}{pR}\sum_{k\notin\mathcal A}|\widehat g(k)|^2
                      \sum_{1\le |z|<R}|c_{kz}|.
$$
For positive $z<R$ the residues $kz$ are separated from one another and from zero by more than $H/8$ in circular distance, precisely because $k\notin\mathcal A$. Apply the same reasoning to negative $z$ separately. Summing the reciprocal distances gives $O(L/H)$. As $\sum_k|\widehat g(k)|^2\le p^2$, the resulting bound $O(MpL/(RH))$ proves (6).

Finally (5) and (6) give
$$
             |E|\ll_\eta B p^{\theta-1+o(1)}+p^{1/2+o(1)}.
$$
The second exponent is smaller since $B\ge p^{2/3}/4$. Summing the $O(L)$ blocks and restoring the lower moduli proves the discrepancy theorem and hence (1) on the indicated profile.

## 4. Limitation at a prescribed quotient

For $u=3$, the owner already witnesses success at every smaller odd prime rank at that same height. The saving here restricts the possible quotients along this very progression. The estimate still permits isolated $b$. In particular the diagonal term in (6) costs a factor of order $B/R$ in the counting bound. It would be incorrect to interpret the aggregate power saving as a contradiction for a specified first failure.

## 5. Extension to the full residual band on the same profile

With the absolute upper profile, for **every fixed** $0<\epsilon<1/3$, (1) holds for the whole band $5/3\le\log_P N\le 2-\epsilon$, with the same $.089$ saving on each dyad. At fixed predecessor and owner this gives at most $p^{.911-\epsilon+o(1)}$ possible quotients in the enlarged band. Restricting back to $K\le1.68$ retains the sharper $.591$ total exponent.

The absolute profile used in §1 is available through $K'=2$ in the cited argument, and $K'\le 2$ for large $p$ since $\epsilon$ is fixed. At $\theta=.911$, the function
$$
 K'-\theta-6\log\left(1+\frac{2(1-\theta)}{3-K'}\right)
$$
is concave on $[5/3,2]$, and exceeds $.0038$ at both endpoints. Thus (2) is still forced. For the upper endpoint, even $\log(1+x)\le x$ gives a margin of $.021$.

Here is the change that extends the independent discrepancy theorem to every dyad $p^{2/3}/4\le B\le p^C$, with $C$ fixed. The small-modulus estimate is unchanged since the logarithm of the largest nonzero difference is $O_C(\log p)$. The divisor bound on the diagonal in §3 still costs just $p^{o(1)}$. The cofactor intervals in §2 are disjoint as intervals of **integers**, regardless of how often they wrap around the field. The bound $M+R<p$ was used only for the completed correlation (7).

When $M+R\ge p$, remove for each off-diagonal pair those $n$ for which $p\mid(n+a)(n+a')$ before completing $q$. There are $O(M/p)$ of them since $M\ge p/2$. Their contribution per pair to the original sum over $q,n$ is
$$
 \ll (M/p)Q\|g\|_\infty^2\ll B RH\ll Bp/R,
$$
since $\|g\|_\infty\le 1+O(\sqrt{RH})$ by the removed-mode estimate, $QM\asymp Bp$, and $R^2H\le p^{2\cdot.0994+.22}$. The remaining terms satisfy (7) with $n$ restricted to the retained values. The principal estimate is unchanged, as their number is at most $M$. For a nonprincipal character, each complete period of the $n$ sum contributes $-1$ and the final incomplete period costs $O(\sqrt p L)$ by the same mixed character estimate. Multiplicative Parseval followed by the sum over $|c_h|$ therefore costs
$$
 \ll (M/p+\sqrt p L)pL=ML+p^{3/2}L^2 .
$$
The first term is absorbed by $Bp^{1+o(1)}/R$ since $M\ll Bp/Q$ and $R\le Q$. This proves (6) in the extended range. The same extension of the discrepancy theorem applies for every fixed $.9006\le\theta<1$ since $R$ only decreases as $\theta$ increases. In particular it applies at $\theta=.9006$, subject to the separate range of validity of the stronger profile when passing back to restricted support.

### A positive number of prime rows at almost every quotient

More precisely, in the same full band and outside at most $B p^{-.089+o(1)}$ quotients per dyad, every even $N=pb+u$ has
$$
 \#\{i\le p:\ i\text{ odd prime},\ \exists r\ge P\text{ prime},\ r\mid N-i\}
            >.002\,\frac{p}{\log p}.
$$
The primes $r$ are distinct across these rows since $r>p$. They are unique on each row since $N<p^2$. This applies for each prescribed $u$, including $u=3$.

Indeed take $\eta=.0002$ in the independent discrepancy theorem. At a nonexceptional height retain the extra mass
$$
 W=\frac1p\sum_{i\in I}\sum_{\substack{r>p,\ r\mid N-i\\ r\ \mathrm{prime}}}\log r
$$
in the log-factorization from §1. All earlier upper bounds there involve only bases at most $p$ and hold without assuming restricted support. For clarity, the powers $q^a>p$ with $a\ge2$ each occur on at most one row, and their total cost divided by $p$ is $o(1)$ even by counting $O(\sqrt N\log N)$ possible powers since $K'\le2-\epsilon/2$ for sufficiently large $p$. This gives
$$
 W\ge K'-.911-6\log\left(1+\frac{.178}{3-K'}\right)-.0002-o(1).
$$
Subtract $.002 K'$ from the right-hand main term. The resulting function is concave, exceeding $.00026$ at $5/3$ and $.016$ at $2$, the latter even with $\log(1+x)\le x$. Hence $W>.002K'$ for large $p$. Each row contributes at most $K'\log p/p$, and $r>p$ is equivalent to $r\ge P$ for prime $r$. The same computation also allows the constant $.0021$ with a smaller positive endpoint margin.

## 6. Independent estimate on the whole residual band

This section replaces the proposed single-prime profiles by a direct two-dimensional upper sieve. Only classical facts are used in addition to the discrepancy argument in §§2–3. For fixed $0<\epsilon<1/3$, replace the height band by
$$
             P^{5/3}\le N=pb+u\le P^{2-\epsilon}.
$$
Put $\delta=\epsilon^2/16$ and $\theta=1-\delta$. For each fixed $p,u$ and $B\le b<2B$, **all but $B p^{-\delta+o(1)}$ of the even heights in this band** have more than $.05p/\log p$ odd primes $i\le p$ for which $N-i$ has a prime factor $\ge P$. In the smaller band through $P^{1.68}$ we may instead take $\delta=.008$ with more than $.01 p/\log p$ witnesses. These claims use neither first failure nor a hypothesis on prime pairs.

### Completing the range of the discrepancy estimate

Apply the independent discrepancy bound from §§2–3 with the period argument of §5. Every dyad meeting this band has $p^{2/3}/4\le B\le4p^{1-\epsilon}$, and $.9006\le\theta<1$. Thus for any fixed $\eta>0$ there are at most $B p^{-\delta+o(1)}$ values of $b$ satisfying (2) with this $\theta$.

The lower primes $q\le\sqrt p$ also have total logarithmic mass at most $(1/2+o(1))p$ apart from $O(p^{.56})$ values of $b$. Here is a direct argument for this extra statement. The range $q\le\sqrt L$ costs $O(m_I\sqrt L\log L)=o(p)$ using $m_I\sim p/L$. For $\sqrt L\le Q\le\sqrt p$ the squared centered class counts, weighted by $\log q$, now sum to $O(p^2\log(2Q)/(Q L))$ by the same additive large sieve. For any $J\ge p^{.56}$ selected heights the other square, of the residue multiplicities, is $O(J Q\log(2Q)+J^2 L)$ by the difference argument. Thus the average absolute discrepancy on a dyad, divided by $p$, is
$$
      \ll \frac{\log(2Q)}{\sqrt{JL}}+\sqrt{\frac{\log(2Q)}{Q}}.
$$
Its sum over the dyads tends to zero. Selecting the $\lceil p^{.56}\rceil$ largest absolute discrepancies and using Mertens for the reference terms proves the claim, and the exceptional-set bound is automatic if there are fewer.

Extra prime powers of bases $q\le p$ contribute $o(p)$ at every height. For powers $q^a\le p$, $a\ge2$, each count divided by $p$ is bounded by $2/q^a$ and tends to zero at fixed $q,a$ by $m_I=o(p)$, so dominated convergence applies with the factor $\log q$. Above $p$ each power divides at most one row, and there are $O(\sqrt N\log N)$ powers of exponent at least two up to $N$. Since $\epsilon$ is fixed, their total logarithmic cost is negligible.

### A direct upper sieve at the top

Write $K'=\log_p N$, so $5/3\le K'\le2-\epsilon+O(1/L)$. We prove, uniformly at every even height under consideration,
$$
   \frac1p\sum_{p^{1-\delta}<q\le p,\ q\ {\rm prime}}
                   (\log q)n_b(q)
   \ \le\ 8\int_{K'-1}^{K'-1+\delta}\frac{dt}{(1-t)^2}+o(1)
   =\frac{8\delta}{(2-K')(2-K'-\delta)}+o(1).                    \tag{8}
$$
The same argument works with $\epsilon=.32,\delta=.008$. Set $N-i=kq$. We have
$$
      A_0=(N-p)/p\le k\le A_1=N/p^{1-\delta}.
$$
The case $(k,N)>1$ implies the prime $i$ divides $N$ and contributes $o(p)$ in total, since each such row has logarithmic mass at most $\log N$. For $(k,N)=1$ sieve the possible integers $q$ in the interval $[(N-p)/k,N/k]$ of length $T=p/k$ for primality of $q$ and $N-kq$. Here $T\ge p^{\epsilon-\delta-o(1)}$. At each prime $\ell$ the polynomial $X(N-kX)$ has $\rho(\ell)=1$ forbidden residue when $\ell\mid Nk$, and two otherwise. In particular $\rho(2)=1$. Write
$$
   \mathfrak S(Nk)=\prod_\ell\frac{1-\rho(\ell)/\ell}{(1-1/\ell)^2}.
$$
The count at fixed $k$ is at most
$$
               (8+o(1))\mathfrak S(Nk) T/(\log T)^2.              \tag{9}
$$
We include details of uniformity. Put $z=\sqrt T/L^{20}$. A prime value of either form at most $z$ costs $O(z+1)$ points in total, harmless. For squarefree $d$ put $\alpha(d)=\prod_{\ell\mid d}\rho(\ell)/\ell$ and $w(d)=\prod_{\ell\mid d}\rho(\ell)/(\ell-\rho(\ell))$, with both values one at $d=1$ and $w=0$ off squarefrees. The upper Selberg square with $d\le z$ gives
$$
      \frac T{G(z)}+O\left(z^2(1+\log z)^{12}\right),\qquad
                    G(z)=\sum_{d\le z}w(d).
$$
Indeed for squarefree weights $\lambda_d$, $\lambda_1=1$, its main quadratic form is
$$
 \sum_{d,e}\lambda_d\lambda_e\alpha([d,e])
     =\sum_{l\ {\rm squarefree}}\frac1{w(l)}
                   \left(\sum_{l\mid d}\lambda_d\alpha(d)\right)^2 .
$$
Choose the inner sums to equal $\mu(l) w(l)/G(z)$ for $l\le z$, and zero otherwise. Möbius inversion gives $\lambda_1=1$ and $|\lambda_d|\le w(d)/\alpha(d)\le3^{\omega(d)}$. Counting the forbidden simultaneous classes has error at most $2^{\omega([d,e])}$ up to absolute constants. Thus the total error is $\ll(\sum_{d\le z}6^{\omega(d)})^2\ll z^2(1+\log z)^{10}$ by comparison with the sixfold divisor function.

To evaluate $G$ use $w=(\tau(n)/n)*h$ in Dirichlet convolution, where the local polynomial for $h$ is
$$
    (1+w(\ell)X)(1-X/\ell)^2.
$$
The sum $\sum_d|h(d)|(1+\log d)$ is $\ll(\log L)^C$ uniformly. Indeed the nonconstant local coefficients have total size $O(\ell^{-2})$ except at $\ell\mid Nk$, where it is $O(1/\ell)$. For the exceptional primes use Mertens through $L^2$ and $\sum_{\ell\mid Nk}\log\ell=O(L)$ beyond, both for the product and the single logarithmic weight. The same bounds give $\mathfrak S(Nk)\ll(\log L)^C$. Since $\sum_{n\le y}\tau(n)/n=\tfrac12\log^2 y+O(1+\log y)$, convolution yields
$$
      G(z)=\frac{\log^2 z}{2\mathfrak S(Nk)}
                      +O(L(\log L)^C).
$$
For the tail $d>z$ of the main coefficient use $\log d>\log z$. This proves (9) as $\log z\sim\tfrac12\log T$ uniformly.

### Mean of the singular factors and conclusion

For $A_0\le y\le A_1$ one has uniformly
$$
 \sum_{A_0\le k\le y,\ (k,N)=1}\frac{\mathfrak S(Nk)}k
                     =\log(y/A_0)+o(1).
$$
In fact, for such $k$, write $\mathfrak S(Nk)=\mathfrak S(N)\sum_{d\mid k}v(d)$ with $v(d)=\prod_{\ell\mid d}1/(\ell-2)$ on odd squarefree $d$ and zero otherwise. The contribution from $d>p^{.1}$ is negligible since $\sum_d v(d)/\sqrt d<\infty$. For smaller $d$ coprime to $N$, inclusion-exclusion gives
$$
 \sum_{A_0/d\le m\le y/d,\ (m,N)=1}\frac1m
       =\frac{\varphi(N)}N\log(y/A_0)+O(\tau(N)d/A_0).
$$
The error is negligible after summing with $v(d)/d$, since $A_0\gg p^{2/3}$ and $\tau(N)=p^{o(1)}$. The leading coefficient is exactly
$$
 \mathfrak S(N)\frac{\varphi(N)}N
            \prod_{\ell\nmid N}\left(1+\frac1{\ell(\ell-2)}\right)=1
$$
by the local factors, using $2\mid N$. Multiply (9) by the upper weight $L$, divide by $p$ and use partial summation with $(1-\log_p k)^{-2}$. This weight is uniformly bounded with bounded variation at fixed $\epsilon,\delta$, giving (8).

Outside the exceptional set take $\eta=.001$ in (2), i.e. use that its left side is at most $.001p$. The prime bases up to $p^\theta$ contribute at most $(\theta+.001+o(1))p$ by the lower-prime estimate and Mertens. The integral in (8), including its factor eight, is bounded by
$$
      \frac{8\delta}{\epsilon(\epsilon-\delta)}+o(1).
$$
This is at most $24/47+o(1)$ for $\delta=\epsilon^2/16$, and at most $25/39+o(1)$ for $\epsilon=.32,\delta=.008$. Since $\sum_{i\in I}\log(N-i)=(K'+o(1))p$, the remaining mass is on primes above $p$, hence at least $P$ as bases. Each row supplies at most $K'L$ mass. In the first case $(5/3-1-.001-24/47)/2>.05$. In the critical case $(5/3-.992-.001-25/39)/1.68>.01$. The claimed numbers of witnesses follow.

For any fixed $0<\gamma<2/5$ one may instead take
$$
       \rho=2/5-\gamma,\qquad \delta=\rho\epsilon^2/16,\qquad \eta=\rho/2.
$$
Then the top cost is at most $24\rho/47+o(1)$ and $(1-\gamma)K'\ge1+5\rho/3$. The same proof yields more than $\gamma p/\log p$ witnesses outside $B p^{-\rho\epsilon^2/16+o(1)}$ exceptional values of $b$. For example $\gamma=1/3$ permits $\delta=\epsilon^2/240$ by this rule. A better choice for that particular fraction is $\delta=\epsilon^2/80$ with $\eta=.001$, because $8\delta/[\epsilon(\epsilon-\delta)]\le 24/239$ and $1+.001+24/239<10/9$.
