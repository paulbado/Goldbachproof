# A level close to one along a fixed progression of heights

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 85aab2a661434ecc770fb99331f55f61a96849e2 on the review branch
- **Task ID** Issue #1, Wall II
- **Checks** [Integer identities and finite Fourier tests](../../scripts/all_moduli_20261219.py)
- **Status** Proposed progression estimate for review. The bounds allow isolated exceptional quotients.
- **Inputs** [Fixed predecessor and owner](chatgpt-2026-12-19-owner-progression.md) §§2–3 and the extension to long intervals in §5, [Bombieri–Vinogradov, in the form of (1.1) in Pascadi](https://www.cambridge.org/core/journals/compositio-mathematica/article/smooth-numbers-in-arithmetic-progressions-to-large-moduli/D8E4EE07BDAA6D41CCD8C5455D81CD7A), and Mertens. No pointwise upper profile is used.

**Application (§5).** For each prescribed $p,u$, in the band $P^{5/3}\le N=pb+u\le P^{1.68}$ with $P$ the prime after $p$, at most $p^{.6016+o(1)}$ even heights have fewer than $.002p/\log p$ odd prime indices $i\le p$ with a prime factor $r\ge P$ in $N-i$. This proof is independent of the earlier proposed upper profiles. See [equal products](chatgpt-2026-12-19-balanced-rows.md) §4 for the corresponding pointwise obstruction for two disjoint sets of deficient rows.

## 1. Statement

Let $p$ be a large prime, $u$ any fixed integer in $[1,p]$, and $p^{2/3}/4\le B\le4p$. Define $N=pb+u$, $I$ the odd primes through $p$, $m_I=|I|$, $L=\log p$ and
$$
          n_b(q)=\#\{i\in I:q\mid N-i\}.
$$
For every fixed $0<\delta\le1/6$ and $A>0$, outside a set of at most $B p^{-\delta+o(1)}$ integers $b\in[B,2B)$ one has
$$
       \sum_{1\le q\le p^{1-\delta}}
          \left|n_b(q)-\mathbf1_{(N,q)=1}\frac{m_I}{\varphi(q)}\right|
                 \le \frac p{L^A}.                                    \tag{1}
$$
The moduli here are **all positive integers**, including composite moduli with small factors. This is a mean estimate along each prescribed progression of heights, uniform in $u$. The residue is the single residue $N\bmod q$ as $q$ varies. No maximum over all residues at each modulus is asserted. The bound allows an exceptional quotient at a prescribed first failure.

For $q\le p^{.49}$ this follows at every height with arbitrary logarithmic savings from Bombieri–Vinogradov in the form centered at $\pi(p)/\varphi(q)$, discarding the prime 2 at cost $O(1)$ per modulus. For $(N,q)>1$ the count is at most one by primality. We show the corresponding estimate on each higher dyad $Q<q\le2Q$, with $p^{.49}\le Q\le p^{1-\delta}$, at threshold $p/L^{A+2}$.

## 2. Shifting on the complementary set of frequencies

Use $H=p/Q$, $R=\lfloor p^\delta L^{-2A-20}\rfloor$, $M=\lceil(2B+1)p/Q\rceil$ and $J_{bq},f,\widehat f$ as in §2 of the fixed-owner note. Write $e(t)=\exp(2\pi i t)$. For each reduced fraction $\alpha=c/d\bmod1$ with $1\le d\le R$ define
$$
      \mathcal A_\alpha=\{k\bmod p:\ \|k/p-\alpha\|\le H/(8dp)\}.
$$
Their union is exactly the removed set $\mathcal A$ there. These sets are disjoint since the fractions have spacing $1/R^2$ and $HR^2/p\ll p^{-.49+2\delta}$. Again $\widehat g=\widehat f\,\mathbf1_{k\notin\mathcal A}$.

For the square $\mathcal W$ in (5) of that note the bound
$$
                  \mathcal W\ll Bp^{1+o(1)}/R+p^{3/2}L^2          \tag{2}
$$
is still valid on these larger blocks. The only refinement needed concerns the deleted values of $n$ when $n+a$ or $n+a'$ is zero modulo $p$ in the off-diagonal terms. Before completing $q$, use $\|g\|_\infty\ll 1+\sqrt{RH}$ by the removed Fourier coefficients and $|f|\le1$. For each off-diagonal pair of shifts there are $O(1+M/p)$ exceptional values of $n$ and $O(Q)$ choices for $q$. Their total cost after averaging the pairs is
$$
       \ll (1+M/p)QRH \ll pR+BpR/Q.
$$
This is absorbed by (2) since $R\le\sqrt p$ and $R^2\le Q$. The contribution from the full periods of $n$ in the nonprincipal character sums is $O(ML)$, also absorbed. The diagonal argument and separation of the frequencies $kz$ for $1\le z<R$ are unchanged.

We prove the following uniform substitute for (4) there, for every $1\le a\le R$ and every $b$ in the dyad,
$$
 \sum_{Q<q\le2Q}
 \left|n_b(q)-\frac{m_I}q
       -\sum_{n\in J_{bq}}g(q(n+a))
       -\frac1q\sum_{\substack{1<d\le R\\d\mid q}}\sum_{i\in I}c_d(i-N)
 \right|\ll p/L^{A+4},                                           \tag{3}
$$
where $c_d(t)=\sum_{c\bmod d}^{*}e(ct/d)$ is the Ramanujan sum. Centering, translating $f$ and dropping the modes with denominator one cost $O(Q+QR+Q\sqrt{RH})$ as before. For a mode in $\mathcal A_{c/d}$ with $d>1$ and $d\nmid q$, the distance $\|cq/d\|$ is nonzero, so geometric summation costs $O(1/\|cq/d\|)$ as before. Summing over **all** such $q$ costs $O(QL)$ per mode by grouping nonzero residues, regardless of partial common factors. These errors total $O(QR+QL\sqrt{RH})=O(p/L^{A+4})$.

## 3. Recovering the terms with $d\mid q$

Here one must account for shifting the removed modes as well. For $k\in\mathcal A_\alpha$ let $t_k=p\|k/p-\alpha\|$. When $d\mid q$, shifting the geometric sum over $J_{bq}$ by $a$ changes it by
$$
               O(\min(R,H/t_k)).
$$
Indeed at most $2a$ endpoints change, and the increment is at distance $qt_k/p\le1/4$ from an integer, giving the other bound. For each fixed fraction the sum of the squares of these bounds over $k$ is $O(RH)$ by splitting at $t_k=H/R$ and summing the reciprocal squares. Since at most $O(Q/d)$ moduli in the dyad are divisible by $d$, Cauchy over the disjoint mode sets and $\sum_k|\widehat f(k)|^2\le p^2$ bound the aggregate endpoint cost by
$$
         O\left(Q\sqrt{RH\sum_{d\le R}\frac{\varphi(d)}{d^2}}\right)
               \ll Q\sqrt{RHL}.
$$
This is within the error in (3). A uniform $O(R)$ per mode without the geometric bound would be too large.

Without the shift, put $\xi=k/p-\alpha$ with the representative satisfying $|\xi|\le H/(8dp)$. For $d\mid q$ we have
$$
 \sum_{n\in J_{bq}} e(kqn/p)
     =\frac1q\sum_{i=1}^p e(\xi(N-i))+O(1)
     =\frac{e(-\alpha N)}q\sum_{i=1}^p e(k(u-i)/p)e(\alpha i)+O(1).
$$
The first identity compares both sums to $q^{-1}\int_{N-p}^N e(\xi y)\,dy$. The error is bounded by an absolute constant, since for $|w|\le1/4$ the geometric sum on any interval and its corresponding integral differ by $O(1)$ using $(e(w)-1)^{-1}-(2\pi i w)^{-1}=O(1)$ and rounding endpoints. Apply this with $w=q\xi$ and $w=\xi$. The second identity uses $N\equiv u\bmod p$. The total $O(1)$ errors cost $O(Q\sqrt{RH})$.

Put
$$
         B_\alpha(k)=p^{-1}\sum_{i=1}^p e(k(u-i)/p)e(\alpha i).
$$
Then $|B_\alpha(k)|\ll\min(1,1/t_k)$ where $t_k=p\|k/p-\alpha\|$ on all modes. We may replace
$\sum_{k\in\mathcal A_\alpha}\widehat f(k)B_\alpha(k)$ by the full sum over $k\bmod p$. To see this, the total cost across the dyad and all fractions, using $\sum_{Q<q\le2Q,\ d\mid q}1/q\ll1/d$, is at most
$$
    \ll p\left(\sum_{k\bmod p}
        \left(\sum_{\alpha=c/d,\ k\notin\mathcal A_\alpha}
                     d^{-1}|B_\alpha(k)|\right)^2\right)^{1/2}.          \tag{4}
$$
For the closest fraction to $k/p$ use the tail bound
$\sum_{k\notin\mathcal A_\alpha}|B_\alpha(k)|^2\ll d/H$ at each $\alpha$. Its contribution inside the square root, after squaring, is $\ll\sum_{d\le R}\varphi(d)/(dH)\ll R/H$. All fractions other than the closest, ordered by distance, have distances bounded below by a constant times their new index divided by $R^2$. Their total contribution at each $k$ is at most $O(R^2 L/p)$, even discarding the $1/d$ weight. Thus (4) is
$$
           \ll p\big(\sqrt{R/H}+R^2L/\sqrt p\big)
           \ll p/L^{A+4}.
$$
By Fourier inversion the full sum is $\sum_{i=1}^p f(u-i)e(\alpha i)$. Removing the centering in $f$ costs at most $O(d)$ for each reduced fraction with $d>1$, thus $O(R^2)$ in aggregate. Multiplication by $e(-\alpha N)$ and summation over $c$ give precisely the terms in (3).

## 4. The reference term

For $1\le d\le R$, summing the divisor expansion of the Ramanujan sum gives
$$
    \sum_{i\in I}c_d(i-N)=\sum_{r\mid d}r\mu(d/r)n_b(r).
$$
Replace $n_b(r)$ by $m_I\mathbf1_{(r,N)=1}/\varphi(r)$. By the $1/d$ dyadic bound used above, the total absolute error is
$$
 \ll \sum_{r\le R}\left|n_b(r)-\frac{m_I\mathbf1_{(r,N)=1}}{\varphi(r)}\right|
                    \sum_{j\le R/r}\frac1j
 \ll_A p/L^{A+4},
$$
uniformly in $N$, by classical Bombieri–Vinogradov with extra logarithmic savings. The formula for $d=1$ gives the original $m_I/q$. Dividing by $m_I$, the new coefficient is
$$
     a_d=\sum_{\substack{r\mid d\\(r,N)=1}}
                       \frac{r\mu(d/r)}{\varphi(r)}
           =\frac{\mu(d)c_d(N)}{\varphi(d)}.
$$
Indeed this holds on prime powers and both sides are multiplicative. Accordingly $\sum_{d\mid q} a_d=\mathbf1_{(q,N)=1}q/\varphi(q)$. The cost of completing the divisor sum beyond $R$ is at most
$$
       \ll m_I R^{-1/2}\sum_{d\ge1}\frac{|a_d|}{\sqrt d}
       \ll m_I R^{-1/2}\prod_{\ell\mid N}(1+\ell^{-1/2})\ll p^{1-\delta/2+o(1)}.
$$
Here the Euler factors away from $N$ form a bounded product, and the displayed finite product is bounded by $\tau(N)=p^{o(1)}$.

Now (3) with these replacements gives the desired reference term. If the discrepancy exceeds $p/L^{A+2}$ on this dyad at each of $J$ selected values of $b$, averaging over shifts and applying Cauchy exactly as in (5) of the fixed-owner proof yield
$$
           (Jp/L^{A+2})^2\ll Jp\mathcal W.
$$
From (2) this gives $J\ll Bp^{-\delta+o(1)}+p^{1/2+o(1)}\ll Bp^{-\delta+o(1)}$. Here $1/2\le2/3-\delta$, including equality at the endpoint. A union bound over $O(L)$ dyads completes (1).

## 5. A pointwise criterion from the cofactor sieve

Here is an application of (1) to the actual prime rows. In this section the only role of the progression is to bound the number of heights that can violate (1). The implication from (1) at a **single height** to witnesses at that height is deterministic.

Let $P$ be the next prime after $p$, fix $0<\epsilon<1/3$, and restrict to even $N$ with $P^{5/3}\le N\le P^{2-\epsilon}$. Set $K'=\log_p N$, $\delta=\alpha\epsilon$, $\theta=1-\delta$, $D=p^\theta$ with $0<\alpha\le.245$. Take $A=20$ in (1). Define
$$
 V(N)=\#\{i\in I:\text{ some prime }r\ge P\text{ divides }N-i\}.
$$
Whenever (1) holds,
$$
 \frac{V(N)}{p/L}\ \ge\
 \frac{(K'-\theta)\left(1-2\log\frac{2-K'-\delta}{2-K'-2\delta}\right)-2\delta}{K'}
       -o(1).                                                        \tag{5}
$$
In particular the following bounds hold, with the exceptions counted separately for **each** $p,u$ on each dyad. The first three rows are uniform through the full band for fixed $\epsilon$.

| $\alpha$ | $\delta$ | Strict lower bound for $V(N)/(p/L)$ | Upper bound for the exceptional count |
|---:|---:|---:|---:|
| $.05$ | $.05\epsilon$ | $1/3$ | $Bp^{-.05\epsilon+o(1)}$ |
| $.20$ | $.20\epsilon$ | $.10$ | $Bp^{-.20\epsilon+o(1)}$ |
| $.24$ | $.24\epsilon$ | $.01$ | $Bp^{-.24\epsilon+o(1)}$ |
| $.245$ with $\epsilon=.32$ | $.0784$ | $.002$ | $Bp^{-.0784+o(1)}$ |

Consequently in the band through $P^{1.68}$ there are at most $p^{.6016+o(1)}$ possible quotients for a bad family with a specified owner $u$, including $u=3$. This improves the independent estimate in §6 of the fixed-owner note. The separate $.591$ bound in that note uses the earlier proposed upper profile.

### A uniform weighted remainder from (1)

Write $E(s)$ for the absolute discrepancy at $s$ in (1). We have $E(s)\ll pL/s$ for $s\le D$ by the trivial class count and Mertens. With $\tau$ the divisor function,
$$
 \left(\sum_{s\le D}\tau(s)^2 E(s)\right)^2
 \le\left(\sum_{s\le D}E(s)\right)\left(\sum_{s\le D}\tau(s)^4E(s)\right)
 \ll p^2 L^{1+16-A}.
$$
Indeed $\tau(s)^4\le\tau_{16}(s)$ where $\tau_j$ counts ordered products of $j$ factors. At a prime power of exponent $e$, encode the four exponents in $[0,e]$ by the counts of the subsets of coordinates reaching each of the levels $1,\ldots,e$. These 16 counts sum to $e$ and recover the exponents. Summation with reciprocal weight then costs at most $(1+L)^{16}$. In particular the weighted remainder is $o(m_I)$.

### Upper sieve for $q=(N-i)/k$

The logarithmic mass on prime bases $q\le D$ divided by $p$ is at most $\theta+o(1)$ by (1) and $\sum_{q\le D,\ q\ {\rm prime}}(\log q)/(q-1)=\log D+O(1)$. Extra powers have cost $o(1)$ after normalization by the power argument of §6 of the fixed-owner note. For $D<q\le p$ prime the cofactor $k$ lies in
$$
             (N-p)/p\le k\le N/D.
$$
Write $t=\log_p k$. Then $\theta-t\ge 2\theta-K'\ge (1-2\alpha)\epsilon-o(1)$. Discard indices $i\mid N$ at total logarithmic cost $O(L^2)$, since there are $O(L)$ indices and each supplies at most $\log N$. For remaining indices $(k,N)=1$.

Fix such a $k$. For squarefree $d$ coprime to $N$, the count of all $i\in I$ with $kd\mid N-i$ is
$$
             \frac{m_I}{\varphi(k)}g_k(d)+O(E(kd)),\qquad
             g_k(d)=\frac{\varphi(k)}{\varphi(kd)} .
$$
The function $g_k$ is multiplicative on these $d$, with $g_k(\ell)=1/\ell$ for $\ell\mid k$ and $1/(\ell-1)$ otherwise. Set $g_k(\ell)=0$ for primes dividing $N$, including 2. Apply the Selberg square to the quotient with $d\le z_k=\sqrt{D/k}$ coprime to $N$. All target primes $q>D$ survive. Put
$$
 w_k(\ell)=\frac{g_k(\ell)}{1-g_k(\ell)},\quad
 G_k(z)=\sum_{d\le z}\mu(d)^2\prod_{\ell\mid d}w_k(\ell),\quad
 S_k=\prod_\ell\frac{1-g_k(\ell)}{1-1/\ell}.
$$
The same square diagonalization as in §6 of the fixed-owner note, restricted to the allowed $d$, gives the upper bound
$$
 \frac{m_I}{\varphi(k)G_k(z_k)}
   +O\left(\sum_{\substack{d,e\le z_k\\ d,e\ {\rm squarefree}}} E(k[d,e])\right).            \tag{6}
$$
In fact the optimizing coefficients satisfy $|\lambda_d|\le1$. To see this, extend $w_k$ multiplicatively to squarefree integers coprime to $N$. The inversion formula gives
$$
 |\lambda_d|=\frac{\prod_{\ell\mid d}(1+w_k(\ell))}{G_k(z_k)}
       \sum_{\substack{j\le z_k/d,\ (j,dN)=1\\j\ {\rm squarefree}}}w_k(j).
$$
The numerator sums distinct terms $w_k(jf)$ with $f\mid d$, all included in $G_k(z_k)$. For each prime power $\ell^a\Vert s=k[d,e]$ there are at most four choices. Either $\ell$ divides neither $d$ nor $e$ and its exponent in $k$ is $a$, or it divides $d$, $e$ or both and the exponent in $k$ is $a-1$. Thus there are at most $4^{\omega(s)}\le\tau(s)^2$ choices of $k,d,e$ for $s\le D$. The **sum** over $k$ of the errors in (6) is $o(m_I)$, even with any fixed bounded weight.

Uniformly in the displayed range of $k$,
$$
              G_k(z_k)=(1+o(1))\frac{\log z_k}{S_k},\qquad
              \frac{S_k}{\varphi(k)}=\frac{\mathfrak S(Nk)}k.           \tag{7}
$$
For the first identity, factor the summand by Dirichlet convolution with $1/n$. The remaining local polynomial is $(1+w_k(\ell)X)(1-X/\ell)$. Its nonconstant coefficients have total absolute value $O(\ell^{-2})$ away from $N$ and $O(1/\ell)$ on primes dividing $N$. As in the two-dimensional argument there, their convolution coefficients have absolute sum and first absolute logarithmic moment $\ll(\log L)^C$ for some constant $C$, by treating exceptional primes up to $L^2$ with Mertens and using $\log N=O(L)$ beyond. Summing the harmonic factor gives $\log z_k/S_k+O((\log L)^C)$, uniformly a relative $o(1)$ since $S_k\ll(\log L)^C$ and $\log z_k\gg_\epsilon L$. The second identity follows at each prime from $(k,N)=1$ and the definition of $\mathfrak S$ in §6 of the fixed-owner note.

Weight (6) by $K'-t$, an upper bound for $\log_p q$, and sum over the indicated $k$. Dividing the resulting count by $p/L$ and applying (7) and the harmonic mean of $\mathfrak S(Nk)$ proved in that section gives
$$
 \frac1p\sum_{D<q\le p,\ q\ {\rm prime}}(\log q)n_b(q)
 \le 2\int_{K'-1}^{K'-\theta}\frac{K'-t}{\theta-t}\,dt+o(1)
 =2\delta+2(K'-\theta)\log\frac{2-K'-\delta}{2-K'-2\delta}+o(1).
$$
Here $2/(\theta-t)$ comes from $L/\log z_k$. The integrand has bounded variation for fixed $\epsilon$. The initial complement log mass divided by $p$ is $K'+o(1)$. Each row with a remaining prime $r>p$ contributes at most $K'\log p$ before normalization. This proves (5).

For the constants, $K'\le2-\epsilon+O(1/L)$ gives an upper bound $\log((1-\alpha)/(1-2\alpha))+o(1)$ for the logarithm. Write $c=1-2\log((1-\alpha)/(1-2\alpha))>0$. Then (5) is at least
$$
           c-\frac{c+(2-c)\delta}{K'}-o(1)
        \ \ge\ c-\frac35\left(c+(2-c)\delta_{\max}\right)-o(1)
$$
with $\delta_{\max}=\alpha/3$ in the first three cases and $.0784$ in the fourth. The checker verifies the strict margins with rational upper bounds on the logarithms. Finally $b\ll p^{.68}$ through $P^{1.68}$, so the dyadic upper bounds sum to the stated exponent. All these implications concern the shifted prime rows. They provide no pointwise estimate for the weighted pair sum $T(N,P)$.
