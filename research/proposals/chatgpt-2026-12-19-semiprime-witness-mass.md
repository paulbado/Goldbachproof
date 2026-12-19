# How much of the two-factor count can come from semiprime indices?

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base** 5b0963c4bd99efce08e6a188990b599e9b2091c4 on the review branch
- **Task ID** Issue #1, Williamson, Wall II
- **Status** Proposed estimates for review. No individual exclusion of restricted support.
- **Checks** [Rational bounds and exact finite identities](../../scripts/semiprime_witness_mass_20261219.py)

Write $P^{5/3}\le N\le P^2$ with $N$ even, $L=\log P$, $M=P/L$, $K=\log_P N$, $m=\log 9$. Fix the set
$$
 S=\{i=pr\le P:P^{1/10}<p<r,\ p,r\text{ prime}\}.
$$
Let $B_2(N)$ count $i\in S$ with $(i,N)=1$ and $P^+(N-i)>P$, and let $B_1(N)$ do the same for prime indices $P^{1/10}<i\le P$. These are factors of the **index**. There is no restriction here on how many prime factors $N-i$ has.

The [initial count](chatgpt-2026-12-19-semiprime-indices.md) gives $B_1+B_2>.30M$. The [revised calculation](chatgpt-2026-12-19-combined-levels.md) proposes $B_1+B_2>.339M$. Both are lower bounds.

## Conclusions

1. For $c=6/5$ and fixed $P$, let $B_{2,c}$ impose also $P^+(N-i)\le P^c$. Except at $O(P^{7/5}\log P)$ heights in the whole band,
$$
              B_{2,c}>.40060M,\qquad B_2>1.01582M.                  \tag{1}
$$
The short-band result uses just the prime number theorem, Mertens and the additive large sieve. The longer result also uses the elementary argument of [collisions](chatgpt-2026-12-19-collisions.md), repeated below. Neither uses the proposed estimates on restricted support.
2. For $P^{5/3}\le X<2X\le P^2$ with $k=\log_P X$, the mean of $B_2/M$ over even heights in $[X,2X]$ is $m\log k+o(1)$, at least $1.12239$ for sufficiently large $P$.
3. At **each** height with all odd prime rows $P$-smooth, the logarithmic lower bound behind the revised calculation implies $B_2>.3425 M$, improving to $>.3431M$ through $K=1.68$. This part assumes the revised analytic inputs. It does not transfer (1) to the exceptional set.

In particular, bounding the raw count $B_2$ by $.30 M$ or $.339 M$ at every even height is impossible. Estimating $B_2$ from above at the much smaller class of putative counterexamples is a different question.

## 1. Cardinality and the short band

Write $s=|S|$. The prime number theorem and partial summation give
$$
 s=\sum_{P^{.1}<p\le \sqrt P}(\pi(P/p)-\pi(p))
   =\left(\int_{.1}^{.5}\frac{du}{u(1-u)}+o(1)\right)M=(m+o(1))M .
$$
At most $O(P^{.9})$ indices are lost to $(i,N)>1$, since only $O(1)$ primes above $P^{.1}$ can divide $N$. We initially ignore this restriction. Let $c_q(a)=\#\{i\in S:i\equiv a\bmod q\}$ and $R_q(a)=c_q(a)-s/q$. For $q>P$, a prime, each residue occurs at most once and
$$
 R_q(N)=\sum_{h=1}^{q-1} b_{q,h} e(hN/q),\quad
 b_{q,h}=\frac1q\sum_{i\in S}e(-hi/q),\qquad
 \sum_{h=1}^{q-1}|b_{q,h}|^2=s/q-s^2/q^2 .
$$
Here $e(x)=\exp(2\pi\mathrm{i}x)$. For $P<q\le P^c$ the nonzero frequencies are distinct and $P^{-2c}$-separated on the circle. We use the additive large sieve and its dual in the standard form of Montgomery and Vaughan, *The large sieve*, Mathematika 20 (1973), 119–134. For fixed coefficients $|w_q|\le 2$ the dual additive large sieve gives
$$
 \sum_{1\le N\le P^2}
 \left|\sum_{P<q\le P^c} w_q R_q(N)\right|^2
 \ll (P^2+P^{2c})s\sum_{P<q\le P^c}1/q \ll P^{2c}M .              \tag{2}
$$
With $w_q=1$ and $w_q=\log_P q$, respectively, the sums with $c_q(N)$ instead of $R_q(N)$ equal
$$
 s\log c+O(\varepsilon M)+o(M),\qquad s(c-1)+O(\varepsilon M)+o(M) .  \tag{3}
$$
For each fixed $\varepsilon>0$ the number of exceptions is $O_\varepsilon(P^{2c-1}L)$ by Chebyshev. In our band, $N-i<P^2$ has at most one prime divisor above $P$, and that prime occurs to exponent one. Hence the first sum counts the desired indices without repetition. Since $m\log c>.4006014$, taking a sufficiently small fixed $\varepsilon$ proves the first claim of (1).

## 2. The full count from the logarithm of the complement

We claim that except on $O_\varepsilon(P L^2)$ heights,
$$
 \sum_{i\in S}\sum_{q\le P}v_q(N-i)\log_P q
                   =s+O(\varepsilon M)+o(M).                         \tag{4}
$$
It suffices to work on the specified band. We give the estimates also for the smallest primes to make clear that no distribution theorem on products of two primes is required for this claim.

**Small primes and extra powers.** Put $Y=L^6$. Take the collection of prime powers $a=q^j\le P^{.05}$ with either $j\ge2$ or $q\le Y$, and weights $w(a)=\log q$. Its divisor sum $F(n)=\sum_{a\mid n} w(a)$, restricted to this collection, satisfies
$$
 \sum_{1\le i\le P} F(N-i)^2
 \ll P\sum_{a,b} w(a)w(b)/[a,b]\ll P(1+\log Y)^2 .
$$
Indeed $[a,b]\le P^{.1}$. For different bases the reciprocal sum factors, and $\sum_a w(a)/a\ll1+\log Y$. For equal bases the term with maximum exponent one costs $\sum_{q\le Y}\log^2 q/q\ll(1+\log Y)^2$, and the remaining terms cost $O(\sum_q\log^2 q/q^2)$. Cauchy on $S$ gives $o(P)$ before division by $L$.

For $q\le P^{.025}$ retain the first power exceeding $P^{.05}$, affecting $O(P^{.025}(1+P^{.95}))$ rows. For $P^{.025}<q\le P^{2/3}$ count squares by $O(P^{.975}+P^{2/3})$. For $q>P^{2/3}$ and $q^2\mid N-i$, write $N-i=bq^2$ with $b\le P^{2/3}$. Spacing at fixed $b$ gives $O(1+P^{1/3}/b)$ possibilities. These sets have size $o(M)$ and each row has bounded normalized log mass.

**Primes between $Y$ and $\sqrt P$.** On a block $Q<q\le 2Q$ truncated to this range, the direct additive large sieve applied to the indicator of $S$ gives
$$
 \sum_q(\log q)\sum_{r\bmod q}|R_q(r)|^2
 \ll \frac{L}{Q}(P+4Q^2)s\ll P^2/Q .
$$
For any set of $H$ distinct heights, write $h_q(r)$ for its residue counts. By the product of the distinct prime divisors of a nonzero height difference,
$$
 \sum_q(\log q)\sum_r h_q(r)^2\ll HQ+H^2 L.
$$
Cauchy now bounds the sum over these heights of $P^{-1}\sum_q(\log q)|R_q(N)|$ by $O(\sqrt H+H\sqrt{L/Q})$ on the block. Summing geometrically spaced blocks gives $O(L\sqrt H+H\sqrt{L/Y})$. Heights with this normalized discrepancy above $\varepsilon$ thus number $O_\varepsilon(L^2)$.

**Primes from $\sqrt P$ to $P$.** On each dyadic block, now $Q\ge\sqrt P/2$, the same direct large sieve gives
$$
 \sum_q\sum_{h=1}^{q-1}|b_{q,h}|^2\ll (P+4Q^2)s/Q^2\ll s.
$$
Applying the dual sieve at once to all these frequencies, now separated by $P^{-2}$, bounds the squared norm of $\sum_q(\log_P q)R_q(N)$ on the heights by $O(P^2 Ls)$. The exception count at threshold $\varepsilon M$ is $O_\varepsilon(P L^2)$. Combining the blocks with $\sum_{Y<q\le P}\log_P q/q=1+o(1)$ gives (4).

Finally $\sum_{i\in S}\log_P(N-i)=Ks+o(M)$ uniformly. Subtract (4) and the second sum in (3). Every remaining prime above $P^c$ carries weight at most $K$. Adding back the **count** in the short band proves
$$
 \frac{B_2(N)}{M}\ge m\left(\log c+1-\frac cK\right)-O(\varepsilon)-o(1).
$$
The minimum at $5/3$ exceeds $1.0158242$. This proves (1) by fixing $\varepsilon$ small. As a byproduct the same proof applies to other fixed sets of indices of comparable size before the coprimality deletion.


## 3. An elementary average

For a fixed $i\in S$ and $P<q\le 2X$ prime, the number of even $N$ in $[X,2X]$ with $q\mid N-i$ is $X/(2q)+O(1)$ by the Chinese remainder theorem. There is no multiple-counting of the same $(N,i)$. On dividing by the number of even heights, the total error per index is $O(\pi(2X)/X)=o(1)$. The main term per index is
$$
 \sum_{P<q\le 2X} 1/q=\log k+o(1).
$$
Removing $(i,N)>1$ costs $O(P^{.9})$ per height as above. The resulting mean is $(m\log k+o(1))M$. This argument alone already disproves the proposed small uniform upper bound for the semiprime contribution.

## 4. At a fixed hypothetical failure

Here alone use the inputs of [combined levels](chatgpt-2026-12-19-combined-levels.md), retaining the logarithmic mass before the division by $K$. If all odd prime indices have $P$-smooth complements, the witnesses of that note are exactly the semiprime witnesses considered here. For each such $i$ write $N-i=b_i q_i$ with $q_i>P$ prime, and let $x=B_2(N)/M$. Then
$$
 .339297 K \le \frac1M\sum_i\log_P q_i+o(1)
      \le K x-\frac1M\sum_i\log_P b_i+o(1).                          \tag{5}
$$
The lower constant is from the integer checker of that note. The cell bound uses the lower corner of $K$ in the mixed mass and its upper corner in the division.

For $0\le u\le .10$ one has
$$
 \frac1M\#\{i\text{ a witness}: b_i\le P^u\}
                    \le -2m\log(1-2u)+o(1).                         \tag{6}
$$
Indeed $b_i$ is then the entire part of $N-i$ on primes through $\sqrt P$ and $(b_i,N)=1$. Apply the Selberg square in [small parts](chatgpt-2026-12-19-cofactor-cdf.md), §§1–2, with indices $S$. It uses only the progression remainder up to $P^{1/2-\eta}$, with reduced residue $N$ and main term $s/\varphi(d)$ instead of $\operatorname{li}(P)/\varphi(d)$. Here are details justifying this replacement.

For any fixed $A$ the sum of the maximum reduced residue errors for $S$ up to that level is $O_{A,\eta}(P/L^A)$. Apply [the convolution form of Bombieri–Vinogradov, Theorem 16](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/) to rectangles of the two prime variables. Partition each variable, starting at $P^{.1}$, into intervals with ratio $1+L^{-C}$, with $C>A+5$, and keep whole rectangles below $pr=P$ in the full symmetric range, with coefficient $1/2$. Both lengths in the theorem (upper endpoints) exceed $P^{.1}$ and their product is at most $P$. The prime indicator on an interval satisfies Siegel–Walfisz by subtraction, including the auxiliary coprimality restriction which removes $O(L)$ primes. The power of the logarithm can be chosen after the number of boxes is known. The product-boundary loss lies in an interval of length $O(P/L^C)$ with multiplicity at most two. Its error summed over moduli is $O(PL^{1-C}+P^{1/2})$.

This symmetric weighting eliminates any boundary at $p=r$. Delete the diagonal squares from the symmetric sum. There are at most $\sqrt P$ such products, hence their total progression error is $O(P^{1-\eta})$. Replacing the reduced average by $s/\varphi(d)$ costs $O(P^{.9}L)$ in total since $d$ has at most five prime factors above $P^{.1}$. Finally the divisor-weighted remainder follows by Cauchy as in the small-part note, using the trivial bound $O(P/d)$ for each progression error. This proves (6), uniformly by monotonicity and continuity.

To prove either threshold, let $x_0$ denote the proposed upper value of $x$ and assume $x\le x_0$. For $u_x=(1-e^{-x/(2m)})/2<.10$, integration of the complementary cumulative count gives
$$
 \frac1M\sum_i\log_P b_i
 \ge\int_0^{u_x}\big(x+2m\log(1-2u)\big)\,du-o(1)
 = x/2-m(1-e^{-x/(2m)})-o(1).
$$
Consequently (5) requires
$$
 .339297 \le x-\frac{x/2-m(1-e^{-x/(2m)})}{K}+o(1).
$$
The right side without the error is increasing in $x$ and $K$. At $(x_0,K_{\max})=(.3425,2)$ and $(.3431,1.68)$ it is strictly below $.339297$, as certified by the script. These are necessary lower bounds only. The average in §3 explains why the mere availability of this many semiprime witnesses cannot settle the prime case.

