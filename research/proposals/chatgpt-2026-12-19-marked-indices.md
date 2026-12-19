# A positive excess on composite indices with at least three prime factors

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Analytic reduction for independent review. Pointwise exclusion remains open.
- **Inputs** [Semiprime indices](chatgpt-2026-12-19-semiprime-indices.md) §§2–3, [rough-number recurrence](chatgpt-2026-12-19-large-factor-indices.md) §3, and the classical upper and lower [linear sieve](https://ford126.web.illinois.edu/Sieve_methods_notes_part6.pdf).
- **Checks** [Integer bounds, including the discarded tail](../../scripts/marked_indices_20261219.py).

## 1. Result

Let $N=P^K$ be even, $5/3\le K\le2$, $L=\log P$, $M=P/L$. The letters $p,q,r,\ell$ denote primes. Set $t_q=\log_P q$, take $P^-(1)=+\infty$, and count prime factors with multiplicity in $\Omega$. The mass to be detected is
$$
 W=\frac1M\sum_{2<\ell\le P}\ \sum_{q>P,\ q\mid N-\ell} t_q.
$$
If $W$ is bounded below by a positive constant, at least $(W/K)M$ prime indices have a prime divisor above $P$ in their complement.

For $1/2<t\le1$, round $K$ and $t$ up to the right ends $k/600$ and $j/2000$ of their cells, using $k=1001$ at $K=5/3$. Put
$$
 d=\max\left(1-\frac j{2000},
        \frac{5-k/600-2j/2000}{6}\right),\quad Z=P^{d/7}.
$$
This is the absolute completion level at the corner. Use the exact rational value in the tests. The floor in the checker only bounds a cost. In particular $1/6\le d\le1/2$.

For a row $i$ with $P^{.99}<i\le P$, count **one mark** for each distinct prime $p\mid i$ with $Z<p\le P^y$ such that, with $u=\log_P p$,
$$
                        P^{z(u)}<P^-(i/p)<p .                     \tag{1}
$$
Use zero marks off the specified index range. There are two choices.

| Weight | $y$ | $z(u)$ | Additional restriction |
|---|---:|---:|---|
| $B(i;K,t)$ | $.99d$ | $(d-u)/6$ | none |
| $B_{11}(i;K,t)$ | $d-.045$ | $\max(.011,(d-u)/6)$ | $\Omega(i)\le11$ |

Both weights vanish on all prime and semiprime indices. In fact $r=P^-(i/p)<p$ gives $pr<p^2\le P^{.99}<i$, so $i=prm$ with $m>1$. Every factor of $i$ exceeds $P^{1/3600}$ for the first test and $P^{.011}$ for the second. Each weight is nonnegative and at most $42$.

For either weight form the **excess** over the reciprocal-density prediction
$$
 \mathcal X(B)=\frac1M\sum_{\sqrt P<q\le P} t_q
       \sum_{i\le P}B(i;K,t_q)\left(\mathbf1_{q\mid N-i}-1/q\right).
$$

**Proposition.** Uniformly at every such $N$ and all sufficiently large $P$,
$$
 \boxed{\quad W+\mathcal X(B)>.241,\qquad
                 W+\mathcal X(B_{11})>.036 .\quad}                 \tag{2}
$$
The second lower bound is $.021$ if the tail is estimated by the trivial full log weight. Both comparisons have strict limiting margins. For instance, $\mathcal X(B_{11})\le.036+o(1)$ would give a positive proportion of prime witnesses. This upper estimate is open.

At a counterexample all of (2) and the [earlier deficit test](chatgpt-2026-12-19-composite-log.md) must hold at the same $N$. The earlier statistic has the opposite sign and uses indices with two or three factors. The new one counts particular incidences with at least three factors. The sets can overlap on triples, so adding the conclusions does not by itself give a contradiction.

## 2. An identity using the least prime factor

First omit the restriction $\Omega(i)\le11$ from the second weight. Write $\widetilde B$ for either untruncated weight. Keep the same definition on all positive indices through $P$ temporarily. Put $S_a(i)=\mathbf1_{P^-(i)>P^a}$. There is an exact identity
$$
 S_y(i)=S_{d/7}(i)
        -\sum_{\substack{P^{d/7}<p\le P^y\\p\mid i}} S_{z(u)}(i/p)
        +\widetilde B(i;K,t).                                    \tag{3}
$$
Indeed $z(u)\le d/7<u$. The difference between the middle sum and the marks is one precisely if the least prime factor of $i$ is in $(Z,P^y]$. The inequality $P^-(i/p)\ge p$ permits a repetition of that least prime. Only distinct $p$ are summed. Restoring the lower bound $i>P^{.99}$ on the marks costs $o(M)$ in log mass since the number of marks is bounded and the total actual plus reference weight per index is $O(1)$.

For a fixed $t$ cell $I$ use
$$
 \Delta_I(H)=\frac1M\sum_{t_q\in I}t_q
                 \sum_{i\le P}H(i)(\mathbf1_{q\mid N-i}-1/q).
$$
We next bound from above the centered contribution of the first two terms on the right of (3).

## 3. Conditional sifting at the absolute level

Let $\rho$ be the Dickman function, equal to one through $1$ on the nonnegative axis and satisfying $x\rho'(x)=-\rho(x-1)$ for $x>1$. Write $G(s)=2\rho(s-1)$ for $s\ge1$. The upper minus lower linear sieve functions satisfy
$$
                 s e^{-\gamma}(F(s)-f(s))=G(s).
$$
Both sides equal two through $s=2$, and for $s>2$ the derivative is the negative of the value at $s-1$ divided by $s-1$, by the delay equations.

On each cell truncated at $t\le1-\tau$ for fixed $\tau>0$, write $|I|$ for the resulting length. For either untruncated weight, (3) gives
$$
 \Delta_I(S_y)\le \Delta_I(\widetilde B)+|I|\,J(d)+o(1),
 \quad J(d)=\frac{G(7)}d+
       \int_{d/7}^y\frac{G((d-u)/z(u))}{d-u}\frac{du}{u}.          \tag{4}
$$
Here is the justification for conditioning on a prime factor of the **index**.

On the integers $i\le P$ compare the two nonnegative sequences
$$
 A_i=\sum_{t_q\in I}t_q\mathbf1_{q\mid N-i},\qquad
 A_i^0=\sum_{t_q\in I}t_q/q .
$$
For $a\le P^{d-\eta}$, with arbitrarily small fixed $\eta>0$, they have the same continuous main term $P A_1^0/a$ on $a\mid i$. The sum of absolute remainders over $a$ is $o(M)$, also with a divisor-bounded weight, by the absolute calculation in §3 of [semiprime indices](chatgpt-2026-12-19-semiprime-indices.md). To specify the application, use the combined sequence over $q$ before taking absolute values over $a$. On a dyad $Q=P^{t'}$ inside the cell, arbitrary signs on $a$ are allowed. Here $a<q$ and on all multiples $i=ah$ the class is $h\equiv N\bar a\bmod q$. In Poisson summation one uses $N$ in place of $N/2$ with no parity factor. If the elementary level $1-t'$ suffices, the trivial total error costs $O(P^{1-\eta}L)$ up to divisor losses. Otherwise the nonzero determinant exponent in the squared normalized error is at most $3(d-\eta)+t'+(K-5)/2\le-3\eta$. The diagonal saves by $t'\le1-\tau$.

For a sharp endpoint, a compactly supported smooth approximation equal to one on $[P^{-\xi},1-P^{-\xi}]$ and zero outside $(0,1)$ has derivatives $O_j(P^{j\xi})$. The absolute calculation still saves a power by choosing $\xi$ sufficiently small after $\eta,\tau$, increasing the Fourier truncation by $P^{2\xi}$ and allowing $P^{O(\xi)}$ losses in separation. Removing the two boundary strips costs $O(P^{1-\xi+o(1)})$ in summed divisor counts since $A_i\le2$ and each $i$ has $P^{o(1)}$ divisors. The integrated main-term change costs the same up to logarithms. The reference sequence alone has bounded error per divisor. This proves the claimed remainder bound for the two sequences.

Apply the upper sieve to one sequence and the lower to the other, reversing the order whenever needed. Only the absolute divisor estimate is imported from the semiprime note. Use the full linear sieve functions at the displayed cutoffs here, including ratios above five, without the cutoff adjustment used there for an upper bound alone. For $S_{d/7}$, Mertens and the gap of the two functions give $G(7)/d$ times $|I|$ in the limit $\eta\downarrow0$. For each $p$ separately use the two sequences on $m=i/p$, with main term $P A_1^0/p$, sieve cutoff $P^{z(u)}$ and level $P^{d-\eta}/p$. The density on $e\mid m$ is $1/e$. The remainders sum over $a=pe\le P^{d-\eta}$. Even with all the $p$ together the multiplicity is bounded since $p>P^{1/42}$. The ratio $(d-\eta-u)/z(u)$ stays in a compact subinterval of $(1,\infty)$ for small $\eta$. The constants and vanishing sieve errors are uniform, and $\sum_p 1/p$ here is bounded. Summing the limiting gap over $p$ gives the integral by Mertens. In both applications $A_1^0=|I|+o(1)$. This proves (4) without assuming a distribution law for the composite indices.

The deletion at $t=1$ may be restored after the limit. The prime-index contribution in the terminal strip is $O(\tau)+o(1)$ in units $M$ by the terminal calculation of the semiprime note. For marks use just nonnegativity of the actual mass and the $O(\tau)+o(1)$ reference bound, since marks have bounded multiplicity on a set of $O(M)$ rough indices. These observations suffice for the lower bound below.

## 4. Comparison with the prime rows

Use $R_1(x)=\mathbf1_{x\ge1}$ and, for $j\ge2$, set $R_j(x)=0$ below $j$ and $R_j(x)=\int_{j-1}^{x-1}R_{j-1}(v)\,dv/v$ otherwise. Write $R(x)=\sum_{j\ge1}R_j(x)$. The ordinary number of indices with $P^-(i)>P^y$ is $(R(1/y)+o(1))M$. This is the usual rough-number count by multiplicity, proved in §3 of the large-factor note. It includes at most a negligible extra index one.

The actual mass on the left of (4) includes all prime indices exceeding $P^{.495}$. In the full interval $1/2<t\le1$ these contribute $(K-1/2-W+o(1))M$ by §2 of the semiprime note. This uses Bombieri–Vinogradov for the part through the square root and the negligible higher powers. Summing (4) and subtracting the ordinary reference therefore gives
$$
 W+\mathcal X(\widetilde B)\ \ge\
 K-\tfrac12-\frac1{2000}\sum_{j=1001}^{2000}
       \{R(1/y)+J(d)\}-o(1).                                     \tag{5}
$$
In this sum $d,y$ use the height cell and the indicated $j$.

For the first test $J(d)=(G(7)+G(6)\log594)/d$. For the second use the upper bound
$$
 J(d)\le \frac{G(7)+4.2G(6)}d+
       \int_{.045}^{.066}\frac{G(v/.011)}{v(d-v)}\,dv.              \tag{6}
$$
Indeed the constant-$G(6)$ part over the whole interval gives a logarithm $\log(6(d-.045)/.045)<4.2$. Where the cutoff $.011$ is active put $v=d-u$ and add that part without subtracting the overlap. All displayed upper costs decrease with $d$.

## 5. Restricting the second test to at most eleven factors

Write $K_+=k/600$ and $d_0=(3-K_+)/6$. In the second test every mark deleted by the restriction $\Omega(i)\le11$ has $i=pm$ where
$$
 d_0/7<u\le .455,\qquad P^-(m)>P^{c(u)},\qquad
 c(u)=\max(.011,(d_0-u)/6),\qquad \Omega(m)\ge11 .
$$
This is one common enlargement over **all** cells in $t$. Thus a given pair $(p,m)$ incurs at most $K$ units of actual log mass over all $q$. The reciprocal term only reduces the loss. The ordinary number of pairs in this enlargement divided by $M$ tends to
$$
 H(K_+)=\int_{d_0/7}^{.455}
       \sum_{j\ge11}R_j\left(\frac{1-u}{c(u)}\right)
                        \frac{du}{u(1-u)}.                        \tag{7}
$$
To see this, apply the rough-number count on $m\le P/p$ with threshold exponent $c(u)/(1-u)$ relative to $P/p$, then sum over $p$ with reciprocal prime measure. The arguments range over a compact subset of $(1,92)$, with continuous tail function. Uniformity follows by bracketing the exponent by a fixed fine mesh and then shrinking that mesh. This proves that $K_+H(K_+)+o(1)$ suffices as a deduction in (5).

One can replace $K_+$ in the deduction by $K_+-1/2$. Here are details of the additional subtraction. On the full enlarged set of pairs in (7), the total log mass from $q\le\sqrt P$ is at least $(1/2-o(1))$ times the number of pairs, up to $o(M)$. For a lower bound first keep only $P^\delta<q\le P^{1/2-\delta}$ with $q\nmid N$. In a fixed small cell for $u$ impose the largest $c(u)$ on that cell for all $m$, so the retained set is a subset. Split each of $p,m$ into multiplicative intervals of fixed relative width at most $\epsilon$ and keep whole rectangles with $pm\le P$. The discarded boundary costs $O(\epsilon M)+o_\epsilon(M)$ pairs. Indeed for each $p$ it restricts $m$ to an interval of length $O(\epsilon P/p)$ near $P/p$, and the ordinary upper sieve for $P^{.011}$-rough integers gives $O(\epsilon P/(pL))+O(P^{.1})$ there, with the interval coefficient uniform in $\epsilon$. The reciprocal prime sum over this range is bounded.

Discard $pm<P/L^2$ up to one layer of boundary rectangles at negligible cost, since each product has at most $42$ choices of $p$. On each retained rectangle the prime indicator in $p$ and the roughness and multiplicity indicator in $m$ are independent bounded coefficients. Both lengths exceed a fixed power of $P$, since $p>P^{1/42}$ and $m\gg P^{.545}/L^2$. For $q\asymp Q$ prime, the nonprincipal contribution is bounded by
$$
 \ll \frac{\sqrt{(Q^2+U)(Q^2+V)UV}}{Q},
$$
where $U,V$ are the two dyadic scales. This is (3) of the semiprime note by Cauchy and the multiplicative large sieve, with a fixed power saving since $UV\ll P$. There are only logarithmically many blocks to fixed powers. Replacing the principal term by the reciprocal density costs $o(M)$ since each $pm$ has at most $1/\delta$ prime divisors above $P^\delta$ and $1/(q-1)-1/q\ll q^{-2}$. The omitted primes dividing $N$ have negligible reciprocal measure in this range. The retained prime sum therefore contributes $1/2-2\delta+o(1)$ per pair on average. Let the fixed mesh, $\epsilon$ and $\delta$ tend to zero after the limit in $P$. This proves the subtraction on the enlargement. All the marked moduli have $q>\sqrt P$, so the actual loss on those moduli is at most $(K_+-1/2)H(K_+)+o(1)$ in units $M$.

## 6. Numerical enclosure

The script uses $K_+-1/600$ for the positive height term of (5). It rounds $d$ down to a multiple of $1/12000$ only in the decreasing upper costs in (5) and (6). The argument in (7) uses $d_0$ exactly. With a mesh of width $1/3000$, the recurrence for $R_j$ uses its previous function at the right endpoint and $1/v$ at the left. For the Dickman upper values use $v\rho(v)=\int_{v-1}^v\rho(w)\,dw$ and left rectangles. This identity follows by differentiation for $v>1$ and holds at one. The function is positive and decreasing beyond one by this identity and its differential equation.

For (6) the numerator is evaluated at the lower endpoint of $v$ with its argument rounded down. Use the smaller value of each denominator factor separately. For (7) the first cell may be enlarged to the left, $1-u$ in the argument is bounded from above and $c(u)$ from below. The argument is rounded up. The two reciprocal factors are bounded separately. Integer arithmetic rounds outwards at scale $10^{13}$.

| Comparison | Minimum certified lower bound, rounded down |
|---|---:|
| First test | $.241839$ |
| Second test, trivial tail cost | $.021954$ |
| Second test, small prime subtraction | $.036117$ |

The three minima of these enclosures occur in the first height cell. The script also checks (3) on finite examples with repetitions. The estimates concern the given height without averaging it, but still leave a positive excess on composite indices as a possible explanation of missing prime witnesses.
