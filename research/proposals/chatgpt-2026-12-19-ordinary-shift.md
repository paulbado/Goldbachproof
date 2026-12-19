# One quotient shift with many disjoint realizations on ordinary heights

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Ordinary-height comparison for independent review. The exceptional heights remain open.
- **Inputs** [Four forms](chatgpt-2026-12-19-four-forms.md), [ordinary pairs](chatgpt-2026-12-19-ordinary-pairs.md), [pair mean square](chatgpt-2026-12-19-pair-mean.md), [small-part harmonic estimate](chatgpt-2026-12-19-cofactor-cdf.md) and [rank witnesses](chatgpt-2026-12-19-ordinary-core.md). The configuration is from §6 of [cofactor selection](chatgpt-2026-12-19-cofactor-selection.md). Its new sieve estimate is not needed here.
- **Checks** [Rational margins](../../scripts/ordinary_shift_20261219.py).

## 1. Result

Fix $P$ sufficiently large and $[X,2X]$ meeting the band $P^{5/3}\le N\le P^{1.68}$. Write $L=\log P$, $M=P/L$, $\rho=\varphi(N)/N$, $k=\log_P X$ clipped to $[5/3,1.68]$. Outside $O(XP^{-c})$ exceptions for an absolute $c>0$, every even height in this intersection admits **one family $C$ of more than $.202M$ genuine odd prime indices** meeting conditions 1, 3, 4 and the first inequality in condition 2 of [paired rows](chatgpt-2026-12-19-paired-rows.md). In particular all rows in $C$ are smooth and internally deficient.

For each line of the table there are $\gg\rho L^2$ different even integers $0<h<\sigma\rho L^2$ with the following property. For **each one fixed shift** $h$ there are more than $P^B$ distinct integers $b$ in that line's range such that **each** $b$ admits more than $P^S$ different starts satisfying
$$
 m=qr,\quad m+h=q'r',\quad i=N-bm\in C,\quad i'=N-b(m+h)\in C.           \tag{1}
$$
The four quotient factors are primes, with $q<r$, $q'<r'$, all above $P^z$. Put $x_b=\log_P b$.

| Line | Range of $x_b$ | $z$ | $\sigma$ | $B$ | $S$ |
|---|---|---:|---:|---:|---:|
| A | $(.0671,.0677]$ | $.777$ | $36$ | $.067$ | $.7099$ |
| B | $(.2501,.2507]$ | $.690$ | $36$ | $.250$ | $.4399$ |
| C | $[k-1.501,k-1.494)$ | $.500001$ | $2.19$ | $.0675$ | $.4325$ |

All six primes in (1) and the chosen cofactor sets can be made disjoint over **all selected shifts in all three lines**, at a given height. The products are consecutive in their respective lists of $C$. The two rows have gcd $b$ and the index gap is $bh$. Before imposing global distinctness, each selected shift has more than $5\cdot10^{-8}P/L^3$ starts spread over cofactors each carrying at least $5\cdot10^{-6}P/(bL^4)$ starts.

Thus even the full same-shift configuration of §6 of cofactor selection occurs at ordinary heights, where the excess inequality in condition 2 of paired rows **fails**. In particular an exclusion based only on that configuration and the listed preliminary multiplicities would be false. This does not address a further requirement of excess or of smoothness on every prime index.

## 2. Building the family with two reserved strips

Write $s=.500001$, $t=.999998$, $\gamma=.00002$, $\alpha=10^{-6}$. Use §§1–3 of ordinary pairs with $\eta=10^{-7}$ instead of $10^{-5}$ and mean-square tolerance $\nu=10^{-8}$. Start from all odd prime indices $i$ with at least one pair $P^s<q<r\le P^t$, $qr\le X/P^\eta$, $qr\mid N-i$. Remove indices at most $P^t$, which costs $o(M)$ and separates all index primes from the quotient primes in (1). The pair and triple count gives at least
$$
 \big(.2027-\eta/2-.000003-3\nu-32\eta-o(1)\big)M
$$
distinct initial rows, using $J(k)-2H(k)>.2027$ from ordinary pairs. Clipping $\log_P X$ changes these integrals by $o(1)$. If $X<P^{5/3}$, the mean square still applies since $X\ge P^{5/3}/2$.

At $x_b<1/2$ a representation $N-i=bqr$ with $q,r>\sqrt P$ has precisely those two large primes, and $b$ is uniquely determined. In each of strips A and B, delete all such rows unless both quotient primes exceed that line's $P^z$. The total extra cost is at most
$$
                       (.0006+2\nu+o(1))M .                         \tag{2}
$$
Indeed the mean square of the pair-mean note on a strip $l<x_b\le r_0$ gives the upper density $\int_l^{r_0}g(k-x)dx+\nu+o(1)$, with $g(v)=\log(2v-1)/v$ up to $3/2$ and $-\log(v-1)/v$ above. Each width is $.0006$ and $g\le1/2$. Throughout this proof one may enlarge or shrink the strip for $\log_P(qr)$ at both ends by $O(1/L)$ since $\log_P(N-i)=k+O(1/L)$. Thus all coefficients in each application are independent of the running $N$, and the reciprocal-measure errors are $o(1)$. Every strip lies inside $qr\le X/P^\eta$ with room to spare. A fixed finite number of tests with tolerance $\nu$ preserves a power saving in the exceptional count.

Remove the rows with the forbidden prime squares and the narrow lower prime strip as in §3 of ordinary pairs. Apply all three deletion rules there until stable, on all remaining large primes, divisors and pair complements. These removals altogether cost at most $(.000025+o(1))M$ in addition to (2). The checker leaves more than $.202M$ rows. The conclusion about deficiency and multiplicities is identical to ordinary pairs. The proof in §5 there of absence of the excess applies to every subfamily simultaneously.

## 3. A positive number of short consecutive edges in each strip

Fix a line. In each cofactor list sort the products $m=qr$ for rows of the final family $C$. For $H_0=\sigma\rho L^2$, the number of consecutive edges with gap below $H_0$ is at least the list length minus one minus $P/(bH_0)$, by summing the gaps. Since every index exceeds $P^t>b$, $(b,N)=1$. The unit losses total $o(M)$ and the span loss in units of $M$ is at most
$$
               \frac{\text{strip width}}{\sigma}+o(1)
$$
by the coprime harmonic estimate of the small-part note.

For A and B let $l,r_0$ denote the endpoints and $v=k-x$. We have $2z<v$ and $v-z<t$ with slack. The density of eligible pairs at this $v$ is
$$
                 g_z(v)=\int_z^{v/2}\frac{du}{u(v-u)}
                        =\frac1v\log\frac{v-z}{z} .
$$
It increases in the present range, since $v<3z$ and $v/(v-z)>\log((v-z)/z)$. Before the deletion rules, the available count in units of $M$ is at least $(r_0-l)g_z(5/3-r_0)-\nu-o(1)$ by the pair mean square. Such rows cannot be affected by the prime-square and lower-strip exclusions since $b<\sqrt P$ and the only two large primes are distinct and exceed $P^z$.

Only primes with exponents between $z$ and $1.68-l-z+o(1)$ can cause a prime-threshold deletion of a row in this strip. By Mertens this costs at most $\gamma\log((1.68-l-z)/z)+o(1)$ in units of $M$. The two integer-threshold rules together cost at most $2\alpha+o(1)$ even globally. Hence the number of short consecutive edges divided by $M$ is at least
$$
 (r_0-l)\big(g_z(5/3-r_0)-1/36\big)
       -\gamma\log((1.68-l-z)/z)-2\alpha-\nu-o(1).                \tag{3}
$$

For C, its interval is disjoint from both reserved strips. The full density has minimum $g_* = \min(g(1.494),g(1.501))$ on the relevant sum interval. The truncation to $(s,t]$ costs at most $.000003$ in the whole exponent square by §1 of ordinary pairs. The selected rows here also have exactly two large prime factors and survive the initial prime-square and lower-strip removals. The three deletion rules together cost at most $\gamma\log 2+2\alpha+o(1)$. We obtain the lower bound
$$
       .007(g_*-1/2.19)-.000003-\gamma\log2-2\alpha-\nu-o(1).        \tag{4}
$$
The rational checker verifies that (3) and (4) are each greater than $8\cdot10^{-7}$ for large $P$.

## 4. Many choices of the common shift

Put $Y=\rho L^2$. All gaps are even and $\rho\le1/2$, so there are at most $18Y\le9L^2$ choices in each line. For each $b,h$ discard all starts of that gap at that cofactor if their number is below $2.5\cdot10^{-6}P/(b\rho L^4)$. For a strip of width $w$ this costs at most
$$
  18Y\sum_{b\text{ in strip}}\frac{2.5\cdot10^{-6}P}{b\rho L^4}
   \le (9\cdot5\cdot10^{-6}w+o(1))M .
$$
Also discard any shift with at most $2.5\cdot10^{-8}P/(\rho L^3)$ remaining starts. The additional loss is at most $4.5\cdot10^{-7}M$. Since $w\le.007$, there remain more than $3\cdot10^{-8}M$ starts, and the thresholds imply both assertions before global distinctness in §1.

The fixed-shift estimate (1) of four forms on $[.00001,.499]$ bounds the number at a single shift by
$$
        T_h\ll \frac M Y\left(\frac h{\varphi(h)}\right)^2 .
$$
Indeed the local product there is at most $\rho^{-1}(h/\varphi(h))^2$ by inspection. This bound counts all pairs and so also applies to consecutive pairs in the subfamily. We have
$$
 \sum_{h\le36Y}\left(\frac h{\varphi(h)}\right)^4\ll Y
$$
by expansion on squarefree divisors, since the mean is bounded by a constant times $\prod_p(1+((1-1/p)^{-4}-1)/p)<\infty$. Cauchy gives $\gg Y$ surviving shifts in each line. We can retain $\gg Y$ per line with no shift repeated between lines by choosing a sufficiently small common fraction successively.

Each cofactor has at most $1+P/b$ starts. Thus for each retained shift the number of contributing cofactors is $\gg P^{x_{\min}}/L^3$, where $x_{\min}$ is the strip's lower endpoint. This exceeds $L^2(P^B+1)$ by an unbounded factor. Choose $\lfloor P^B\rfloor+1$ cofactors for each shift, with disjoint cofactor sets.

Seek $\lfloor P^S\rfloor+1$ starts per chosen cofactor. Process lines in the order C, B, A, increasing in $B+S$. Within an edge the four quotient primes are distinct because any prime shared between $m$ and $m+h$ would divide $h<\sqrt P$. At each step there are $O(L^2 P^{B+S})$ previously used quotient primes, including those from earlier lines. A prime below $P^z$ cannot occur, and any other used prime excludes at most
$$
            2\big(1+P/(bP^z)\big)\ll P^{1-z}/b
$$
starts at a given $b$ by the length of the interval for $m$, since $z+x_{\max}<1$. All three lines have $B+S<z$. The total excluded is $o(P/(bL^4))$, so greedy selection succeeds. Each used index determines its unique large pair, and therefore could only recur if a quotient prime recurred. The index primes are larger than all the quotient primes. Finally $(m,m+h)=1$ gives the exact gcd of the two rows.

## 5. The same numerical shift at different heights

Suppose $P^{5/3}\le X$ with $2X\le P^{1.68}$. For each line there are $\gg L^2$ different numerical values of $h$ each working at $\gg X$ even heights. For prime $P$ there are also $\gg L^2$ values each working at $\gg X/L$ even heights having smooth witnesses at every smaller prime rank. The assertions concern fixed $P,X$. The family, cofactors and starts can depend on the height. Global distinctness in §4 is within each height.

For the first assertion, a positive proportion of heights have $\rho\gg1$ by the bounded mean of $\sum_{q\mid N}1/q$ over primes $q$, using $-\log\rho\le2\sum_{q\mid N}1/q$. The exceptional set costs $o(X)$. Counting the resulting incidences between $\gg X$ heights and $O(L^2)$ possible shifts, with $\gg L^2$ choices per height, proves the assertion.

For the second assertion, let $p$ be the predecessor prime of $P$. The rank-witness theorem of ordinary core gives a set $\mathcal W$ of $\gg X/L$ even heights having smooth witnesses at every smaller prime rank. Each such height satisfies $N\equiv j\bmod p$ for some prime $j\le p$, from the witness at $p$. Thus $|\mathcal W|\ll X/L$. For any prime $q\le P^{1/2}$, the Chinese remainder theorem gives
$$
 \#\{N\in\mathcal W:q\mid N\}
 \ll \frac{P}{L}\left(\frac X{pq}+1\right)\ll\frac X{qL},
$$
since $p\asymp P$ and $pq\le X$. Larger primes contribute $o(1)$ to the reciprocal sum per height, by the bounded number of such factors. Consequently
$$
        \sum_{N\in\mathcal W}\sum_{q\mid N,\ q\ {\rm prime}}\frac1q
                         \ll X/L .
$$
A positive proportion of $\mathcal W$ has $\rho\gg1$. The exceptional set costs $o(X/L)$ here as well. The same incidence argument proves the second assertion. Counting ordered triples of shifts likewise yields $\gg L^6$ triples each working at $\gg X/L$ heights in $\mathcal W$, one shift per line. No constancy of $h$ as $P$ increases is asserted.
