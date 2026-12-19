# A smooth law below four, a composite extension and a marked index test

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 4f4cecac1c777b1546984be3714b102cb1546784 on the review branch
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Continuous probability model at the endpoint. No claim for integer rows.
- **Check** [Directed integer enclosures](../../scripts/capped_law_20261219.py)

Fix $K=5/3$. There is a law on partitions of $K$ with all parts below one, all ordered factorial intensities equal to one through selected total $1/2$, and likelihood relative to the [ordinary law](chatgpt-2026-12-19-planted-part.md) bounded by $3.89$. Thus a cap of four on likelihood alone would leave room for a smooth law. Section 2 gives an extension to composite labels meeting both rough sieve inequalities through level $1/2$. Section 3 excludes this extension on actual rows using one marked divisor of the index.

## 1. The prime-index law

Write $\rho$ for Dickman's function, $a=1/2$, $b=.76$, $g=1.55$ and
$$
 c=\frac{1-g\rho(2K-1)}{\log((K-b)/(K-1))}.
$$
Under the ordinary law of total $T$, the probability of no part above $a$ is $\rho(2T)$. Indeed the first uniform draw gives the integral equation $T p(T)=\int_{(T-a)_+}^{T}p(u)\,du$, with $p=1$ through $a$. More generally, upon specifying an ordered tuple with total $z$, the residual law is ordinary of total $T-z$. This follows by testing all further factorial moments using the unit densities from planted part §2. Above each fixed positive cutoff these moments determine the law by bounded cardinality.

Let $h$ be the sum of parts at most $a$. Give likelihood $g$ when there are no larger parts, and $c$ when there is exactly one larger part and $b<h<1$. For $0<h<a$ and all parts below one give likelihood $V(h)/J(K-h)$, where
$$
 V(z)=g\,\frac{\rho(2(K-z)-1)}{K-z}
       +c\int_{\max(b,z+a)}^1\frac{dt}{(K-t)(t-z)} .
$$
Here $J(s)$ is the sum of the two- and three-part convolution densities of $du/u$ on $(a,1)$ at total $s$, divided by the respective factorials. Give likelihood zero in all other cases.

For prescribed small parts of total $0\le z\le a$, the resulting factorial density, with the empty selection meaning total mass, is
$$
 g\rho(2(K-z))+c\int_b^1\frac{\rho(2(t-z))}{K-t}\,dt
                     +\int_z^a V(h)\,dh .
$$
Indeed, for the last term the residual small mass $h-z$ is below $a$, so no further restriction is needed there. The unordered large parts have total $K-h$ and density $J(K-h)$ against $dh$. The expression is one at $z=a$ by the choice of $c$. Its derivative vanishes by Dickman's equation and the formula for $V$, proving normalization and all claimed identities.

For $s=K-z$, $w=(s-3/2)_+$ we have
$$
 J(s)\ge \frac1s\log\frac{\min(1,s-a)}{\max(a,s-1)}
                 +\frac23 w^2(1-2w).
$$
The logarithm gives the two-part term after division by $s$. For the three-part term integrate $\log(1+2v)/(3(1+v)(a+w-v))$ on $0<v<w$. The integrand is at least $4v(1-2w)/3$ by $\log(1+2v)\ge 2v(1-v)$, $(1+v)^{-1}\ge1-v$ and $(a+w-v)^{-1}\ge2(1-2w+2v)$.

With $p=\max(b,z+a)$ the integral in $V$ times $s$ is $\log((1-z)(K-p)/((K-1)(p-z)))$. The checker bounds $sV(z)$ from above and $sJ(s)$ from below on cells of width $1/12000$ using monotone endpoints on each factor. It uses rectangle bounds at mesh $1/60000$ for logarithms and $\rho(y)=1-\log y+\int_2^{\max(2,y)}\log(v-1)\,dv/v$ on $1\le y\le7/3$. This gives $2.36<c<2.37$ and $V(z)/J(s)<3.89$ throughout.

## 2. Every nested roughness cutoff through level one half

Use the [index labels and notation of the affine pool](chatgpt-2026-12-19-affine-pool.md). Denote the preceding likelihood by $L$, and write $P_*=L P_0$ for the prime-index law relative to the ordinary law. Take $x_0=7$ and
$$
     A(x)=\sum_{j=2}^5 R_j(x),\qquad C_0=A(7)>2.89 .
$$
For every composite index label with two through five parts, all above $1/7$, take the law $(1+C_0-L)P_0/C_0$. For all other composite labels take the ordinary law. Nonnegativity follows from the bound in §1. The rough mass is $R(x)=\sum_j R_j(x)$. For $x\le7$ the only possible term beyond multiplicity five, up to null boundaries, is $R_6$. Its simplex integral in the five variables above one has integrand at most $1/5!$ and volume at most $1/5!$. The checker uses just $R_6\le1/120$ and the directed trapezoids of [signed pair deficits](chatgpt-2026-12-19-signed-pair-deficits.md) §4. It gives $C_0>2.92$ and $R(7)<3.94$.

Fix any nonnegative observable on complement partitions with ordinary expectation one, and write $b_*$ for its prime expectation. In particular one may take a normalized positive test of the factorial densities. At $x\ge1$, its total over labels whose parts exceed $1/x$, including the prime label, equals
$$
 M_x=R(x)+\delta(x)(b_*-1),\qquad
 \delta(x)=1-A(\min(x,7))/C_0 .
$$
Then for every $0<\lambda\le1/2$ one has
$$
                   E(\lambda x)/\lambda\le M_x\le C(\lambda x)/\lambda
$$
with the normalized linear sieve functions of the affine pool. For $x\ge7$ this is the ordinary bound. Otherwise $b_*\le3.89$ gives
$$
 M_x\le R(x)-A(x)+C_0\le R(7)<4\le C(\lambda x)/\lambda.
$$
For the lower estimate use $b_*\ge0$. It suffices by monotonicity to take $\lambda=1/2$, and only $4<x<7$ needs checking. On each mesh interval $[l,r]$ of width $1/1200$ the checker gives
$$
 R(l)-1+\frac{R(l)-1-1/120}{R(7)-1}-2E(r/2)>.25 .
$$
Here directed bounds are used separately in the numerator and denominator. This proves the assertion for the entire family of nested rough sets. It does not impose arbitrary divisibility conditions on the labels.

The original pair statistic on the prime law satisfies
$$
        T\ge .33225-3.89\cdot.083\cdot.11/.917>.293
$$
by the covering certificate as in affine pool §4. For every row of [one-cutoff transfer](chatgpt-2026-12-19-triangle-transfer.md) all exceptional labels occur in every index pool used for its pair statistic. Hence $B=R_{\rm exact}+J_c-T$ in that model, with the unrounded reference $R_{\rm exact}$. The tabulated coefficients differ from their exact masses by less than $.002$, using the affine pool checks and the total at $28$. Since $J_c<.14$,
$$
               R-B\ge T-1.002J_c>.152 .
$$
This exceeds even $.069\cdot14.720J_c$. The initial mixed-cutoff reference is below $2.50$ by affine pool §4, so the first test gives $B<.94R$. Thus none of the four sufficient estimates follows from the stated rough-set inequalities and the listed small-part moments alone.

## 3. One further index divisor excludes both extensions

The following statistic uses actual congruences. For any $5/3\le K\le1.68$ let $N=P^K$ be even, $M=P/\log P$, $t_p=\log_P p$, and define
$$
 \begin{aligned}
 H(i)&=\mathbf1_{P^-(i)>P^{1/200}}
             \sum_{\substack{p\mid i\\ .15<t_p\le.16}}1,\\
 \Xi&=\frac1M\sum_{\substack{q\ {\rm prime}\\ .5<t_q\le.8}}t_q
       \sum_{\substack{1<i\le P\\ i\ {\rm composite}}}
               H(i)\left(\mathbf1_{q\mid N-i}-1/q\right).
 \end{aligned}
$$
Only primes are used for $p$ as well. At every sufficiently large height
$$
                            |\Xi|<.0002 .                            \tag{1}
$$
In contrast both the extension of §2 at $5/3$ and the affine pool throughout its range give $\Xi<-.00128$ in their continuum versions.

To prove (1), write $i=pm$ for each mark and temporarily include prime indices, which cost $o(M)$ before normalization since they are at most $P^{.16}$ and each row has bounded log weight. Sift $m$ at $P^{1/200}$. At each divisor $e$ built from those small primes, counting $m\le P/p$ with $e\mid m$, $pm\equiv N\bmod q$ gives $P/(pqe)+O(1)$ since $(pe,q)=1$. The term weighted by $1/q$ has the same main term. For level $P^{.04-\epsilon}$ the errors for each linear sieve bound after all summations are $O(P^{1-\epsilon+o(1)})$ since $.16+.8+.04=1$. No bilinear error estimate is needed.

Apply the upper sieve to one term and the lower to the other in both orders. As $\epsilon\downarrow0$ the parameter tends to $8$. By the linear sieve gap in [marked indices](chatgpt-2026-12-19-marked-indices.md) §3 and Mertens,
$$
 \limsup|\Xi|\le .30\log(16/15)\frac{2\rho(7)}{.04}
                  \le\frac{.30}{15}\frac{2}{.04\cdot 7!}<.0002 .
$$
Indeed the Dickman integral equation and monotonicity give $\rho(7)\le1/7!$.

For either model the mean log mass below $1/2$ at the prime label is $1/2$. All parts are below one. Their single intensity on $(.8,1)$ is at most $3.89$, by §1 here or the explicit $1/(2-K)$ in the affine pool. The prime excess of log mass on $(.5,.8]$ is therefore at least $7/6-.2\cdot3.89-.30>.088$. Every exceptional composite label has the opposite excess divided by $C_0$, with $C_0<4.28$, and every other composite label has zero excess. The semiprime labels alone with smaller part between $.15$ and $.16$ contribute mark mass
$$
                 \int_{.15}^{.16}\frac{du}{u(1-u)}>.01/.16
$$
inside either exceptional set. They are retained by the index cutoff, so $\Xi<-.088\cdot(.01/.16)/4.28<-.00128$.

This rules out the indicated assignments using a single explicit marked test. The mark allows more than six factors and probes one-prime log mass. A counterexample with different deviations on the marked labels is still possible under these comparisons.
