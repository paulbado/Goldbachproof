# The exact semiprime deficit and the joint estimate at a typical height

**Wall II · 20 December 2026 · proposed argument for review**

[Triple case](chatgpt-2026-12-20-triple-maximal.md) · [Combined comparison](chatgpt-2026-12-20-marked-pairs.md) · [Rational and finite checks](../../scripts/semiprime_maximal_20261220.py)

## 1. What is controlled

Let $X\le N<3X$ and $P\in\mathcal P(N)=[\sqrt N,N^{3/5}]$, allowing real sizes. Write $K=\log_P N$, $L=\log P$ and $M=P/L$. All $q$ below are prime. On the successive cells $((15+j)/30,(16+j)/30]$, $0\le j<15$, use the original profile $1000b$ given by
$$
 125,117,112,108,105,105,100,95,91,86,82,79,75,72,69 .
$$
For $m=2,3$ set
$$
 D_{=m}=\frac1P\sum_{\sqrt P<q\le P}\log q
   \sum_{\substack{1<n\le P,\ \Omega(n)=m\\P^-(n)>P^{b(\log_P q)}}}
       (1/q-\mathbf1_{q\mid N-n}).
$$
Multiplicity is included, so $D_{=2}$ includes eligible prime squares. Use $D_{23}=D_{=2}+D_{=3}$. Define the prime deficit and witness mass by
$$
 E_{\mathbb P}=\frac1P\sum_{\sqrt P<q\le P}\log q
       \sum_{\ell\le P,\ \ell\ {\rm prime}}(1/q-\mathbf1_{q\mid N-\ell}),\qquad
 W_1=\frac1P\sum_{\ell\le P,\ \ell\ {\rm prime}}\sum_{q>P,\ q\mid N-\ell}\log q .
$$
The prime deficit uses **all** prime indices. If $F$ is any of $D_{=2},D_{=3},D_{23},E_{\mathbb P}$, write $F_\beta$ for its restriction to $q\le P^\beta$.

For $.97\le\beta\le1$ we obtain
$$
 \sum_{X\le N<3X}\sup_{P\in\mathcal P(N)} |F_\beta(N,P)|^2
  \ll X^{(3/5)(2\beta-1)}(\log X)^5.                                \tag{1}
$$
In particular, outside a single set of $O(X/(\log X)^3)$ heights we have
$$
 \sup_{P\in\mathcal P(N)} (|D_{=2}|+|D_{=3}|+|E_{\mathbb P}|)
 \le X^{-1/5}(\log X)^4 .                                          \tag{2}
$$
The two absolute deficits tend to zero together. The prime term also gives $W_1=K-1+o(1)$ there by §5, independently of the project's signed comparison. The exceptional heights in (2), taken over dyadic $X$, have a convergent sum of reciprocals.

## 2. Proof of (1) and (2)

For $Y\le P\le2Y$, $Y$ dyadic, the possible semiprime rows lie among $n=pr\le2Y$ with both primes greater than $Y^{.069}$. For each $p$ with $2Y/p\ge Y^{.069}$ there are $O(Y/(p\log Y))$ choices for $r$. The reciprocal prime sum over $(Y^{.069},2Y]$ is bounded by Mertens' theorem. Thus there are $O(Y/\log Y)$ rows. Fixing two prime divisors gives the same bound for triples. Their union is disjoint, and the list of all primes up to $2Y$ satisfies the same bound.

For each cell and each composite row of the relevant list the exact indicator is
$$
 \mathbf1_{n\le P}-
 \mathbf1_{\max(n,(P^-(n))^{1/b})\le P}.
$$
This uses two prefix queries in fixed orders, even at a tied endpoint. Prime rows use only the first. In a dyad $Q<q\le2Q$ the eligible moduli form an interval by intersecting the cell and the cutoff. We have $Q>\sqrt Y/2$ and $Q\le(2Y)^\beta$ for every contributing dyad.

Here are the norm estimates to make explicit that the order of the rows is immaterial. Let $I$ be any interval of $H$ consecutive integers, $A$ a row block and $B$ a prime block in the dyad. Their unnormalized sum equals
$$
 U_{A,B}(N)=-\sum_{q\in B}\frac{\log q}{q}\sum_{h=1}^{q-1}
  e(hN/q)\sum_{n\in A} e(-hn/q),\qquad e(x)=\exp(2\pi i x).
$$
For disjoint blocks of each kind, use the dual [additive large sieve](https://www.renyi.hu/~gharcos/large_sieve.pdf) in $N$, since the distinct reduced fractions are $1/(4Q^2)$-separated modulo one. Sum over $B$ and then apply the direct large sieve to the indicator of $A$ in the **original** integer interval $[1,2Y]$. Summing over $A$ gives, with $R=\log(2Y)$,
$$
 \sum_{A,B}\sum_{N\in I}|U_{A,B}(N)|^2
 \ll (H+Q^2)\frac{R^2}{Q^2}(2Y+Q^2)\frac{Y}{R}
 \ll (H+Q^2)YR .
$$
Pad each list to a power of two. A prefix uses at most one canonical dyadic block per length. Each query therefore uses $O(R^2)$ pairs of blocks with signs. Apply Cauchy, enlarge the resulting sum of squares to all possible blocks in the fixed orders, and take the supremum. There are $O(R^2)$ pairs of lengths. At each pair of lengths disjointness allows the preceding estimate. After normalization the maximal squared norm for one dyad and one cell is $O((H+Q^2)R^5/Y)$. Sum the norms over the fixed number of cells and the dyads, using $\sum_Q(\sqrt H+Q)\ll R\sqrt H+Y^\beta$. This proves
$$
 \sum_{N\in I}\sup_{Y\le P\le2Y}|F_\beta(N,P)|^2
 \ll (H/Y)R^7+Y^{2\beta-1}R^5 .
$$
Sum these squares over the dyadic blocks meeting $[\sqrt X,(3X)^{3/5}]$ with $H\le2X+1$. The first terms total $O(X^{1/2}\log^7 X)$ and are absorbed by the bound in (1). For (2) use $\beta=1$, $(x+y+z)^2\le3(x^2+y^2+z^2)$ and Chebyshev. The reciprocal sum assertion follows by summing $O(j^{-3})$ for $X=2^j$.

## 3. A single one-sided budget of .0702

In the final cell $b=.069$, the number of eligible semiprimes is $(H_2(1000/69)+o(1))M$, where
$$
 H_2(1000/69)=\int_{.069}^{1/2}\frac{dt}{t(1-t)}
             =\log(931/69)<2.602153 .
$$
Indeed, sum $\pi(P/p)-\pi(p)+1$ over $P^{.069}<p\le\sqrt P$. The subtraction costs $O(\pi(\sqrt P)^2)=o(M)$ and the first term gives the stated integral by the prime number theorem and partial summation. The [triple reference](chatgpt-2026-12-20-triple-endpoint.md) gives $H_3(1000/69)<2.638667$. Thus the joint coefficient is less than $5.240820$.

For $\beta>29/30$ the discarded moduli all lie in this cell. The actual incidence mass is nonnegative. Mertens' estimate $\sum_{P^\beta<q\le P}(\log q)/q=(1-\beta)L+O(1)$ yields, uniformly in $N$,
$$
 F-F_\beta\le (1-\beta)H+o(1)
$$
with $H$ the corresponding reference coefficient. This is a one-sided inequality. The following costs use upper bounds for $H$.

| Deficit $F$ | $\beta$ | Upper bound for $(1-\beta)H$ | $\rho=(3/5)(2\beta-1)$ |
|---|---|---|---|
| $D_{=2}$ | .97303 | .07018006641 | .567636 |
| $D_{23}$ | .98661 | .07017457980 | .583932 |

In either case, for sufficiently large $X$ an exception at $.0702$ requires $F_\beta>.00001$ at the same size. Equation (1) now gives
$$
 \#\{X\le N<3X:\ \exists P\in\mathcal P(N),\ F(N,P)\ge .0702\}
       \ll X^\rho(\log X)^5 .                                      \tag{3}
$$
Section 6 improves the logarithmic factor in (3) and treats fixed sizes. The joint row uses the total threshold once. Two separate estimates at $.0702$ would not justify this joint conclusion.

## 4. A vanishing cardinality on random windows

Take $X=2^j$ and a uniform $u\in[1,2)$, and set $N_j=2\lfloor uX/2\rfloor$. This is uniform on the even integers in $[X,2X)$. No independence across scales is needed. For $0\le\theta<1$ let
$$
 J_j(\theta)=\{N_j+2k:0\le k<\lfloor X^\theta\rfloor,\ k\in\mathbb Z\}.
$$
Eventually these windows lie in $[X,3X)$. Each height has probability at most $2X^{\theta-1}$ of inclusion. With $Z_j(F,\theta)$ counting the exceptional heights of (3) in the window, linearity of expectation gives
$$
 \mathbb E Z_j(F,\theta)\ll X^{\theta+\rho-1}(\log X)^5 .
$$
For $D_{=2}$ take $\theta=.432$, giving exponent $-.000364$. For $D_{23}$ take $\theta=.416$, giving exponent $-.000068$. Both expectations are summable over $j$. Thus by Markov and Borel–Cantelli, **almost surely both counts are zero for all sufficiently large $j$**.

The stronger absolute statement (2) holds at $N_j$ eventually almost surely because the probabilities are $O(j^{-3})$. More generally put
$$
 A(N)=\sup_{P\in\mathcal P(N)} (|D_{=2}|+|D_{=3}|+|E_{\mathbb P}|).
$$
By (1) and the same inclusion estimate,
$$
 \Pr\left(\max_{N\in J_j(\theta)}A(N)>X^{-\gamma}\right)
       \ll X^{\theta+2\gamma-2/5}(\log X)^5 .                        \tag{4}
$$
Thus for any fixed $\gamma>0$ and $\theta+2\gamma<2/5$, the maximum is eventually at most $X^{-\gamma}$ almost surely. For example $\theta=1/3,\ \gamma=1/40$ give exponent $-1/60$.

**Consequence under the project's comparison.** Assume the analytic inputs of [marked pairs, (2)](chatgpt-2026-12-20-marked-pairs.md), yielding $W_1+D_{23}>.07023$. On $J_j(.416)$ the joint estimate gives $W_1>.00003$ eventually almost surely. On $J_j(1/3)$ it gives $W_1>.07023-X^{-1/40}>.0702$ eventually almost surely. All statements apply simultaneously to every admissible size of every height in the specified window.

## 5. Direct control of the witness on the same heights

Uniformly for every admissible pair $(N,P)$ we have
$$
                   W_1=K-1+E_{\mathbb P}+o(1).                     \tag{5}
$$
It uses only classical estimates for primes. In particular the analytic inputs of the combined comparison are unnecessary for (5).

The prime number theorem and $P/N\le P^{-2/3}$ give
$$
 \frac1P\sum_{\ell\le P,\ \ell\ {\rm prime}}\log(N-\ell)
       =\frac{\pi(P)}P\left(KL+O(P/N)\right)=K+o(1).
$$
Split the logarithms into first powers and extra copies from higher powers.

**First powers up to $\sqrt P$.** Write $T=\sqrt P/L^B$. By [Bombieri–Vinogradov](https://personal.science.psu.edu/rcv4/Bombieri.pdf) in its prime counting form, for $B$ sufficiently large, the sum of the maximum absolute progression errors over moduli up to $T$ is $O(P/L^4)$. For $q\nmid N$ this applies to the reduced residue $N\bmod q$, with weight at most $L$. For $q\mid N$ the only possible index is $\ell=q$, costing at most $2L/P$ in total. The reciprocal weight lost by omitting such moduli satisfies
$$
 \sum_{q\mid N}\frac{\log q}{q-1}\ll \log L+L/L^2
$$
by splitting at $L^2$ and using $\sum_{q\mid N}\log q\le2L$. Also $\sum_q(\log q)/(q(q-1))<\infty$. Consequently the contribution for $q\le T$ is $(\pi(P)/P)(\log T+O(\log L))+o(1)=1/2+o(1)$. For $T<q\le\sqrt P$ with $q\nmid N$ use [Brun–Titchmarsh](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) to bound the progression count by $O(P/((q-1)L))$. The contribution is $O(\log L/L)$ by Mertens, plus the negligible nonreduced cases.

**Higher powers.** For $q^a\le P^{1/10}$, $a\ge2$ and $q\nmid N$, Brun–Titchmarsh gives a total normalized contribution
$$
 \ll L^{-1}\sum_q(\log q)\sum_{a\ge2}1/\varphi(q^a)=O(1/L).
$$
For $q\mid N$ there is again at most one prime index per base and at most $O(L)$ such bases, each row costing at most $2L/P$. For powers above $P^{1/10}$ it suffices to count affected rows, allowing all integer indices.

* When $q\le P^{1/20}$, take the first power of $q$ exceeding $P^{1/10}$. Divisibility by it affects at most $1+P^{9/10}$ rows per base, hence $O(P^{19/20})$ in all.
* When $P^{1/20}<q\le P^{2/3}$, count divisibility by $q^2$. Summing $1+P/q^2$ costs $O(P^{2/3}+P^{19/20})$.
* For $q>P^{2/3}$ write $N-\ell=hq^2$. Then $1\le h\le P^{2/3}$. For fixed $h$ the successive values of $hq^2$ are spaced by more than $hP^{2/3}$ in an interval of length $P$. Summing $1+P^{1/3}/h$ gives $O(P^{2/3}+P^{1/3}L)$.

Each of these counts is $o(M)$. Even charging the whole logarithm on these rows costs $o(1)$ after normalization.

**Remaining first powers.** The range $\sqrt P<q\le P$ contributes exactly
$$
 \frac{\pi(P)}P\sum_{\sqrt P<q\le P}\frac{\log q}{q}-E_{\mathbb P}
      =1/2-E_{\mathbb P}+o(1)
$$
by Mertens and the prime number theorem. The first powers above $P$ contribute $W_1$. This proves (5) with the displayed sign, uniformly throughout the band.

Combining (2), (4) and (5), for almost every $u$ and any fixed $0\le\theta<2/5$ we obtain
$$
 \sup_{N\in J_j(\theta)}\ \sup_{P\in\mathcal P(N)}
             |W_1(N,P)-(K-1)|\longrightarrow0.
$$
In particular $W_1\ge2/3-o(1)$ there. The same approximation holds on the deterministic density-one set in (2). At most one $q>P$ divides each $N-\ell<P^2$, and its weight is at most $KL/P$. Removing the one possible index $\ell=2$, the number of odd prime indices admitting such a divisor is therefore at least
$$
       ((K-1)/K-o(1))M\ \ge\ (2/5-o(1))P/\log P .
$$
The cofactor need not be one. Neither (3) nor (4) rules out a prescribed exceptional height. A pointwise Wall II conclusion and a Goldbach representation do not follow.

The [checker](../../scripts/semiprime_maximal_20261220.py) encloses the two terminal coefficients using rational arithmetic, checks the two budgets, tests activation, deactivation, prime squares and the inclusions in §6, and verifies the finite logarithm decomposition coefficient by coefficient. The asymptotic conclusions rely on the proofs above.

## 6. A fixed threshold and deterministic short intervals

The moving cutoffs admit a sharper estimate at any **fixed** threshold $\delta>0$. Write $\lambda(T)=(\log\log T)^2/\log T$. For each fixed $.97\le\beta\le1$ and any of the four choices in §1,
$$
 \#\{X\le N<3X:\ \sup_{P\in\mathcal P(N)}|F_\beta(N,P)|>\delta\}
 \ll_{\delta,\beta} X^{(3/5)(2\beta-1)}\lambda(X).                   \tag{6}
$$
In particular $\lambda(X)$ can replace $(\log X)^5$ in (3). At fixed $P$, on **any** interval $I$ of at most $P^{1.9}$ consecutive integer heights, we also have
$$
 \#\{N\in I: |F_\beta(N,P)|>\delta\}
 \ll_{\delta,\beta} P^{2\beta-1}\lambda(P).                         \tag{7}
$$
These estimates use the prime moduli on both sides of the large sieve.

### Fixed rectangles

On a dyadic size block $[Y,2Y]$ let $R=\log(2Y)$. Use any fixed list of $O(Y/R)$ integer indices in $[1,2Y]$ and any fixed subset of primes in $(\sqrt Y,(2Y)^\beta]$. For $Q\ge Y^{.96}$ and a dyad $Q<q\le 2Q$, the operator that evaluates exponential sums at the reduced points $h/q$ has squared norm
$$
                    \ll Q^2(\log\log Y)/R
$$
on integer intervals of lengths up to $2Y$ and up to $\lfloor Y^{1.9}\rfloor$. This is the [local density argument for triples, §2](chatgpt-2026-12-20-triple-deficit.md). Here are details for the constant factor in the lengths.

For either length $Z=\lceil 2Y\rceil$ or $Z=\lfloor Y^{1.9}\rfloor$, approximate the center of an arc of radius $1/Z$ by $a/v+\xi$, $(a,v)=1$, $v\le\sqrt Z$ and $|\xi|\le 2/(v\sqrt Z)$. Put $U=\max(1,Z|\xi|)$. A point in the arc, using a suitable lift, satisfies
$$
 0<|k|=|hv-aq|\le4vQU/Z,\qquad |k-vq\xi|\le2vQ/Z .
$$
Indeed $q>v$ and the fraction is reduced. For each $k$, the possible $q$ lie in one reduced class modulo $v$ and an interval of length $O(Q/U)$. When $U=1$ use the original dyad. Since $Q/(Uv)\gg Y^{.01}$, Brun–Titchmarsh bounds the number by $O(Q/(U\varphi(v)R))$ per $k$. Each $q,k$ determines $h$. Summing and using $v/\varphi(v)\ll\log\log Y$ gives arc occupancy $O(Q^2(\log\log Y)/(ZR))$. Divide the circle into $Z$ equal cells, color consecutive cells cyclically with at most three colors and separate the points in each cell by ordinal rank. Each color and rank gives a $1/Z$-separated family. Applying the additive large sieve to each proves the norm bound, also valid for the adjoint.

For $H\le\lfloor Y^{1.9}\rfloor$ apply these two operator bounds to the numerator of §2 divided by $Y$. The squared norm on the heights in one such dyad is
$$
 \ll \frac1{Y^2}\left(\frac{Q^2\log\log Y}{R}\right)^2
             \frac{R^2}{Q^2}\frac{Y}{R}
 \ll \frac{Q^2}{Y}\lambda(Y).
$$
Summing the norms geometrically up to $(2Y)^\beta$ gives a squared norm $O(Y^{2\beta-1}\lambda(Y))$. The smaller dyads give $O((H/Y)R^3+Y^{.92}R)$ by the ordinary spacing estimate of §2 without prefix decompositions. This is absorbed since $2\beta-1\ge .94$. This proves (7) by taking $Y=P$, using one rectangle per cell and applying Chebyshev. Dyadic integrality of $Y$ is unnecessary here.

### Simultaneous sizes by nonnegative bounds

On $[Y,2Y]$ use a geometric grid with successive endpoints $A,B$ satisfying $B/A\le 1+\eta$ for a fixed small $\eta>0$. Include both block endpoints. In each nonempty truncated cell $(a,c]$, for all $P\in[A,B]$ the actual incidence set contains the lower rectangle and lies inside the upper rectangle below.

| Choice | Moduli | Composite indices of the prescribed multiplicities |
|---|---|---|
| Lower | $B^a<q\le A^c$ | $1<n\le A,\ P^-(n)>B^b$ |
| Upper | $A^a<q\le B^c$ | $1<n\le B,\ P^-(n)>A^b$ |

For prime indices drop the least-factor restriction. The same inclusions hold for the reciprocal mass. Normalize both rectangles by $Y$ and let $r_-,r_+$ denote their reciprocal masses. Then
$$
                        0\le r_+-r_-\ll\eta+o(1).
$$
Indeed the modulus sums of $(\log q)/q$ are both $(c-a)\log Y+O(1)$. At either index endpoint $V=A,B$ and threshold $T^b$ with $T=A,B$ the count is $(C_b+o(1))V/\log V$ with the same constant $C_b$. This follows from the fixed-threshold count by squeezing $b\log T/\log V=b+O(1/\log Y)$ between $b\pm\epsilon$ and using continuity of the reference. For prime indices take $C_b=1$.

Write $x_-,x_+$ for the two actual masses normalized by $Y$. The cell contribution to $F_\beta$ then has absolute value at most
$$
 \frac YP\left(r_+-r_-+\max_{\pm}|r_\pm-x_\pm|\right).
$$
Choose $\eta$ small enough depending on $\delta$ and then $X$ sufficiently large so that all cell gaps together cost less than $\delta/2$. A violation forces one of the fixed rectangle errors to exceed $\delta/30$. Only $O_\delta(1)$ rectangles per block are needed.

For $Y\ge X^{.54}$ the height length $H\le2X+1$ is eventually at most $\lfloor Y^{1.9}\rfloor$. The preceding norm bound applies. Sum the resulting counts geometrically over $Y\le(3X)^{3/5}$, where $\lambda(Y)\asymp\lambda(X)$. For the smaller blocks use the original block estimate of §2. They contribute at most
$$
 O_\delta\left(X^{1/2}\log^7 X+X^{.54(2\beta-1)}\log^5 X\right),
$$
absorbed by (6). This proves the refinement.

### Consequences

At the original threshold $.070$ one can take $\beta=.9731$ for semiprimes alone and $.98665$ for the sum. The respective terminal costs are at most $.0699979157+o(1)$ and $.069964947+o(1)$. Thus on every interval of at most $P^{1.9}$ consecutive integer heights,
$$
 \#\{N\in I:D_{=2}\ge .070\}\ll P^{.9462}\lambda(P),\qquad
 \#\{N\in I:D_{23}\ge .070\}\ll P^{.97330}\lambda(P).
$$
At $.0702$ the corresponding powers from §3 are $.94606$ and $.97322$.

There is a deterministic consequence for the full absolute errors. Take $\beta=1$ in (6) and use (5). In **every** interval inside $[X,3X)$ of length $\lceil X^{3/5}/\sqrt{\log X}\rceil$ the proportion of even heights with
$$
 \sup_{P\in\mathcal P(N)}
 \left(|D_{=2}|+|D_{=3}|+|W_1-(K-1)|\right)>\delta
$$
is $O_\delta((\log\log X)^2/\sqrt{\log X})=o(1)$. This holds for any fixed $\delta>0$ and any placement of the interval. The bound concerns the proportion and still allows isolated exceptions.

Finally, fix $\varepsilon>0$ and enlarge the random windows of §4 to
$$
 \left\lfloor X^{2/5}/(\log\log X)^{3+\varepsilon}\right\rfloor
$$
consecutive even heights. For each fixed threshold $1/m$, equation (6) and the inclusion bound give probability $O_m(1/(\log X\,(\log\log X)^{1+\varepsilon}))$ of a violation by the full absolute errors. These probabilities are summable on $X=2^j$. Intersect the probability-one conclusions over positive integers $m$. The two absolute deficits and $|W_1-(K-1)|$ therefore tend uniformly to zero on these windows almost surely.
