# Wall II at one height, large prime divisors and short shifts

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposed bounds and necessary conditions for independent review. Pointwise exclusion remains open.

Let $P^{5/3}\le N=P^K\le P^2$, $N$ even, $L=\log P$, $M=P/L$, $\rho=\varphi(N)/N$. The hypothesis for the counterexample lower bounds is that all prime factors of $N-i$ are at most $P$ for every odd prime $i\le P$. No minimality of a rank is needed. These are asymptotic proposals and have not been formalized in Lean.

## Bounds for the actual composite count

For $5/3\le K\le1.68$, put $W=M^{-1}\#\{\ell\le P:\ell\text{ odd prime},\ P^+(N-\ell)>P\}$ with $P^+$ the largest prime factor. The [conductor split](chatgpt-2026-12-19-triangle-transfer.md) and [direct lower estimates](chatgpt-2026-12-19-composite-lower.md) give these comparisons on the analytic inputs of those notes. Each row uses its **own** composite classes $B$ and rounded prediction $R$. The last column gives a sufficient lower bound for the corresponding row at a prescribed height.

| Index selection for the original pair weight | Reference | Lower bound on $B$ | Sufficient lower estimate |
|---|---|---|---|
| Original two cutoffs, two through six factors | $26.968J_L+14.472J_U$ | $>.580R+.0006$ | $.956R-o(1)$ |
| Least factor above $P^{1/28}$, two through six factors | $14.472J$ | $>.648R+.0003$ | $.947R-o(1)$ |
| Least factor above $P^{1/28}$, every composite | $14.720J$ | $>.718R+.0002$ | $.931R-o(1)$ |

Here $J=J_L+J_U$. In each row $W+pR-B>.00015$ with $p$ the last-column multiplier. There is also a single-cutoff version with two through five factors above $P^{1/25}$ throughout this interval. Its sufficient multiplier is $.994$. These arithmetic bounds do not reach the sufficient multipliers uniformly.

In [every window of length $P$](chatgpt-2026-12-19-local-composite-heights.md) the original $B$ exceeds $.99R$ apart from $O(P^{1-c})$ heights with some $c>0$. This does not preclude the particular height of a first failure. [A joint model](chatgpt-2026-12-19-affine-pool.md) and [the endpoint law and marked test](chatgpt-2026-12-19-capped-law.md) show precisely why the nested rough sieve comparisons alone permit a large deficit. One prescribed factor of the index suffices to rule out the two proposed assignments to composite rows.

## Earlier test using only composite indices in the critical range

Start with [composite pair cuts](chatgpt-2026-12-19-composite-pair-cuts.md). For $5/3\le K\le1.68$ let $W$ count odd prime indices with a prime factor of $N-\ell$ above $P$, divided by $M$. Split the original pair prediction into $J_L$ where both exponents are at most $K-1$, and $J_U$ elsewhere. Set
$$
 R=26.968J_L+14.472J_U.
$$
Let $B$ count weighted pair incidences divided by $M$ on **composite** indices $i\le P$ with two through six prime factors counted with multiplicity. Require the least prime factor to exceed $P^{1/53}$ on $L$ and $P^{1/28}$ on $U$. On the analytic inputs listed in that note the proposed comparisons are
$$
             W+R-B>.0808,\qquad W+.9613R-B>.0001 .
$$
Thus $B\ge.9613R-o(1)$ would suffice in this range. Proving that lower bound or excluding the accompanying deficit on every cut of a subset of reciprocal mass above $.00783$ remains open. Section 6 gives a five-factor version through $K=1.67$ using the additional [hybrid large-value estimate](chatgpt-2026-12-19-hybrid-values.md).

## What a failure would force across the band

- [Full-band cuts](chatgpt-2026-12-19-full-band-cuts.md) give $T_G/M>2.28J_G+.00008h(G)+.00007$ under restricted support for $5/3\le K\le2-\epsilon$. The selector $G$ may be defined entirely by composite deficits. Some sets inside $G$ would have prime incidence weight at least $2.28001$ times prediction across every cut. The [internal cut argument](chatgpt-2026-12-19-internal-cuts.md) supplies the subset estimates and a separate fixed-cutoff result.
- [Simultaneous core](chatgpt-2026-12-19-simultaneous-core.md) forces high degrees for every divisor of a common product through $K=1.68$. [Layer cuts](chatgpt-2026-12-19-layer-cuts.md) impose every cut on one set throughout a divisor family over a common base. The base may exceed one. [Rank layers](chatgpt-2026-12-19-rank-layers.md) instead force repeated appearances of endpoints and exact cofactors in earlier, disjoint prime windows.
- [A partition with a forced part](chatgpt-2026-12-19-planted-part.md) passes the listed size and cut tests. Section 7 of composite pair cuts uses two actual factor statistics to exclude its proposed assignment to composite rows. Other assignments remain possible.

## The partner test for the original weights

For $5/3\le K\le1.68$ start with [the degree condition at every surviving modulus](chatgpt-2026-12-19-deficit-core.md). Under restricted support, take $F_i=1-(2671/2000)\sum_{p\le\sqrt P}v_p(N-i)\log_P p$. Use the set $G$ of primes $\sqrt P<q<P$ where the **signed** deficit of $F_i$ exceeds $.08775 M/q$ on composite indices with least prime factor above $P^{1/41}$ and at most ten factors. Then
$$
          T_G/M>.42\sum_{q\in G}1/q+.00022 .
$$
Here $T_G$ is the original weighted sum keeping only pairs with both endpoints in $G$. Repeated deletion of every modulus with remaining weighted degree at most $.42 M/q$ must leave a nonempty set, with reciprocal mass above $.056$. The same note gives a second threshold and a version with common cofactor divisors. **The missing estimate** is to exclude this concentration at a prescribed height. The number $.42$ refers to an internal degree, not to the multiplier of $J_c$.

The dependencies and complementary results are as follows.

- [Signed prime counts](chatgpt-2026-12-19-weighted-prime-pairs.md) give the row charge. [Two composite deficits on a prime row](chatgpt-2026-12-19-signed-pair-deficits.md) transfer this charge using both upper and lower sifting. With a different weight and moving cutoff, more than $.070 M$ rows must have both endpoints passing the tests up to $K=1.87$, and more than $.100 M$ up to $K=1.68$. [Unweighted prime pairs](chatgpt-2026-12-19-unweighted-prime-pairs.md) force two ordinary count deficits from $K=1.87$ onward.
- [Pair values](chatgpt-2026-12-19-pair-values.md) improve the lower-triangle level to $1/12$ at $K=5/3$, with an additional extension through $K<75/41$ using Guth and Maynard. The critical-range comparisons use only the earlier large-value bound. The same estimates allow partner intervals chosen separately in a common ordering.
- [Common products](chatgpt-2026-12-19-common-products.md) and [divisor differences](chatgpt-2026-12-19-divisor-products.md) propagate simultaneous tests to products with small primes. [Common pair cofactors](chatgpt-2026-12-19-common-pair-cofactors.md) impose the extensions at both ends on actual rows and keep the divisibility of their cofactor.
- [The mixed small-prime constraint](chatgpt-2026-12-19-tilt-obstruction.md) rules out extending the conditional marginal model by a Poisson law tilted only by its total at the specified semiprime indices. Other conditional laws remain possible.

## The same residue classes must carry both signs

Start with the [common-modulus estimate](chatgpt-2026-12-19-common-moduli.md). Normalize individual counts modulo $q$ by $M/q$ and put $\nu_q=(\log_P q)/q$. Let $m_q$ be the prime count on the residue class of $N$, $D_q$ the revised two- and three-factor deficit, $B_q$ the wide marked excess, $H_q$ the signed crossing excess and $L_q$ the marked excess restricted to three through eleven factors. For $\sqrt P<q\le P$ put
$$
 S_q=\min(m_q-1.4,D_q,B_q,H_q),\qquad T_q=\min(S_q,L_q).
$$
The proposed bounds are
$$
 W+\sum_q\nu_q S_q>1/12,\qquad W+\sum_q\nu_q T_q>.0106 .
$$
Under restricted support this gives more than $P^{.51}$ prime moduli with $S_q>.04$, and more than $P^{.5008}$ with $T_q>.01$. All counts in each minimum use the same residue class. The proof allows choosing which estimate to use separately at each prime modulus. An upper bound on this intersection at a prescribed height remains open.

Separately the [nine-factor test](chatgpt-2026-12-19-nine-factor-marks.md) gives $W+\mathcal X(B_9)>.009$ throughout the band and $>.031$ for $5/3\le K\le1001/600$. Its new weights are used in an aggregate test only.

## Stronger bounds on the same height

The [combined calculation](chatgpt-2026-12-19-combined-levels.md) gives $W+D_2+D_3>.076$ for the original moving cutoff and $>1/12$ for the revised cutoff. Uniformly over the band more than $.339M$ prime or semiprime indices with least prime factor above $P^{.10}$ have a complement with a prime factor above $P$. More than $.021M$ still qualify when the cutoff rises to $P^{.18}$. At restricted support they must all be semiprimes. The new levels use three estimates.

- [Shifts in the two original frequencies](chatgpt-2026-12-19-dual-shifts.md) keep the full box until both periodic weights have been removed.
- [Shifts in the completed frequency](chatgpt-2026-12-19-dual-modulus.md) give a gain on the other side of $q=\sqrt N$.
- [Third derivatives](chatgpt-2026-12-19-third-derivative.md) give a gain through the transition.

The [disjoint comparisons](chatgpt-2026-12-19-disjoint-triples.md) remove the triples occurring in both tests. Even if an index is forbidden to occur on opposite sides at different moduli, the new statistic plus $2W$ must exceed $.171$. The [ten-factor test](chatgpt-2026-12-19-ten-factor-marks.md) separately gives $W+\mathcal X(B_{10})>.022$ on a support restricted to three through ten factors.

At $K=5/3$ the [conditional model](chatgpt-2026-12-19-conditional-marginals.md) shows why the signs alone do not give a contradiction. With $W=0$, the prime partition law, the subpattern identities and the four original tests admit a joint model in which only triples supply the marked excess. The composite intensities are marginal. Actual congruences at a prescribed integer $N$ are a further constraint.

## Joint tests at one height

Write $W=P^{-1}\sum_{\ell\le P,\ \ell\text{ odd prime}}\sum_{q>P,\ q\mid N-\ell}\log q$ with prime $q$. Restricted support means $W=0$. All of the following conditions must then hold at the same $N$.

- The [marked indices](chatgpt-2026-12-19-marked-indices.md) give $W+\mathcal X(B_{11})>.036$ throughout the band. Here $\mathcal X$ measures the excess over the reference $1/q$ for $q\mid N-i$ with $\sqrt P<q\le P$. Each mark uses two prime divisors $r<p$ of $i$ with $r=P^-(i/p)$. All retained indices satisfy $3\le\Omega(i)\le11$ and $P^-(i)>P^{.011}$. A wider nonnegative weight gives $W+\mathcal X(B)>.241$.
- The [crossing identity](chatgpt-2026-12-19-rough-crossing.md) gives $W+H>.260$ with signed coefficients. Its two-factor form uses $i=ac$ with $P^{.166}<a\le\sqrt P$ and $c>P^{.49999}$. The two new tests omit every semiprime.
- The [earlier deficit](chatgpt-2026-12-19-composite-log.md) has the opposite sign on a different set of indices. Only triples can occur in both that test and the marks. The [marginal models](chatgpt-2026-12-19-composite-marginals.md) isolate a limitation of the specified first moments at $K=5/3$. They do not realize the congruences at an actual height.

The [divisor switch](chatgpt-2026-12-19-composite-switch.md), [balanced Vaughan decomposition](chatgpt-2026-12-19-balanced-vaughan.md) and [free cofactor test](chatgpt-2026-12-19-free-cofactor-test.md) give other formulations of the remaining distribution problem. These bounds concern different weights. The constants cannot be added to infer a contradiction. For instance a uniform upper bound $\mathcal X(B_{11})\le.036+o(1)$ on potential counterexamples would suffice by the strict limiting margin. This step remains open.

## A prime or a semiprime throughout the band

The [logarithmic calculation](chatgpt-2026-12-19-semiprime-indices.md) uses only prime and semiprime indices when accounting for the prime divisors $q\le\sqrt P$ of $N-i$. It then bounds the log contribution from $\sqrt P<q\le P$ by allowing all indices without small prime factors. The resulting proposed bound for every $5/3\le K\le2$ is
$$
 \#\{1<i\le P:\ P^-(i)>P^{.1},\ \Omega(i)\le 2,\ P^+(N-i)>P\}>.30M .
$$
These witnesses can all be required squarefree and coprime to $N$. Absolute completion gives $>.20M$. The larger constant uses Iwaniec's bilinear remainder. The estimate permits every witness to be a product of two primes.

- Under restricted support the [product rectangles](chatgpt-2026-12-19-semiprime-rectangles.md) then give more than $.006L$ complete rectangles of prime products $pr$, with every $N-pr$ having its own prime divisor above $P$ and a distinct cofactor. Both $N-p$ and $N-r$ would be smooth.
- The [moving cutoff test](chatgpt-2026-12-19-composite-log.md) gives a separate route to a prime. In its notation, $W+D_2+D_3>.029$ with a strict limiting margin. Here $W$ is the logarithmic mass above $P$ at prime indices, and $D_j$ measures the deficit in divisibility by primes $\sqrt P<q\le P$ on certain indices with exactly $j$ prime factors. A pointwise bound $D_2+D_3\le.029+o(1)$ would suffice to exclude restricted support. The trimmed test uses just $P^{.501}<q\le P^{.999}$ with threshold $.014$. Both upper estimates remain open.

## The earlier four-factor estimate through $K=1.68$

The [large prime divisor calculation](chatgpt-2026-12-19-large-factor-indices.md) works with $N-i=bq$ for a prime $q>P$. In this range there is at most one such $q$ per index. The proposed proof gives more than $.955M$ distinct squarefree $1<i\le P$ coprime to $N$ with
$$
    P^-(i)>P^{.044},\quad \Omega(i)\le4,\quad P<P^+(N-i)<P^{1.274}.
$$
It uses a level depending on the range of $q$ and subtracts a bound for the number of rough integers with five or more factors. This estimate applies at every height in the indicated range. All of these indices could still be composite.

For a sufficient exclusion test put $\mathcal C_k=\{1<i\le P:P^-(i)>P^{.04},\ 2\le\Omega(i)\le k\}$ and $\mathcal Q=\{q\text{ prime}:P<q<P^{1.226}\}$. Restricted support forces
$$
    \frac1M\sum_{i\in\mathcal C_k}\sum_{q\in\mathcal Q}
    \left(\mathbf1_{q\mid N-i}-\frac1q\right)>
      \begin{cases}.013& k=6,\\ .119& k=7.\end{cases}
$$
Either upper bound at the displayed threshold up to $o(1)$ would suffice, since both lower bounds have strict limiting margins. The smooth version only requires a bound on the minor arcs. An exceptional set of $O(P^{1.452}L)$ heights for fixed $P$ still leaves the pointwise question open.

## The short-shift tests through $K=1.68$

Take $P^{.00001}\le d\le P^{.499}$, $(d,N)=1$. In each list, sort the distinct products $m=qr$ of two primes in $(\sqrt P,P]$ with $N-dm$ an odd prime through $P$. Put $H_\sigma=\sigma\rho L^2$. Two different tests are available.

1. The original $A=A_4^{\le .499}(I)$ counts **all** unordered pairs in each list with weight $(1-h/H_8)_+/M$, where $h$ is the product gap. Normalize by $C_N=\prod_{p\nmid N}(1+(p-1)^{-3})$.
2. The [consecutive test](chatgpt-2026-12-19-adjacent-gaps.md) $G_\sigma$ counts **adjacent** pairs in the sorted list with weight $(K-.954-\log_P d)(1-h/H_\sigma)_+/M$. Each index starts at most one such edge.

| Statistic | Necessary under restricted support | Upper at every height | Upper outside the exceptional set of the consecutive test |
|---|---:|---:|---:|
| $A/C_N$ | $>.6333$ with the elementary profile, $>.6543$ with absolute completion, $>.6668+.139(1-1/C_N)$ with signed dispersion and medium primes | $<379$ | No new upper estimate |
| $G_8$ | $>.1285$ with signed dispersion | $<.431027$ | $<.08630$ |
| $G_{36}$ | $>.151$ with signed dispersion | $<.431521$ | $<.08630$ |

The last column is for fixed $P$, on each dyadic height interval $[X,2X]$ intersected with the band, outside $O(X^{1-c})$ heights for some $c>0$. On these ordinary heights the lower bounds are $.05588$ and $.07835$ respectively for $G_8$ and $G_{36}$. The [ordinary-height comparison](chatgpt-2026-12-19-adjacent-model.md) also constructs composite indices with $G_{36}>.25315$ on an internally deficient family. This illustrates the importance of the prime-index requirement.

New consequences of [arbitrary cofactor selection](chatgpt-2026-12-19-cofactor-selection.md) under restricted support are as follows.

- More than $.1099M$ disjoint pairs of internally deficient indices have quotient gap below $H_{36}$. Ordinary heights admit fewer than $.0909M$ disjoint pairs in the lists even without a gap restriction.
- The part of $G_{36}(C)$ on $d>P^{.0671}$ exceeds $.00035$. Cofactors carrying any positive edge at this horizon have total singular mass $\sum_d\mathfrak S(Nd)/(dL)>.04024$.
- One even shift $0<h<H_{36}$ occurs at more than $P^{.067}$ different cofactors $P^{.0671}<d\le P^{.499}$. For each of them there are more than $P^{.432}$ consecutive pairs $m=qr,\ m+h=q'r'$ in the deficient lists, with all index and quotient primes distinct across the selection. The shift between the prime indices is $dh$.

A sufficient open estimate with signed dispersion is $G_{36}(I)\le.151+o(1)$ uniformly throughout the band, since the [medium-prime calculation](chatgpt-2026-12-19-medium-charge.md) gives strict slack even before the vanishing errors. With absolute completion the earlier $.150+o(1)$ target still suffices. For $A/C_N$, an upper bound of $.633+o(1)$ suffices with the elementary profile. The two scales are different. An isolated exceptional height remains possible.

### What distinguishes a common shift

The [ordinary-height construction](chatgpt-2026-12-19-ordinary-shift.md) realizes the last configuration above with actual prime indices and even with many different shifts. That repetition alone cannot rule out a height. The [test with excess](chatgpt-2026-12-19-overdense-shifts.md) additionally compares the length of each list with its predicted size. Restricted support forces a ratio at least $1.838$ on a cofactor set of singular mass greater than $.000001$. At ratio $1.25$, one can retain $\lfloor L/24000\rfloor$ shifts on the same set of more than $P^{.024}$ cofactors with more than $P^{.476}$ disjoint realizations per cell.

The [aligned differences](chatgpt-2026-12-19-aligned-gaps.md) instead keep a common difference between actual prime indices across several different exact row gcds. The [simultaneous version](chatgpt-2026-12-19-index-cubes.md) does so for any fixed number of differences. Excluding these configurations at an exceptional height remains open.

### Proof dependencies

- The [small-divisor square](chatgpt-2026-12-19-adjacent-selberg.md) uses an exact limiting second moment for polynomial divisor sums. It bounds both consecutive tests by $.438362$ without the shift-variance calculation. The [occupied-window argument](chatgpt-2026-12-19-window-union.md) uses that variance to improve the bounds. Combining it with the [signed small-factor budget](chatgpt-2026-12-19-smooth-budget.md) gives the upper column for the two consecutive tests.
- The [cofactor calculation](chatgpt-2026-12-19-cofactor-selection.md) keeps arbitrary bounded weights on the cofactors and evaluates the prime-index sieve after conditioning the local model on their prime divisors. Its conclusion is an estimate on the sum of the positive excesses. The error allows some individual lists to exceed the main term.
- The [mixed moment](chatgpt-2026-12-19-grouped-dual.md) conjugates the dual cofactor polynomial inside its absolute value before grouping it with the smaller prime. This gives level $1-K/2$ on the whole discarded triangle. A separate [conductor shift](chatgpt-2026-12-19-pair-corner.md) supplies positive level on the remaining lower triangle through every compact subinterval of $5/3\le K<7/4$. The part of the original kernel in $(3-K)/2\le u<v\le K-1$ costs less than $.0128M$ through $K=1.68$.
- The [charge for triples](chatgpt-2026-12-19-triple-charge.md) pays for the third prime with the residual logarithm after subtracting admissible smaller prime divisors within one common sieve square. The [fixed-progression estimates](chatgpt-2026-12-19-fixed-progression.md) give three variants for the single-prime cost. The tables in the triple-charge note include the local correction and the wider band through $1.70$.
- The [two-shift upper estimate](chatgpt-2026-12-19-shift-variance.md) uses completion after differencing in the cofactor, alongside a log-mass budget. The [mean variance analysis](chatgpt-2026-12-19-mean-variance.md) separates two obstacles to a sharp average over heights. Neither analysis proves the missing pointwise estimate.

## Earlier bounds on the longer cofactor range

Let $I$ be those odd prime indices and $\mathcal B=\{qr:\sqrt P<q<r\le P,\ q,r\ {\rm prime}\}$. For $P^{.00001}\le d\le P^{.999998}$ coprime to $N$, count
$$
 A_4(I)=\frac1M\sum_d\sum_{0<h<8\rho L^2,\ 2\mid h}
 \left(1-\frac h{8\rho L^2}\right)
 \#\{m:m,m+h\in\mathcal B,\ N-dm,N-d(m+h)\in I\}.
$$
The shift $h$ is between the two quotient products. The gap between prime indices is $dh$. Set
$$
 C_N=\prod_{p\nmid N}\left(1+\frac1{(p-1)^3}\right),\qquad
 J_K=\int_{.00001}^{\min(.999998,K-1)}
          \frac{dx}{\max(1-x,1-K/3)^4}.
$$
On combining the [integer and progression lower bounds](chatgpt-2026-12-19-tuple-moments.md) with the [four-form upper bound](chatgpt-2026-12-19-four-forms.md), any sufficiently large counterexample must satisfy
$$
 \max(1.0448,\ 1.041C_N+.199(C_N-1))
 < A_4(I) \le 1536 C_N J_K+o(1).
$$
For $3\nmid N$ the lower bound improves to at least $1.203$ with a strict margin. The upper estimate applies at **every** height independently of restricted support, but gives only $A_4(I)<12000$ through $K=1.68$ and $A_4(I)<63200$ on the full band. The estimates are compatible.

One small region can be removed from the necessary score. For $d\le P^{.000686}$ the upper estimate is at most
$$
 512 C_N\big((1-.000686)^{-3}-(1-.00001)^{-3}\big)+o(1)
 <1.0398 C_N .
$$
So the remaining cofactors must contribute more than $.0012 C_N$. This excludes concentration of the whole required score in that small region. It excludes no interval of heights.

## Earlier small-cofactor bounds and the failed universal bound

Let $A$ denote the part of $A_4(I)$ with $d\le P^{.499}$. Here all contributing rows have exactly two prime factors above $\sqrt P$. For $5/3\le K\le1.68$ the original [truncated calculation](chatgpt-2026-12-19-truncated-a4.md) gives $A>.300$ under restricted support. Seeking $A\le.300+o(1)$ for every even height would now lead to a false statement.

The [mean obstruction](chatgpt-2026-12-19-truncated-obstruction.md) gives a lower mean above $.30042$ over even heights, and a positive proportion exceeding $.31319$. It applies without the counterexample hypothesis. This distinction matters even at the lower endpoint. Conditioning on a class avoiding small odd prime divisors increases the local factor.

| Test through $K=1.68$ | Necessary at a counterexample | Upper bound at every height |
|---|---:|---:|
| $A$ | $>.342$ with the original hybrid levels and ordinary F | $<555$ |
| $A$ | $>.432$ using the sixth moment, $>.443$ with signed dispersion as well | $<555$ |
| $A/C_N$ | $>.302$ with the fourth moment, $>.388$ with the sixth, both using the elementary single-factor profile | $<487$ |

Read the [new hybrid lower bounds](chatgpt-2026-12-19-short-hybrid.md), the [variance proof](chatgpt-2026-12-19-variance.md) and the [local normalization](chatgpt-2026-12-19-local-score.md) separately. The upper column is far above the exclusion threshold. A sufficient open estimate is $A/C_N\le .300+o(1)$ through $K=1.68$. The comparison obtained by averaging this ratio has a main term below $.273$, with only a lower inequality proved. The proposed sixth moment is that of a dual polynomial from the free cofactor. It is used in the lower column, independently of the fourth moment of the sieve weight in the upper column.

## Three routes for checking the reduction

1. For a restricted range near $K=5/3$, see [the truncated score](chatgpt-2026-12-19-truncated-a4.md). Only $d\le P^{.499}$ and rows with exactly two factors above $\sqrt P$ enter. The required contribution exceeds $.357$ through $1.67$ and $.300$ through $1.68$. An upper bound of $.300+o(1)$ on that score **only on hypothetical counterexamples** would suffice. The lower estimates use the [hybrid estimates](chatgpt-2026-12-19-hybrid-pairs.md). A second [sector calculation](chatgpt-2026-12-19-sector-rows.md) forces the larger factor above $P^{.681}$ on more than $.0015 M$ rows through $1.68$.
2. For the distribution of pairs over individual shifts and cofactors, start with [short gaps](chatgpt-2026-12-19-short-gaps.md), [shift anti-concentration](chatgpt-2026-12-19-shift-anticoncentration.md) and [common shifts](chatgpt-2026-12-19-coupled-rectangles.md). The [smooth progression](chatgpt-2026-12-19-smooth-layer.md) shortens the horizon for a subfamily to $(1.5e^{-\gamma}+o(1))L^2/\log L$ at the cost of normalizing by $M/\varphi(W)$. The [six-point argument](chatgpt-2026-12-19-six-patterns.md) keeps that scale. The [growing-list argument](chatgpt-2026-12-19-growing-patterns.md) uses the wider horizon $4L^2$ to force $\lfloor4\log L\rfloor$ entries per list, many common cofactors and globally distinct prime witnesses.
3. For an alternative test, see [cofactor-dependent windows](chatgpt-2026-12-19-weighted-windows.md). Its multiplier $4.05$ is specific to a different weighted comparison. It is neither an upper estimate nor the multiplier of the original sum of prime-pair incidences.

## Reproduction

Run with Python 3 and assertions enabled from the repository root. The nine-factor and signed pair checks use NumPy. Several scripts rerun companion checks from the same directory.

~~~sh
python3 scripts/cofactor_bounds_20261219.py
python3 scripts/short_gaps_20261219.py
python3 scripts/smooth_layer_20261219.py
python3 scripts/shift_anticoncentration_20261219.py
python3 scripts/tuple_moments_20261219.py
python3 scripts/window_bounds_20261219.py
python3 scripts/growing_patterns_20261219.py
python3 scripts/mean_obstruction_20261219.py
python3 scripts/short_hybrid_20261219.py
python3 scripts/variance_20261219.py
python3 scripts/local_score_20261219.py
python3 scripts/grouped_dual_20261219.py
python3 scripts/triple_charge_20261219.py
python3 scripts/shift_variance_20261219.py
python3 scripts/mean_variance_20261219.py
python3 scripts/adjacent_gaps_20261219.py
python3 scripts/adjacent_selberg_20261219.py
python3 scripts/medium_charge_20261219.py
python3 scripts/adjacent_model_20261219.py
python3 scripts/window_union_20261219.py
python3 scripts/cofactor_selection_20261219.py
python3 scripts/ordinary_shift_20261219.py
python3 scripts/overdense_shifts_20261219.py
python3 scripts/smooth_budget_20261219.py
python3 scripts/aligned_gaps_20261219.py
python3 scripts/index_cubes_20261219.py
python3 scripts/large_factor_indices_20261219.py
python3 scripts/semiprime_indices_20261219.py
python3 scripts/semiprime_rectangles_20261219.py
python3 scripts/composite_log_20261219.py
python3 scripts/composite_marginals_20261219.py
python3 scripts/composite_switch_20261219.py
python3 scripts/balanced_vaughan_20261219.py
python3 scripts/free_cofactor_test_20261219.py
python3 scripts/marked_indices_20261219.py
python3 scripts/rough_crossing_20261219.py
python3 scripts/conditional_marginals_20261219.py
python3 scripts/dual_shifts_20261219.py
python3 scripts/dual_modulus_20261219.py
python3 scripts/third_derivative_20261219.py
python3 scripts/combined_levels_20261219.py
python3 scripts/ten_factor_marks_20261219.py
python3 scripts/disjoint_triples_20261219.py
python3 scripts/nine_factor_marks_20261219.py
python3 scripts/common_moduli_20261219.py
python3 scripts/weighted_prime_pairs_20261219.py
python3 scripts/unweighted_prime_pairs_20261219.py
python3 scripts/pair_values_20261219.py
python3 scripts/signed_pair_deficits_20261219.py
python3 scripts/common_products_20261219.py
python3 scripts/divisor_products_20261219.py
python3 scripts/common_pair_cofactors_20261219.py
python3 scripts/tilt_obstruction_20261219.py
python3 scripts/deficit_core_20261219.py
python3 scripts/original_kernel_20261219.py
python3 scripts/internal_cuts_20261219.py
python3 scripts/simultaneous_core_20261219.py
python3 scripts/hybrid_values_20261219.py
python3 scripts/rank_layers_20261219.py
python3 scripts/full_band_cuts_20261219.py
python3 scripts/layer_cuts_20261219.py
python3 scripts/planted_part_20261219.py
python3 scripts/composite_pair_cuts_20261219.py
python3 scripts/triangle_transfer_20261219.py
python3 scripts/composite_lower_20261219.py
python3 scripts/local_composite_heights_20261219.py
python3 scripts/affine_pool_20261219.py
python3 scripts/capped_law_20261219.py
~~~

The scripts check constants and selected finite identities. They do not establish uniform estimates over heights. In particular, the original $2.27$ multiplier, a contradiction from the collective deficits at a prescribed height, and Wall II remain open.
