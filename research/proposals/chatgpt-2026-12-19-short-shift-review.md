# Wall II at one height, a guide to the short-shift estimates

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposed necessary conditions for independent review. Pointwise exclusion remains open.

Let $P^{5/3}\le N=P^K\le P^2$, $N$ even, $L=\log P$, $M=P/L$, $\rho=\varphi(N)/N$. The hypothesis for the counterexample lower bounds is that all prime factors of $N-i$ are at most $P$ for every odd prime $i\le P$. No minimality of a rank is needed. These are asymptotic proposals and have not been formalized in Lean.

## The latest tests through $K=1.68$

Take $P^{.00001}\le d\le P^{.499}$, $(d,N)=1$. In each list, sort the distinct products $m=qr$ of two primes in $(\sqrt P,P]$ with $N-dm$ an odd prime through $P$. Put $H_\sigma=\sigma\rho L^2$. Two different tests are available.

1. The original $A=A_4^{\le .499}(I)$ counts **all** unordered pairs in each list with weight $(1-h/H_8)_+/M$, where $h$ is the product gap. Normalize by $C_N=\prod_{p\nmid N}(1+(p-1)^{-3})$.
2. The [consecutive test](chatgpt-2026-12-19-adjacent-gaps.md) $G_\sigma$ counts **adjacent** pairs in the sorted list with weight $(K-.954-\log_P d)(1-h/H_\sigma)_+/M$. Each index starts at most one such edge.

| Statistic | Necessary under restricted support | Upper at every height | Upper outside the exceptional set of the consecutive test |
|---|---:|---:|---:|
| $A/C_N$ | $>.6333$ with the elementary profile, $>.6543$ with absolute completion, $>.6668+.139(1-1/C_N)$ with signed dispersion and medium primes | $<379$ | No new upper estimate |
| $G_8$ | $>.1285$ with signed dispersion | $<.43771$ | $<.08630$ |
| $G_{36}$ | $>.151$ with signed dispersion | $<.43822$ | $<.08630$ |

The last column is for fixed $P$, on each dyadic height interval $[X,2X]$ intersected with the band, outside $O(X^{1-c})$ heights for some $c>0$. On these ordinary heights the lower bounds are $.05588$ and $.07835$ respectively for $G_8$ and $G_{36}$. The [ordinary-height comparison](chatgpt-2026-12-19-adjacent-model.md) also constructs composite indices with $G_{36}>.25315$ on an internally deficient family. This illustrates the importance of the prime-index requirement.

New consequences of [arbitrary cofactor selection](chatgpt-2026-12-19-cofactor-selection.md) under restricted support are as follows.

- More than $.1099M$ disjoint pairs of internally deficient indices have quotient gap below $H_{36}$. Ordinary heights admit fewer than $.0909M$ disjoint pairs in the lists even without a gap restriction.
- The part of $G_{36}(C)$ on $d>P^{.0671}$ exceeds $.00035$. Cofactors carrying any positive edge at this horizon have total singular mass $\sum_d\mathfrak S(Nd)/(dL)>.04024$.
- One even shift $0<h<H_{36}$ occurs at more than $P^{.067}$ different cofactors $P^{.0671}<d\le P^{.499}$. For each of them there are more than $P^{.432}$ consecutive pairs $m=qr,\ m+h=q'r'$ in the deficient lists, with all index and quotient primes distinct across the selection. The shift between the prime indices is $dh$.

A sufficient open estimate with signed dispersion is $G_{36}(I)\le.151+o(1)$ uniformly throughout the band, since the [medium-prime calculation](chatgpt-2026-12-19-medium-charge.md) gives strict slack even before the vanishing errors. With absolute completion the earlier $.150+o(1)$ target still suffices. For $A/C_N$, an upper bound of $.633+o(1)$ suffices with the elementary profile. The two scales are different. An isolated exceptional height remains possible.

### Proof dependencies

- The [small-divisor square](chatgpt-2026-12-19-adjacent-selberg.md) uses an exact limiting second moment for polynomial divisor sums. It bounds both consecutive tests by $.438362$ without the shift-variance calculation. The [occupied-window argument](chatgpt-2026-12-19-window-union.md) uses that variance to obtain the upper column.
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

Run with Python 3 and assertions enabled from the repository root.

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
~~~

The scripts check constants and selected finite identities. They do not establish uniform estimates over heights. In particular, the original $2.27$ multiplier, a contradiction from the collective deficits at a prescribed height, and Wall II remain open.
