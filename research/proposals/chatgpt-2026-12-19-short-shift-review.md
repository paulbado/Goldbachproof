# Wall II at one height, a guide to the short-shift estimates

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposed necessary conditions for independent review. Pointwise exclusion remains open.

Let $P^{5/3}\le N=P^K\le P^2$, $N$ even, $L=\log P$, $M=P/L$, $\rho=\varphi(N)/N$. The hypothesis for the counterexample lower bounds is that all prime factors of $N-i$ are at most $P$ for every odd prime $i\le P$. No minimality of a rank is needed. These are asymptotic proposals and have not been formalized in Lean.

## The current numerical gap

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

## Small cofactors and the failed universal bound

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
~~~

The scripts check constants and selected finite identities. They do not establish uniform estimates over heights. In particular, the original $2.27$ multiplier, a contradiction from the collective deficits at a prescribed height, and Wall II remain open.
