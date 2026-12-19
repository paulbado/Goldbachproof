# Collective deficits at a fixed height

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main, following 544553b6e4b91eef35ebef769bff9a6e9c1f16fe on the review branch
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Review guide to proposed analytic results. Wall II is open.
- **Assumptions** The analytic inputs are stated separately in each linked note. The numerical checks are external to Lean.
- **Dependencies** [Definitions](../../Goldbach/WilliamsonMurII.lean) and the results linked below.

## Where to start

The [exact gcd test](chatgpt-2026-12-19-gcd-energy.md) is the main pointwise result of this set of notes. Read the [mean-square comparison](chatgpt-2026-12-19-gcd-mean.md) separately. The pointwise lower bound does not rely on any typical-height prediction.

Take an even integer $N$, a large cutoff $P$, $K=\log_P N\in[5/3,2]$, $L=\log P$. Write $I$ for the odd prime indices at most $P$. Assume all $N-i$ have prime factors at most $P$. This is implied by the support requirement in BadFamily. The arguments do not need rank minimality.

For two different prime indices $i,j$ let $d=\gcd(N-i,N-j)$. Keep the ordered pair only if $P^{0.00001}\le d\le P^{0.96}$ and the two quotients are products of two distinct primes in $(\sqrt P,P]$ each. They are automatically coprime to each other. The proposed bound is
$$
 \frac{L^3}{P^2}\sum_{i,j}^{*}\frac{d}{\mathfrak S(Nd)}>0.314,\qquad
 \mathfrak S(m)=2\prod_{p>2}\left(1-\frac{1}{(p-1)^2}\right)
 \prod_{p\mid m,\ p>2}\frac{p-1}{p-2}.
$$
Here $p$ denotes a prime. The lower bound holds even on one smaller family of deficient indices. At fixed $P$ and $P^{5/3}\le X\le P^{1.68}$, the proposed comparison on $I$ gives a value below $0.0777$ for all but $O_A(X/\log^A P)$ even $N\in[X,2X]$, for each fixed $A>0$ and sufficiently large $P$. The strict room for the tolerance follows from the rational upper sum $0.077609$ for the integral on the whole range.

## Reading order for a proof audit

| Topic | Main claim and dependency |
|---|---|
| [Prime moduli](chatgpt-2026-12-19-collisions.md) | Section 3, in particular (6a), gives the upper estimate near $P$. The signed dispersion estimate in section 4 is not used to prove the exact gcd test. |
| [Paired rows](chatgpt-2026-12-19-paired-rows.md) | The same family $C$ has excess at large primes and repeated cofactors, with every full prime power shared internally. |
| [Distribution of the small part](chatgpt-2026-12-19-cofactor-cdf.md) | With $Y$ the logarithm to base $P$ of the part supported on primes up to $\sqrt P$, the proportion with $Y\le u$ is at most $-2\log(1-2u)+o(1)$ for $0\le u<1/2$. This improves $|C|$ to more than $0.2966P/L$. |
| [Selecting one pair per row](chatgpt-2026-12-19-cofactor-moments.md) | Any such selection has a cofactor excess and a lower bound on its second factorial moment. Section 2 gives a pointwise upper sieve for a fixed cofactor. |
| [Counting all pairs](chatgpt-2026-12-19-gcd-energy.md) | A triple pays three cofactor weights. Squaring first and then removing the diagonal and common quotient primes counts each qualifying ordered index pair exactly once. |
| [Fourth moment](chatgpt-2026-12-19-prime-fourth.md) and [average over heights](chatgpt-2026-12-19-gcd-mean.md) | The mean square is taken for each cofactor separately. Section 2 of the average proof permits a different translated grid for each modulus. |
| [Ordinary families](chatgpt-2026-12-19-ordinary-pairs.md) | Many repetitions by themselves occur at ordinary heights. The ordinary-family result is independent of the new exact-gcd mean square. |
| [Cycles](chatgpt-2026-12-19-cofactor-cycles.md) and [simultaneous excess](chatgpt-2026-12-19-joint-excess.md) | The marked primes support short cycles or grids. On $K\ge1.812$ one can retain pairs with simultaneous excess at marked primes and at their cofactors. |
| [Lower-band variant](chatgpt-2026-12-19-mixed-excess.md) | For $5/3\le K\le1.812$ the simultaneous comparison allows both single-prime and pair representations. The two cofactor profiles are different. |

## Checks

From the repository root run the following with Python 3 and assertions enabled.

~~~sh
python3 scripts/collective_20261219.py
python3 scripts/cofactor_bounds_20261219.py
python3 scripts/joint_excess_20261219.py
python3 scripts/mixed_excess_20261219.py
python3 scripts/gcd_window_20261219.py
~~~

The first four programs use rational enclosures for the stated constants. The [last program](../../scripts/gcd_window_20261219.py) tests the counting identity at six finite heights $N$ equal to the smallest even integer above $P^{5/3}$. In each cofactor class it counts ordered pairs of distinct indices and subtracts those sharing a quotient prime. At the first four heights it independently enumerates index pairs, computes their gcds, and checks the resulting quotient factorizations by trial division.

| $P$ | $N$ | Ordered pairs after subtraction | Ordered overlaps removed | Approximate score |
|---:|---:|---:|---:|---:|
| 251 | 9,988 | 12 | 0 | 0.03270881 |
| 1,009 | 101,506 | 130 | 4 | 0.06981680 |
| 5,003 | 1,463,472 | 906 | 4 | 0.06201009 |
| 10,007 | 4,647,006 | 3,624 | 14 | 0.06722030 |
| 50,021 | 67,907,950 | 79,244 | 152 | 0.08423528 |
| 100,003 | 215,454,242 | 120,656 | 142 | 0.07728996 |

The counts are exact. The scores use floating point and truncate the common Euler product at $200000$. The omitted factors have product between $1-1/199999$ and $1$ by comparison with the sum of reciprocal squares. These examples test the counting convention only. The asymptotic comparison has no stated numerical starting point, and none of these tests is a proof of a uniform bound.

## Remaining question

Can the exact gcd statistic on $I$ be bounded above by $0.314+o(1)$ at **each** admissible height, or at every height meeting the project's previous-rank conditions? A positive answer would contradict the lower bound in the band. The mean-square result leaves possible exceptions and does not establish this upper bound. The original target involving the factor $2.27$ has not been established either.

