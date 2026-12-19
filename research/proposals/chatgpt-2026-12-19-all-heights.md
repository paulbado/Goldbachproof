# Wall II through rank 563 at every height

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main, following d7df21376215d072e78fa9d95576378764c96e74 on the review branch
- **Task ID** Issue #1, Wall II
- **Status** Exhaustive computation for review, outside the Lean kernel
- **Assumptions** Elementary divisibility and exact integer arithmetic. No estimate on prime distributions and no upper bound on $N$.
- **Dependencies** [Checker](../../scripts/deficient_sieve_20261219.cpp), [independent checks](../../scripts/deficient_audit_20261219.py) and [definitions](../../Goldbach/WilliamsonMurII.lean).

## Statement

For every prime $5\le P\le563$ and every even integer $N>P$ the implication
$$
 \operatorname{BadFamily}(P,N)\land\operatorname{MultipleDeficits}(P,N)
 \quad\Longrightarrow\quad\bot
$$
holds by the finite computation below. There is no previous-rank assumption. This is an exclusion at a bounded set of ranks with **no restriction on height**. It differs from the [finite-height result in the residual band](chatgpt-2026-12-19-finite-band.md).

## Reduction to finitely many row divisors

Let $I_H$ consist of odd primes up to $H$. For $i\in I_H$ set
$$
 B_i(H)=\operatorname{oddpart}\!\left(
   \operatorname{lcm}_{j\in I_H,\ j\ne i}|j-i|
 \right).
$$
Here the odd part removes the entire power of two. For $N>P$ even and $i\in I_P$ there is an exact equivalence
$$
 i\text{ deficient at }(P,N)\quad\Longleftrightarrow\quad N-i\mid B_i(P).
$$
Indeed each maximal prime power $q^a\parallel N-i$ must also divide $N-j$ for some other row and therefore $|j-i|$. Conversely if that power divides the lcm, it divides at least one gap and is shared by the corresponding other row. All prime powers in $N-i$ are odd. The equivalence also covers $N-i=1$.

For $L\le P\le H$ we have $B_i(P)\mid B_i(H)$. Thus every deficient row gives a candidate $N=i+d$ with $d\mid B_i(H)$. The definition of $B_i(H)$ uses the actual prime indices, which can remove many factors allowed in the universal lcm up to $(H-3)/2$.

Choose one $i_0\in I_H$ with the largest divisor count, breaking ties by smallest index. If there are two distinct deficient rows, at least one differs from $i_0$. The main pass omits that single index and covers every possible multiple deficit. This remains true if $i_0>P$.

## Why the filters cannot discard a bad family

For a candidate $N=i+d$, let $q>H$ be any sieving prime. If
$$
 N\equiv j\pmod q\quad\text{for some } j\in I_L,
$$
then at every admissible rank $P\in[L,H]$ with $N>P$, $j\le P$ and $q\mid N-j$. The divisor $q>P$ contradicts restricted support. If $N\le P$, that rank is already irrelevant. Only this one-way test is used to discard candidates.

The program lists the prime exponents in each row lcm using the maximum valuation over the gaps. The prime powers are partitioned by base into three disjoint groups and their divisors are listed independently. Each $d$ factors uniquely as $a b c$ in the three lists. The middle list has at most 1024 entries. Since $q>H$, every $b$ is invertible modulo $q$. For fixed $q$ and $u$ the precomputed mask marks the entries $b$ with
$$
 u\equiv (j-i)b^{-1}\pmod q\quad\text{for some }j\in I_L .
$$
Taking $u=ac\bmod q$ implements exactly the test above. It handles up to 1024 different divisors in a single pass through the mask. For rows with fewer than 250000 divisors the program instead directly computes $N\bmod q$ for the first ten sieving primes.

The remaining test uses exact integers. For each surviving $N>L$ visit the odd primes $j\le H$ in increasing order until $j\ge N$. Divide $N-j$ repeatedly by all odd primes strictly below $H$. A nonunit remainder contains a prime at least $H$, and a complete factorization with exactly one factor counting multiplicity gives a prime complement. Either event excludes every rank at least $j$. Otherwise record the running maximum of the prime factors seen to date. When $j$ itself is an eligible rank, all smaller rows have already been processed. A running maximum below $j$ would leave an unresolved candidate and the program would report it. A complement equal to one has zero factors and is handled according to the actual Lean definition.

The divisor values, products and heights use GMP. The machine counters count occurrences. For the intervals used here even the total is below $2^{42}$. The sieve checks that its largest modulus is below $32768$. In the inverse table and the computation of $(q+j-i)b^{-1}\bmod q$, both factors are below $32768+700$ and their product fits a signed 32-bit integer. The small prime powers used to form the budgets divide gaps below $700$.

## Reproduction

With GCC, OpenMP and GMP installed, run from the repository root.

~~~sh
set -eu
g++ -O3 -march=native -fopenmp -std=c++17 -Wall -Wextra \
  scripts/deficient_sieve_20261219.cpp -lgmpxx -lgmp -o /tmp/wall
export OMP_NUM_THREADS=8
unset WALL_EXTRA
while read -r lo hi count
do
  /tmp/wall "$lo" "$hi" "$count"
  WALL_EXTRA=1 /tmp/wall "$lo" "$hi" "$count"
done <<'RANKS'
5 31 90
32 73 90
74 151 90
152 271 90
272 397 90
398 467 90
468 503 90
504 563 110
RANKS
python3 -B scripts/deficient_audit_20261219.py
~~~

The first pass per interval is sufficient for Wall II. The additional pass visits only $i_0$. Together they also account for a possible single deficit. Every bad family has at least one deficient row by pigeonhole. In fact each nondeficient row needs a private prime base strictly below $P$, and two different rows cannot privately own powers of the same base. There are $|I_P|-1$ available odd prime bases for $|I_P|$ rows.

## Counts and cross-checks

The counts are occurrences of row-divisor pairs, with repeated heights allowed. The exact-test columns count survivors of the modular sieve, including candidates subsequently rejected by $N\le L$.

| Rank interval | Omitted $i_0$ | Main divisors | Main exact tests | Extra divisors | Extra exact tests | Unresolved in either pass |
|---|---:|---:|---:|---:|---:|---:|
| 5–31 | 29 | 86 | 69 | 24 | 14 | 0 |
| 32–73 | 67 | 2,752 | 1,105 | 384 | 133 | 0 |
| 74–151 | 3 | 210,176 | 65,455 | 36,864 | 12,007 | 0 |
| 152–271 | 271 | 53,586,432 | 1,261,923 | 8,847,360 | 13,285 | 0 |
| 272–397 | 397 | 4,241,235,968 | 1,118,861 | 1,132,462,080 | 266,257 | 0 |
| 398–467 | 3 | 81,927,397,376 | 3,970,460 | 38,654,705,664 | 2,065,982 | 0 |
| 468–503 | 3 | 299,277,074,432 | 4,350,526 | 154,618,822,656 | 2,422,447 | 0 |
| 504–563 | 3 | 839,898,824,704 | 2,789,754 | 618,475,290,624 | 2,191,966 | 0 |
| **Total** | | 1,225,398,331,926 | 13,558,153 | 812,890,165,656 | 6,972,091 | **0** |

In total the two passes cover 2,038,288,497,582 divisor occurrences. They leave 20,530,244 to the exact test. **No bad family exists for any prime rank from 5 through 563**, even if the previous-rank conditions are dropped.

The audit program independently forms the lcm of the actual gaps, removes its full factor of two, then factors the resulting integer. It compares the results with the C++ prime exponents via their product and divisor count. All 7749 rows across all prime endpoints from 5 to 700 agree. This checks the budgets, not the exclusion of ranks above 563.

For the interval 137–211, three sample rows were also checked by direct modular division in Python, followed by intersecting sets of possible ranks. The C++ version was built with undefined-behavior checks for this test. The results agree for both mask rows and the scalar row.

~~~text
row budgets checked: 7749
row, divisor count, survivors, unresolved: 3 294912 349 0
row, divisor count, survivors, unresolved: 5 491520 607 0
row, divisor count, survivors, unresolved: 179 245760 59223 0
~~~

## Remaining gap and companion estimates

The next prime rank outside this calculation is 569. This does not prove the Lean proposition `WallIIAt 569`, which quantifies over all **larger** ranks. The existing kernel-checked cutoff is unchanged. The check above uses GMP and ordinary compiled code. The main pass was executed before adding the optional `WALL_EXTRA` dispatch. The extra pass calls exactly the same search function.

For large ranks the [deficient-row corollary](chatgpt-2026-12-19-many-deficits.md) gives two necessary conditions for a counterexample in the band. There are separate proposals for [a high-height exclusion](chatgpt-2026-12-19-high-dispersion.md) and [a pointwise large-factor estimate](chatgpt-2026-12-19-factorable-shift.md). Neither bridges the entire infinite range starting at 569. The [residual-band guide](chatgpt-2026-12-19-residual.md) explains which estimates there still have exceptional heights.
