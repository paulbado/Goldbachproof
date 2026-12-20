# A common witness through the next prime rank and a billion multiplicity checks

**Wall II · 20 December 2026 · finite computation for review**

[Rank sieve](../../scripts/next_rank.cpp) · [Multiplicity sieve](../../scripts/point_billion.cpp) · [Audit](../../scripts/prescribed_audit_20261220.py) · [Previous finite range](chatgpt-2026-12-19-finite-band.md)

## 1. Statements and dependencies

Let $A=4\cdot10^{18}$, $P_0=2\,000\,000\,011$, $T=P_0^2-1=4\,000\,000\,044\,000\,000\,120$. Trial division gives that $P_0$ is the first prime above $2\cdot10^9$.

* The rank sieve covers **every even** $A<N\le T$. The largest value of the least odd prime $\ell$ with $N-\ell$ prime is $4937$, first attained at
  $$
  4\,000\,000\,043\,520\,061\,696=4937+4\,000\,000\,043\,520\,056\,759 .
  $$
* Combining the checks below with the published computation through $A$, for **every even** $32\le N\le T$ there are primes $\ell,q$ with
  $$
  3\le\ell\le\min(9781,\sqrt N),\qquad q>N^{3/5},\qquad q\mid N-\ell .
  $$
  For $N\ge222$ in this range one can require $q>3N^{3/5}$. For $N\ge63276$ one may also take $q=N-\ell$.
* Thus the **same** witness works for all $\sqrt N\le P\le N^{3/5}$ at each such height. In particular every real $7\le P\le P_0$ is covered on $P^{5/3}\le N<P^2$, using the previous finite check for $N<32$. The upper endpoint $P_0^2$ is odd.
* The multiplicity calculation below concerns only the **first billion** even heights above $A$. Both computations keep the prescribed height, with shift zero.

For $9781^2\le N\le A$ we use the bound on the minimal Goldbach partition in [Oliveira e Silva, Herzog and Pardi, Math. Comp. 83 (2014), §2.1, Table 4](https://doi.org/10.1090/S0025-5718-2013-02787-1) and the [author's list](https://sweet.ua.pt/tos/goldbach.html). We have not repeated that computation. Below $9781^2$ the earlier [integer checker](../../scripts/finite_residual_20261219.cpp) was run again. It gives a largest minimum of 1093 and exactly 73 heights with minimum above $\sqrt N$, the last at 63274. For $N\ge63276$ we have $\sqrt N+3N^{3/5}<N$ by dividing by $N$ and comparing each power with $1/4$ before the multiplier 3.

For $6\le N\le63274$ the Python audit sieves the largest prime divisor of each integer, then tries every odd prime $\ell\le\sqrt N$. The complete exception list for $q>N^{3/5}$ is $6,8,12,18,30$. For $q>3N^{3/5}$ the last exception is 220. These are tests of the simultaneous inequalities with a prime **divisor**, allowing composite complements.

## 2. Verification on the new interval

For a block of $n$ consecutive even heights $F+2i$, store the primality of the odd integers
$$
 F-9781+2j,\qquad 0\le j<n+(9781-3)/2 .
$$
Every integer tested exceeds $P_0$ and is below $P_0^2$. Crossing off multiples of all odd primes through $P_0$ is exact. The function $\texttt{start}$ computes the least nonnegative even offset divisible after adding the starting odd value, then divides this offset by two. Its intermediate offset is below $2P_0<2^{32}$. Subsequent additions of a prime to a valid position are below $2^{27}+4889+P_0<2^{32}$. Heights use unsigned 64-bit arithmetic.

For prime $p$ tried in increasing order, the bit at $j=i+(9781-p)/2$ tests precisely $F+2i-p$. Each 64-bit word of unresolved positions is intersected with the complement of the shifted word. In the last partial word only actual positions start active. The final prime emptying a word is its maximum least summand. The first active bit just before this update gives the first position attaining that maximum in the word. The code checks that every block is exhausted. Ordered reduction over blocks breaks ties by the earliest height.

A second run used the smaller cap 4937, blocks of 100000003 even heights, 32771-entry subblocks and prime split 32768. This changes the boundaries and alignment of the bit operations. All 220 blocks passed and gave the same extremum. The Python audit separately checks the record and all 328 original block endpoints using SymPy. Those spot checks do not replace the exhaustive runs.

## 3. Multiplicity on $A<N\le U=A+2\cdot10^9$

The following are separate minima over the billion even heights. They need not occur together.

| Prime index range | Number of primes | Total representations | Minimum per height | Largest least index |
|---|---:|---:|---:|---:|
| 3 to 9999 | 1228 | 57341348459 | 10 | 4801 |
| 400000001 to 400099999 | 5032 | 234954659516 | 93 | 400012891 |

The ranges are disjoint and every index is below $\sqrt N$. Thus there are at least **103 distinct unordered representations** at each height. For $Y=\lfloor N^{.494}/4\rfloor$, the second range lies inside $(Y,2Y]$ from the [window argument](chatgpt-2026-12-20-deterministic-windows.md). Indeed $380000000\le Y<400000001$.

For every index tested the prime complement, when present, exceeds $3N^{3/5}$. Its logarithm exceeds 42. The audit checks these assertions by integer powers and a rational bound on $e$. As $U^{3/5}<145\cdot10^9$, the prime mass of the [deficit note](chatgpt-2026-12-20-semiprime-maximal.md) satisfies
$$
 W_1(N,P)>\frac{103\cdot42}{145\cdot10^9}>2.98\cdot10^{-8}
 \qquad(\sqrt N\le P\le N^{3/5})
$$
throughout this smaller interval.

The second sieve stores a single interval of odd complements. Its upper endpoint is below $(2\cdot10^9+1)^2$. For an index range $[u,v]$ put $w=(v-u)/2$. In a block starting at $F$, a prime complement $F-v+2j$ and an index $u+2k$ contribute at height $F+2(j+k-w)$. This is why the code reads counter $i+w$ for position $i$. Traversing complements in increasing order leaves the least index as the last update. The number of possible indices and their offset bound are both below $2^{16}$.

## 4. Reproduction

~~~sh
g++ -std=c++17 -O3 -Wall -Wextra -fopenmp scripts/next_rank.cpp -o /tmp/next_rank
g++ -std=c++17 -O3 -Wall -Wextra -fopenmp scripts/point_billion.cpp -o /tmp/point_billion
g++ -std=c++17 -O3 -Wall -Wextra scripts/finite_residual_20261219.cpp -o /tmp/finite
/tmp/finite
OMP_NUM_THREADS=8 /tmp/next_rank > /tmp/rank.log
OMP_NUM_THREADS=6 /tmp/point_billion > /tmp/billion.log
python3 scripts/prescribed_audit_20261220.py /tmp/rank.log /tmp/billion.log
~~~

The rank and multiplicity output, omitting the periodic progress lines, was

~~~text
next prime 2000000011, odd sieving primes 98222287, odd indices 1205, chunks 164
N = 4000000000000000002..4000000044000000120 by 2, count 22000000060, max least summand 4937 at 4000000043520061696
N 4000000000000000002..4000000002000000000 step 2, count 1000000000
primes through 2000000000 = 98222287; primes in [3999999999599900003,4000000001999999997] = 56034338
range 3..9999, prime indices 1228, representations 57341348459, min 10 at 4000000000933688398, largest minimum 4801 at 4000000001938673762
range 400000001..400099999, prime indices 5032, representations 234954659516, min 93 at 4000000000783782964, largest minimum 400012891 at 4000000001782381682
~~~

The multiplicity output was reproduced byte for byte. The audit verifies the four extremal positions by direct primality testing. The finite claims are ordinary computational evidence with reproducible exhaustive loops. There is no Lean certificate here, no claim of priority, and no conclusion about unbounded heights.
