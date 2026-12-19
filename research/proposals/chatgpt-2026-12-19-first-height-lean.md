# First failing rank, least height and two shifted rows

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** c34b19baeac956ebeeed50041432e62bf794be3e on the review branch
- **Task ID** Issue #1, Wall II, arithmetic restrictions
- **Scope** First-failure reductions and a finite computation. Neither wall is closed in full.
- **Check** [Integer computation](../../scripts/first_rank_gap_20261219.py)

## 1. Which witness one may choose

Write $P$ for the prime rank, $p$ for the preceding odd prime and $N$ for an even height. A bad family requires $N>P$ and, for every odd prime $i\le P$, that $N-i$ be nonprime with all prime factors strictly below $P$. A row is deficient when each prime power on it occurs on a second row. Wall II concerns two or more such deficiencies.

The Lean theorem [goldbach_of_firstHeight](../../Goldbach/WilliamsonFirstHeight.lean) allows the following order of choice when proving the global implication. Choose the least failing prime rank at least five, then the least bad height there. The guard $6\le M$ at the smaller ranks remains in force. The earlier small-rank and Wall I hypotheses are retained. The remaining Wall II hypothesis only has to exclude a witness satisfying **both** minimalities. The previous-rank conditions and the bound $N\le P+\mathrm{deficitBudget}(P,1)$ hold for this witness. In fact, given these same other hypotheses, the proof recovers the original Wall II implication by descent if handed any counterexample to it.

Changing the rank can change the height in either direction. Even at fixed rank, passing to the least height need not preserve $P^{5/3}\le N\le P^{1.68}$. Thus a contradiction proved only at a least height in that band needs a separate argument outside the band. Sections 2–5 do not move the original candidate to its least height.

At a least height, for every positive even $h\le N-2P$, success at $N-h$ produces $N=j+h+mr$ with $j\le P$ an odd prime, $m>0$, $r\ge P$ prime. Hence $j+h$ is composite or exceeds $P$. This is the exact content of the shifted test in that file.

## 2. The previous owner at neighbouring heights

At any bad height of a first failing rank, write $N=u+bp$ with $3\le u\le p$ prime and $b\ge3$ odd. The representation follows from the previous-rank conditions. Since $P-3<2p$, at most one odd index in $[3,P]$ has complement divisible by $p$.

Take any even $0<h\le P-p$. At rank $p$ and height $N-h$ there is a witness $N-h=j+mr$ with $j\le p$ prime and $r\ge p$ prime. If $r<P$ then $r=p$, hence $j+h=u$. Otherwise $j+h\le P$ is composite with $r\mid N-(j+h)$. When $P-p\ge6$, some $h$ among $2,4,6$ forces the composite alternative. Otherwise $u,u-2,u-4,u-6$ would all be odd primes at least three, impossible modulo three.

[WilliamsonShiftedRows.lean](../../Goldbach/WilliamsonShiftedRows.lean) also treats narrow gaps using $N+2$. For the two shifts $N\pm2$, either there is a nonprime index $1\le t\le P$ with $N-t$ divisible by a prime at least $P$ and $t\pm2$ a prime index at rank $p$, or $u=5$. In the last case $N-4$ allows the additional position $P+2$ only if $P=p+2$. These boundary cases matter. A witness at $t=1$ does not give a composite index.

## 3. A strict cofactor decrease

[WilliamsonCofactorDrop.lean](../../Goldbach/WilliamsonCofactorDrop.lean) gives the following arithmetic restriction. Suppose $d\mid b$, $1<d$, $2d<b$, and an odd prime $s\le p$ satisfies
$$
         (b+2)s>N-3,\qquad s+4d\le P+2 .
$$
Then some positive even $h<4d$ with $d\mid N-h$ gives
$$
 N=i+h+mr,\qquad i\le s\text{ an odd prime},\qquad i+h\le P\text{ composite},
 \qquad r\ge P\text{ prime},\qquad 1\le m\le b-2\text{ odd}.
$$
In particular $r\ge(N-P)/(b-2)$. The statement does not require prime $d$.

Indeed take $h_0=2((N/2)\bmod d)$ and $h_1=h_0+2d$. For each of the two shifts the witness at rank $s$ has $m\le b$ since the next odd cofactor is excluded. If $m=b$, then $d\mid i$ and primality forces $i=d$. Both shifts cannot have $m=b$ since this would give $b\mid2d$. At the other shift, $m\le b-2$. If $r<P$ then $r\le p$ and $i+h=N-mr\ge u+2p>P$, a contradiction. Thus $r\ge P$. Badness forces the translated index to be composite, excluding the zero shift.

This supplies an interior **nonsmooth composite** witness. It does not force a nonsmooth prime index. The hypotheses on $s$ and $d$ are explicit and are not asserted for every height.

## 4. A sharper count of absences

[WilliamsonTopRows.lean](../../Goldbach/WilliamsonTopRows.lean) uses the candidate
$$
 t_r=3+((N-3-r)\bmod 2r)
$$
for an odd prime $r<P$ with $2r>P-3$ and even $N\ge P+2$. It is the only possible odd row in $[3,P]$ divisible on the complement by $r$. Count $r$ if $t_r>P$ or $t_r$ is nonprime. This set is exactly the absent primes in that upper range. For a bad family it contains all geometric absences from the earlier Lean bound. If its size is $a_*$, then every $k\le 1+a_*$ satisfies
$$
               (N-P)^k\le \mathrm{deficitBudget}(P,k).
$$
At $P=13,N=128$ there is no geometric absence, yet $r=7$ has only the composite candidate $9$. This illustrates the difference between the tests. The example is not bad, since $128-5=3\cdot41$.

There is also an affine description. For $s\le r\le p$, $2s>P$, $(b+2)s>N-3$, the only possible odd index is $u+b(p-r)$. The exact equivalence is in [WilliamsonShiftedRows.lean](../../Goldbach/WilliamsonShiftedRows.lean).

## 5. An exclusion for a first failure with $p\mid N$

**Result.** Using the published maximal prime gaps in Table 8 below, at a first failing prime rank $5\le P\le4\cdot10^{18}$ there is no bad family satisfying
$$
                  P^{5/3}\le N\le P^{42/25},\qquad p\mid N .
$$
The large endpoint limits the rank, not the height. The argument does not use the published verification of Goldbach up to a height cutoff. The table of gaps is an external computational input. The finite enumeration is run in Python. The general implications are in [WilliamsonFirstRankGap.lean](../../Goldbach/WilliamsonFirstRankGap.lean).

For every odd prime $s<u$, success at rank $s$ gives $N=i+mr$ with $3\le i\le s<u$ and $s\le r\le p$ prime, using badness at rank $P$. Hence $mr>bp$, so $m>b$ and parity gives $m\ge b+2$. Therefore
$$
        (b+2)s+3\le N,\qquad (b+2)(p-s)\ge p+3 .
$$
This implements the jump in [the earlier argument](chatgpt-2026-12-19-rank-jump.md). Since $p(b+2)\le N+2p$, **every** odd prime $s\le p$ satisfying $(N+2p)(p-s)<p(p+3)$ forces $u\le s$.

When $p\mid N$, the index $u$ equals $p$. For $s$ the prime immediately before $p$, the stronger necessary condition is
$$
                 (N+p)(p-s)\ge p(p+3).                         \tag{1}
$$
Moreover $r$ cannot equal $p$ since then $p\mid i$ with $0<i<p$. Thus $r=s$ and
$$
       i=1+((N-1)\bmod s)\quad\text{is an odd prime in }[3,s].  \tag{2}
$$
This convention includes $i=s$.

### The large ranks

The theorem `scaled_gap_test` shows that
$$
  99P\le100p,\quad 100P\le N,\quad 20N(p-s)\le19P^2
  \quad\Longrightarrow\quad (N+2p)(p-s)<p(p+3).
$$
Indeed the left product is at most $1.02\cdot.95 P^2$, while $p^2\ge.99^2 P^2$. This contradicts (1) under divisibility.

Use T. Oliveira e Silva, S. Herzog and S. Pardi, [Math. Comp. 83 (2014), Table 8, p. 2050](https://doi.org/10.1090/S0025-5718-2013-02787-1) ([table in the paper](https://denisevellachemla.eu/empirical-verification-of-the-even-CG.pdf#page=18)). The following upper envelopes for consecutive prime gaps follow from the records through each right endpoint. They bound both $P-p$ and $p-s$ since both gaps start below $P$.

| Lower rank $L$ | Upper rank | Gap bound $G$ |
|---:|---:|---:|
| $30\,000\,000$ | $120\,000\,000$ | 220 |
| $120\,000\,000$ | $10^9$ | 282 |
| $10^9$ | $10^{11}$ | 464 |
| $10^{11}$ | $4\cdot10^{18}$ | 1476 |

The [extension checker](../../scripts/previous_gap_extension_20261219.py) verifies $100G\le L$, $L^2\ge100^3$ and $(20G)^{25}\le19^{25}L^8$ in each line. Since $N\le P^{42/25}$, these imply all three scaled inequalities. The checker takes the four gap bounds as inputs.

In fact, throughout $30\,000\,000\le P\le4\cdot10^{18}$ the same divisibility exclusion holds in the additional range $100P\le N\le P^2/1554$. Indeed $20\cdot1476<19\cdot1554$. In particular the upper exponent can exceed $1.68$ at high ranks.

Even for $p\nmid N$, take $s$ immediately below $u$ when $u>3$. The argument bounds the possible location of the owner by
$$
                  p-u>\frac{19P^2}{20N}-G.
$$
For example, throughout $10^{18}\le P\le4\cdot10^{18}$ this excludes $p-u\le545000$, since $(20(545000+1476))^{25}<19^{25}(10^{18})^8$. The case $u=3$ clearly also lies outside this short interval.

### The finite part

For $P<74$ apply the existing [small_ranks_clear](../../Goldbach/WilliamsonSmallRanksData.lean) to the previous-rank conditions. For $74\le P\le30\,000\,000$, the extension checker generates the consecutive primes. It skips a rank only if the actual gaps already meet the three sufficient conditions uniformly in the band. Otherwise the candidates have $N=2cp$, $N\ge3p+3$, $P^5\le N^3$ and $N^{25}\le P^{42}$. By (1) one must have
$$
 c>\left\lfloor\frac{p+2-(p-s)}{2(p-s)}\right\rfloor .
$$
This gives an exact lower endpoint. The upper endpoint is located by integer bisection. After (2), test $N-\ell$ for odd primes $\ell\le P$ by trial division. Any prime factor $\ge P$ invalidates badness. The table of trial divisors suffices since $N<P^2$.

| Quantity | Result |
|---|---:|
| Prime ranks tested | 1,857,838 |
| Ranks skipped by the sufficient inequalities | 1,856,868 |
| Pairs $(P,N)$ left after (1) | 92,742 |
| Pairs left after (2) | 26,367 |
| Largest index needed for a witness | 41 |
| Largest rank requiring trial division | 4,652,513 |
| Survivors | 0 |

The separate [first million check](../../scripts/first_rank_gap_20261219.py) omits the power shortcut. It starts with 43,678,349 pairs $(P,N)$ in the divisible slice with $74\le P\le10^6$. Of these, 69,812 pass (1) and 20,765 pass (2) as well. All of the latter have a witness by index 41. These fractions must not be applied to $p\nmid N$.

Run both scripts with normal Python 3 assertions enabled. The computations certify the stated finite comparisons independently of the analytic estimates. They do not bound the weighted prime-pair sum or rule out the remaining owner positions.

## Verification boundary

[Branch check at 693c51c](https://github.com/paulbado/Goldbachproof/actions/runs/50495718445) built the five new Lean modules with their dependencies. The 25 printed axiom reports for the new results list only subsets of `propext`, `Classical.choice` and `Quot.sound`. The check targeted the new modules. The Python enumeration and the published gap records were not formalized. In particular no axiom representing the analytic profile, the gap table or a wall closure was introduced into those proofs.

The independent [local exceptional-set argument](chatgpt-2026-12-19-sparse-local.md) is also outside Lean and uses additional analytic estimates.
