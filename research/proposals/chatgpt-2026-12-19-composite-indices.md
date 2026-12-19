# An arithmetic obstruction to replacing the prime indices by additive estimates

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main, following 4668344725ef03131055ee1bc441953a4673188b on the review branch
- **Task ID** Issue #1, Wall II, collective deficits and first failure
- **Status** A model with deliberately changed indices. It is not a counterexample for primes. Proposed for independent review.
- **Dependencies** The analytic estimates stated below, [the short-gap test](chatgpt-2026-12-19-short-gaps.md) and the elementary probability bounds stated in the proof.

Use the prime number theorem, Mertens, the additive large sieve, Bombieri–Vinogradov
for the genuine primes and the prime exponential sum estimate of
[the pair mean](chatgpt-2026-12-19-pair-mean.md), §2.
The last comparison also uses the elementary edge sieve of §1 of that note and
the harmonic mean (4) of [the small-parts note](chatgpt-2026-12-19-cofactor-cdf.md).

## 1. Statement

Fix $0<\epsilon<1/3$, $P$ sufficiently large, $P^{5/3}\le X\le P^{2-\epsilon}$,
$k=\log_P X$, $L=\log P$, $m=\pi(P)-1$, $M=P/L$. Take
$$
 \eta=\epsilon/8,\qquad a=k-1+\eta,\qquad b=k/2-\eta,\qquad
 \mathcal Q=(P^a,P^b]\cap\mathbb P,\qquad h=\sum_{q\in\mathcal Q}1/q.
$$
Thus $b-a\ge2\eta$, $h=\log(b/a)+o(1)\gg_\epsilon1$ and
$h\le\log(5/4)+o(1)$. For **every** even $N\in[X,2X]$ there exists
$I_N\subset[1,P]$ with the following properties.

1. It has exactly $m$ distinct odd composite indices $i$ coprime to $N$, with
   least prime factor in $(\exp(\sqrt L),\exp(2\sqrt L)]$.
2. Every $N-i$ has some prime divisor in $\mathcal Q$. Every prime power dividing
   any $N-i$ is at most $P^{1-\eta/2}$ and divides at least
   $\lfloor P^{\eta/4}\rfloor$ of these rows. In particular the rows are internally deficient.
3. For $n(q)=\#\{i\in I_N:q\mid N-i\}$ one has
$$
 \sum_{\substack{q\in\mathcal Q\\n(q)<4.4 M/q}}\frac1q=o(1).
$$
   A positive harmonic mass of these high-multiplicity primes lies above $P^{3/4}$.
4. With $e(u)=\exp(2\pi\mathrm i u)$, for every fixed $A>0$,
$$
 \sup_{\alpha\in\mathbb R}\left|
 \sum_{i\in I_N}e(\alpha i)-\sum_{3\le p\le P,\ p\text{ prime}}e(\alpha p)
 \right|\ll_{A,\epsilon}P L^{-A}.                                    \tag{1}
$$
5. Write $C_N(y;d,r)=\#\{i\in I_N:i\le y,\ i\equiv r\pmod d\}$.
   For $D=P^{1-b-\eta/4}$ one has for every fixed $A>0$
$$
 \sum_{d\le D}\max_{(r,d)=1}\max_{y\le P}
 \left|C_N(y;d,r)-\frac{\pi(y)}{\varphi(d)}\right|\ll_{A,\epsilon} P L^{-A}.       \tag{2}
$$
   In addition, for primes $\sqrt P/L^B<q\le P^{1-\eta/2}$ in every residue class
   one has $C_N(P;q,r)\ll_\epsilon M/q$ for every fixed $B$.

Outside $O_\epsilon(X/L^3)$ heights, the **same** construction satisfies (2) at
$D=\sqrt P/L^{A+10}$ for every fixed $A>0$. At these heights it also satisfies
$$
 \frac{L^3}{P^2}\sum_{i,j\in I_N}^{*}
 \frac{\gcd(N-i,N-j)}{\mathfrak S(N\gcd(N-i,N-j))}>0.61,                 \tag{3}
$$
with exactly the ordered-pair restrictions in [the gcd test](chatgpt-2026-12-19-gcd-energy.md).
Thus even its $0.314$ lower bound is exceeded.

These are genuine integer factorizations in the prescribed window with deliberately
changed indices. None are examples of BadFamily, which prescribes the primes.
The obstruction concerns the stated tests only. In particular (2) controls reduced
classes and imposes no primality constraint on the individual indices.

## 2. A rough composite selector

Put $z=\exp(\sqrt L)$, $V(y)=\prod_{p\le y}(1-1/p)$,
$W=V(z)-V(z^2)\asymp L^{-1/2}$, and let $c(i)$ be the indicator that the least
prime factor is in $(z,z^2]$. Use
$$
 u(i)=\frac{m\mathbf1_{\sqrt P<i\le P}}{W\log i\int_{\sqrt P}^P dx/\log x},
 \qquad F(i)=u(i)c(i),
$$
with $u(1)=0$. The support consists of odd composites because $z^2<\sqrt P$.
We have $u(i)\ll L^{-1/2}$, also in total variation.

Here is the elementary sieve estimate used below. Set $\tau=\eta/8$.
Expand each of the two roughness indicators defining $c$ by inclusion-exclusion
truncated just before $j=\lfloor\tau\sqrt L/2\rfloor$ primes. All resulting
squarefree products, including those at order $j$, are at most $P^\tau$.
The unsigned error is bounded by the order-$j$ sum, of harmonic mass at most
$$
 (\sum_{p\le z^2}1/p)^j/j!\ll_\epsilon \exp(-c_\epsilon\sqrt L\log L).
$$
In a reduced class modulo $d\le\sqrt P$ omit primes dividing $d$ in this expansion.
The density for the cutoff $y=z$ or $z^2$ is
$V(y)d/\varphi(d)\,(1+O(L/z))$, since the omitted factors above $y$ have
total reciprocal mass $O(L/z)$. Counting residues costs $O(P^\tau)$ in endpoint errors.
Consequently for $t\le P$, $(r,d)=1$, with $E=\exp(-\sqrt L/2)$,
$$
 \sum_{i\le t,\ i\equiv r(d)}F(i)
 =\frac{W}{\varphi(d)}\int_1^t u(x)dx
 +O_\epsilon(P E/\varphi(d)+P^\tau).                                 \tag{4}
$$
If an additional condition $i\equiv v\pmod q$ is imposed with $q>z^2$ prime,
$q\nmid d$, the integral and the $PE$ error are divided by $q$, and the endpoint
error stays unchanged. This holds also for $v=0$. These assertions follow by
the Chinese remainder theorem and partial summation. The numerator of the main
term in (4) equals $\pi(t)+O_A(P L^{-A})$ uniformly, by the quantitative prime
number theorem and the discarded interval up to $\sqrt P$. At $t=P$ the numerator
is exactly $m$.

Select indices independently with probabilities
$$
 p_i=(1+\xi)F(i)\frac1h\sum_{q\in\mathcal Q}\mathbf1_{q\mid N-i},
 \qquad \xi=\exp(-L^{1/4}).                                           \tag{5}
$$
There are at most two designated divisors per row since $3a>k$ with a fixed gap.
Thus $p_i\ll_\epsilon L^{-1/2}<1$ eventually.
For $d\le D_0=P^{1-b-2\tau}$ all $q\in\mathcal Q$ exceed $d$.
Apply (4) with the additional condition and sum in $q$.
The accumulated endpoint error over $d\le D_0$ is
$O_\epsilon(D_0P^{b+\tau})=O_\epsilon(P^{1-\tau})$.
Since $\sum_{d\le D}1/\varphi(d)\ll\log(2D)$, the probabilities satisfy
(2) up to $D_0$. Their total is $(1+\xi)m+o(\xi m)$, using the exact integral.
For each designated $q$, keeping just its own summand in (5) gives
$$
 \sum_{i\equiv N(q)}p_i\ge(1-o(1))\frac m{hq}                        \tag{6}
$$
uniformly, as $P^{b+\tau}=o(M)$. For every prime
$P^{.49}<q\le P^{1-\eta/2}$ and every class,
$p_i\ll_\epsilon F(i)$ and (4) with $d=1$ give an upper bound
$O_\epsilon(M/q)$ for its expected size.

## 3. Fourier comparison at every height

For arbitrary fixed $A$ choose $C$ sufficiently large in terms of $A$.
On the arcs $|\alpha-r/d|\le L^C/P$, $d\le L^C$, use (2) for the probabilities
to arbitrarily high precision. Only reduced classes occur in their support,
and the primes in nonreduced classes are divisors of $d$. Comparing with
Bombieri–Vinogradov for the genuine primes and applying partial summation
therefore gives the comparison (1) on those arcs.

Off the arcs take a Dirichlet approximant $r/d$ with $L^C<d\le 2P/L^C$,
$(r,d)=1$ and $|\alpha-r/d|\le d^{-2}$, using the ceiling of $P/L^C$
as the denominator bound. The prime sum is $O_A(P L^{-A})$ by the
Vinogradov–Vaughan estimate quoted in the pair-mean note.
Expand $c(i)$ as in §2. The discarded part costs $O_{A,\epsilon}(P L^{-A})$
even summed with the divisor multiplier, which is bounded per index.
Each term with squarefree product $f$ and designated prime $q$ is supported on a
single progression modulo $fq$, and $q>P^\tau\ge f$ makes this decomposition unique
apart from the two roughness cutoffs. Geometric summation and partial summation
bound the remaining Fourier sum by a constant times
$$
 \sum_{n\le Y}\min(P/n,\|n\alpha\|^{-1})
 \ll (P/d+Y+d)L^2,\qquad Y=P^{b+\tau}.
$$
Indeed on any block of length $\lfloor d/2\rfloor$ the frequencies are separated
by $1/(2d)$. The first block starting at 1 is separated from zero as well.
Each block costs $O(d\log d)$ apart from the nearest point to zero, which
costs $O(P/(jd))$ on subsequent blocks numbered $j\ge1$.
This proves (1) for the probabilities.

## 4. Full square-root level at ordinary heights

For $d\le\sqrt P$ put
$$
 T_{d,r}(t)=\sum_{i\le t,\ i\equiv r(d)} F(i)
 \sum_{q\in\mathcal Q}(\mathbf1_{q\mid N-i}-1/q).
$$
Let $\mathbb E_X$ denote averaging over **all** integers $N\in[X,2X]$.
On any index interval $J$, expansion in nonzero additive frequencies $v/q$,
the dual additive large sieve, and Parseval modulo $q$ give
$$
 \mathbb E_X\left|T_{d,r}(J)\right|^2
 \ll_\epsilon (1+P^{2b}/X)
 \left(1+\frac P{dP^a}\right)
 \sum_{i\in J,\ i\equiv r(d)}|F(i)|^2.                               \tag{7}
$$
Indeed each joint class modulo $d$ and $q$ has at most $1+P/(dq)$ indices
and $\sum_{q\in\mathcal Q}1/q=h$. Here $q>d$ and $P^{2b}/X\le1$.
Decompose prefixes into dyadic intervals, using Cauchy–Schwarz for their
$O(L)$ terms. At each dyadic scale the intervals partition the indices.
Bounding the maximum over residues by a sum of squares gives
$$
 \mathbb E_X\max_{r,t}|T_{d,r}(t)|^2
 \ll_\epsilon L^2 P(1+P^{1-a}/d).
$$
Consequently
$$
 \mathbb E_X\sum_{d\le D}\max_{r,t}|T_{d,r}(t)|
 \ll_\epsilon L\sqrt P\big(D+\sqrt{DP^{1-a}}\big).
$$
By Markov with multiplier $L^4$ and a union over dyadic $D$ this last bound,
multiplied by $O(L^4)$, holds simultaneously for every $D\le\sqrt P$
outside $O(X/L^3)$ heights. At $D=\sqrt P/L^{A+10}$ this is $O_{A,\epsilon}(P L^{-A})$
because $a>2/3$. Combining (4) with (5) proves the asserted stronger (2)
for the probabilities. No averaging in the threshold $P$ is asserted.

## 5. Rounding, coprimality and internal deficiency

Independent Bernoulli rounding changes all prefix counts in all classes modulo
$d\le\sqrt P$ by $O(\sqrt P L)$ apiece with positive probability, by Hoeffding
and a union bound. The same applies to the real and imaginary parts of the Fourier
sums on a mesh of step $P^{-3}$, hence everywhere by the trivial derivative
bound $O(P^2)$. Chernoff bounds simultaneously preserve the upper bound for all
classes of primes in §2 and the lower bound (6) with relative loss $o(1)$,
since the comparison sizes are at least $\gg_\epsilon P^{\eta/2}/L$.
The cost of the prefix errors summed over $d$ is admissible for both levels of (2).
Fix such a rounded set.

Remove indices sharing a prime divisor with $N$. Roughness bounds their number by
$O(PL/z)$. Remove rows with $q^2\mid N-i$ for a designated $q$, costing
$O(P^b+P^{1-a})$. Now for any designated divisor on a surviving row,
$(N-i)/q\le2P^{1-\eta}$ and $q$ is coprime to this quotient. All prime powers
are at most $P^{1-\eta/2}$. Repeatedly remove rows containing a prime power occurring
positively fewer than $T=\lfloor P^{\eta/4}\rfloor$ times. The total charge
is at most $TP^{1-\eta/2}$ since each integer can trigger removal once.
All removals so far cost $o(\xi m)$. To reach exactly $m$ indices,
repeatedly delete any row containing no prime power of current multiplicity $T$.
At most $TP^{1-\eta/2}=o(m)$ rows are ineligible at each step.
This procedure preserves the threshold $T$.

Any deletion of $R=O(\xi m)$ indices preserves both (1) and (2).
For (2), the contribution of the deleted set $J$ to the sum of maximum counts
is bounded by
$$
 O\left(RL+\sqrt{PR}\,L^{3/2}\right).
$$
Indeed prefixes cost at most the entire deleted count in each class.
Expand in additive characters, take absolute values, and group the fractions by
their reduced denominator $f\le\sqrt P$. The zero frequency costs $O(RL)$.
For the others the coefficient is at most $O(L/f)$. Apply Cauchy–Schwarz with
$\sum_{f\le\sqrt P}\varphi(f)/f^2\ll L$ and the direct additive large sieve
on the reduced fractions for $\sum_{i\in J}e(i\alpha)$.
Finally each deleted row affects at most two designated counts, so (6) proves
property 3 since $1/\log(5/4)>4.4$. The harmonic mass of $\mathcal Q$ above
$P^{3/4}$ is $\gg_\epsilon1$ by $b-a\ge2\eta$ and $b\ge5/6-\eta$.

## 6. The exact gcd statistic

Use the stronger (2) at a good height. Let $Y_i$ denote the logarithm to base $P$
of the part of $N-i$ supported on primes at most $\sqrt P$, with multiplicity.
Then
$$
 \sum_{i\in I_N}Y_i\le(1/2+o(1))M.
$$
Indeed for primes up to $\sqrt P/L^B$ use (2) with $A=3$, $B=13$, and Mertens.
Primes dividing $N$ never occur. The remaining primes up to $\sqrt P$
cost $O_\epsilon(M\log L/L)$ by the individual class bound in §1.
Powers $p^j$ with $j\ge2$ contribute $o(P)$ before division by $L$,
by dominated convergence with summable majorant $2\log p/p^j$ for their
normalized log mass. Use at most $1+P/p^j$ occurrences and at most $m$
for each fixed power. No powers exceed $P$.

No row can have three prime factors above $\sqrt P$ even with multiplicity,
because it has a designated prime above $P^a$ and $P^{a+1}>2X$.
A row with just one such factor has $Y_i\ge k-b-o(1)\ge5/6$ for large $P$.
On a double row put $N-i=dqr$ with $\sqrt P<q<r$ prime.
Then $Y_i=\log_P d<1/2$ since $d\le2P^{k-a-1/2}$. Thus, counting these rows by $A_d$,
$$
 \frac1M\sum_d(5/6-\log_P d)A_d\ge 1/3-o(1).
$$
Remove $d<P^{.00001}$. Such rows have no factor in
$(3P^{.00001},P^{1/8-\xi_0}]$ for small fixed $\xi_0>0$. Their number is
at most $(.00016+o(1))M$ by the elementary square in §1 of the pair-mean note,
which uses just (2) at moduli $\le P^{1/2-4\xi_0}$, after omitting primes
dividing $N$. Here $m/\pi(P)=1+O(1/\pi(P))$ and the change of main term in
the expanded square is negligible.

All remaining $d$ are odd and coprime to $N$. From (4) of the small-parts note
and partial summation,
$$
 \frac1L\sum_{d\le\sqrt P,\ (d,N)=1}
 \frac{\mathfrak S(Nd)}d (5/6-\log_P d)^2
 =\int_0^{1/2}(5/6-t)^2dt+o(1)=13/72+o(1).
$$
Cauchy–Schwarz gives
$$
 \frac{L^3}{P^2}\sum_{P^{.00001}\le d\le\sqrt P}
 \frac d{\mathfrak S(Nd)}A_d^2
 \ge\frac{(1/3-.00016)^2}{13/72}-o(1)>.61.
$$
For each row at $d$, the diagonal and all other rows sharing a quotient prime
number at most $1+2P/(d\sqrt P)$, by spacing modulo $dq$ or $dr$.
Since $d\le\sqrt P$, $\mathfrak S(Nd)\gg1$ and $\sum A_d\le m$,
their contribution is $o(1)$ in this normalization. Every remaining ordered
pair has exact gcd $d$, with both quotients products of distinct primes
in the requested range, and it is counted just once. This proves (3).

## 7. The short-gap test on the constructed indices

One can check a stronger local obstruction at these same heights. Use
[the short-gap test](chatgpt-2026-12-19-short-gaps.md) on $I_N$. Its proof in
section 3 works for arbitrary distinct indices once the first moment is supplied.
Here restrict the sum to $P^{.00001}\le d\le\sqrt P$ and take
$\omega=5/6-\log_P d$ and $B=1/3-.00016$ by section 6 above.
The first two integrals over $0\le\log_P d\le1/2$ are $7/24$ and $13/72$.
Formula (5) of that note gives
$
 A_4(I_N)\ge\frac4{13/72}
       \left(\frac13-.00016-\frac{7}{24\cdot16}\right)^2
         -\frac{1/2}{64}-o(1)>2.18 .
$
The omitted terms of the score are nonnegative. Consequently an upper bound
such as $1.04+o(1)$ for genuine primes would have to use some information
beyond these properties of the indices.

## 8. Meaning for first failure

For prime $P$ and $2X\le P^{2-\epsilon}$ this construction coexists at
$\gg_\epsilon X/L$ even heights with the genuine same-height rank witnesses
of [the ordinary-core note](chatgpt-2026-12-19-ordinary-core.md). Its proof uses
only three witness rows to cover all smaller ranks. If desired one may adjoin
these three prime indices and delete the same number of eligible composite
indices in §5. All numerical assertions about distributions and excess survive.
The inserted witness rows are smooth below $P$, but need not be internally deficient.
In particular a predecessor prime above $P/2$ cannot divide two distinct odd rows.

The construction depends on $N$. It supplies an obstruction to using (1), (2),
collective repetition and the lower bound (3) as substitutes for primality of
every index. It does not reproduce all possible prime estimates, and does not
exclude any height for the genuine prime index set.
