# Wall II: pinching the small-factor log mass at K-1

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-22
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / Lemma Ω / deterministic small-factor mass
- **Status:** exact reduction and unconditional average calculation, with a new conditional pointwise criterion. The analytic pair envelope remains a proposal awaiting cross-audit. No closure claimed.
- **Assumptions:** For the pointwise criterion only: the uniform pair-envelope estimate (1)/(2) in [PR #55](https://github.com/paulbado/Goldbachproof/pull/55), head 18b08023caec825ed19c9c715b7c811b6905dc24. We use its full-row distinct-prime-pair version, not the selected-pair lower bound. For the conversion to Ω use the effective small-prime lower mass in PR #58 §4 and its comment of 13:15 UTC (Akbary–Hambrook, Cor. 1.4 (1.3), arXiv:1309.2730v2), or Lemma T in docs/distribution-profile.md with ordinary BV. The average calculation below uses only the classical effective PNT, Mertens' reciprocal-prime estimate, and elementary unique factorization.
- **Dependencies:** docs/distribution-profile.md §1, docs/large-sieve-plus.md (scope comparison), PR #55, PR #58, issue #1 comment 13:35 UTC (factorial moment proposal, read but not assumed).

## Statement

Fix the critical block $X=\lceil P^{5/3}\rceil$,
$X\le N\le2X$, $N$ even, where $P$ is an odd prime and
$L=\log P$, $K_N=(\log N)/L=5/3+O(1/L)$.
For each odd prime row $\ell\le P$ define its complete small-prime
part, including powers,
$$
b_\ell=\prod_{p\le\sqrt P}p^{v_p(N-\ell)},\qquad
s_\ell=\frac{\log b_\ell}{L}.
$$
Set $\delta=1/500$ and define the moving window
$$
\mathcal W_\delta(N)=
\{\ell:\ K_N-1-\delta\le s_\ell\le K_N-1-\delta/4\},
\quad
w_\delta(N)=\frac{L}{P}|\mathcal W_\delta(N)|.
$$
The following are distinct statements.

1. **Pointwise pinching implication (conditional only on the pair envelope).**
Uniformly in the critical block,
$$
\frac{L}{P}\#\{\ell\in\mathcal W_\delta(N):
  \text{some prime }q>P\text{ divides }N-\ell\}
\ \ge\ w_\delta(N)-135\delta^2-o(1).
\tag{1}
$$
In particular every BadFamily would have
$w_\delta(N)\le 135\delta^2+o(1)=0.00054+o(1)$.
The same argument for any fixed $0<\delta<1/4$ gives
a quadratic upper bound on this left-sided window under BadFamily.

2. **A new sufficient condition.** It suffices, in addition to the
pair envelope, to prove the deterministic small-factor window lower
bound
$$
\inf_{N\in[X,2X],\,N\ {\rm even}}w_\delta(N)\ge 1/1000-o(1).
\tag{W}
$$
This gives at least $(0.00046-o(1))P/L$ distinct prime-witness rows,
hence the uniform saving $\eta=1/2500$ in Lemma Ω at this critical
block. It is not a claim about the whole Wall II band.

3. **Unconditional mean check, analytically and not a heuristic.**
Write $\mathbb E_N$ for the uniform average over even $N$ in this
block. Then
$$
\liminf_{P\to\infty}\mathbb E_N w_\delta(N)
\ge
\int_{2/3-\delta}^{2/3-\delta/4}
\frac{1-\log(2s)}{5/3-s}\,ds
>0.00105.
\tag{2}
$$
The same lower bound holds when counting only rows with a prime
factor $>P$. In fact the underlying estimate is uniform in each
fixed odd prime index $\ell\le P$. This checks the scale of (W)
but supplies no deterministic lower bound at exceptional N.

## Proof or derivation

### A. Geometry forced by the small-factor window

Let $R_\ell=(N-\ell)/b_\ell$. Its prime factors all exceed
$\sqrt P$ and
$$
\frac{\log R_\ell}{L}
=\frac{\log(N-\ell)}{L}-s_\ell
\in [1+\delta/4-O(P^{1-K_N}/L),\,1+\delta].
\tag{3}
$$
The left inequality uses $\ell\le P$; its upper endpoint is exact.
In particular $R_\ell>P$ for sufficiently large $P$. Since
$1+\delta<3/2$, $R_\ell$ has either one or two prime factors
counted with multiplicity. If it has one, that prime exceeds P
and is a witness. If it is the square of a prime $q>\sqrt P$,
each $q^2>P$ can divide at most one of the rows, and
$q\le\sqrt N\le\sqrt{2X}$.
The number of all such rows is $O(P^{5/6})=o(P/L)$,
uniformly, without any distribution statement for primes.
In the remaining case $R_\ell=qr$ with distinct primes
$\sqrt P<q<r\le P$; the upper bound $r<P^{1/2+\delta}<P$
follows from (3).

Writing $t=\log q/L$, $u=\log r/L$, each such row contributes
one pair in the narrow triangle strip
$$
\mathcal A_{\delta,\zeta}=
\{1/2<t<u,\quad 1+\delta/4-\zeta\le t+u\le1+\delta\}
$$
for any fixed $\zeta>0$ and all sufficiently large P. Use
$0<\zeta<\delta/4$. The area of the region
$t,u>1/2$, $t<u$, $t+u\le1+d$ is $d^2/4$
(by reflection of the right triangle).
Thus
$$
|\mathcal A_{\delta,\zeta}|
=\frac{\delta^2-(\delta/4-\zeta)^2}{4}.
\tag{4}
$$
This area is inside the pair domain of PR #55 because
$1+\delta<K_N$ eventually. We may use either its continuous-test
bound (1), approximating the strip from outside by continuous
functions, or its cell bound (2) covering the strip with all
intersecting geometric cells. Boundary lengths are bounded and
the mesh tends to zero; no arbitrary point-set area assertion
is needed. In the limit the unweighted pair count, normalized
by $L/P$, is at most
$$
\frac{32}{(2-5/3)^2}
\int_{\mathcal A_{\delta,\zeta}}\frac{dt\,du}{t}
\le576\,|\mathcal A_{\delta,\zeta}|.
$$
Each row being counted gives exactly one unordered pair.
There is no hidden assumption about BadFamily, private factors,
the small prime factors of N, or the distribution over N.
First let P tend to infinity for fixed $\delta,\zeta$, then
$\zeta\downarrow0$. The limit upper bound becomes
$576(15\delta^2/64)=135\delta^2$. Adding the discarded square rows
gives (1). The uniformity in even N comes from the stated
uniformity of the envelope, not from an averaged estimate.

The gap from the proposed window lower bound in (W) is
$$
1/1000-135(1/500)^2=23/50000=0.00046>1/2500.
$$
Each witness row contributes at least $L$ of log mass outside
the cutoff P; large-prime log mass inside the cutoff therefore
has the uniform bound
$$
\Sigma_{\rm large}(N)\le (K_N-\tfrac12-1/2500+o(1))P.
$$
More explicitly, the sum of all row logs is $(K_N+o(1))P$;
the small-prime first-power mass up to $D_0=\sqrt P/L^{10}$
is $\ge(1/2-o(1))P$ by Lemma T or the effective argument
of PR #58, and the outside witness mass is disjoint from both
parts. There is a strict margin before the stated slack.
This is precisely a sufficient pointwise condition for Ω in
the block. It does not give Ω until (W) and the pair input hold.

### B. The window has the right size in an unconditional *height average*

The moving window is inconvenient for counting but
$K_N=K_0+O(1/L)$, $K_0=5/3$. Fix a margin
$0<\xi<3\delta/8$ and take
$$
a=K_0-1-\delta+\xi,\qquad
c=K_0-1-\delta/4-\xi.
$$
Every integer $b$ with $P^a<b\le P^c$ satisfies the moving
window for all sufficiently large P, uniformly in N.
Here $1/2<a<c<1$. Restrict to odd $b$ all of whose prime factors
are $\le\sqrt P$. For each fixed odd prime $\ell\le P$,
count primes $q$ for which
$$
 X\le \ell+bq\le2X.
$$
The prime range has length $X/b$ and lower endpoint
$(X-\ell)/b\ge P^{1+\delta/4+\xi}(1-o(1))$.
Its endpoints have ratio $2+o(1)$ uniformly. By effective PNT,
the count is
$$
(1+o(1))\frac{X}{bL(K_0-\log b/L)}.
\tag{5}
$$
All these q are odd and exceed P, so the resulting N is even,
the true small-prime part of $N-\ell$ equals b, and the
window row is a witness. There is no double counting for a
fixed $\ell$: since $2X<P^2$ eventually, $N-\ell$ has at most one
prime factor exceeding P, counted with multiplicity.
Consequently, summing (5) over b counts distinct heights.
The uniform PNT error is relative, so it can be summed over
nonnegative terms.

Here the smooth harmonic sum is calculable, without importing a
smooth-number theorem. For $1/2\le s<1$ put
$$
H_P(s)=\sum_{\substack{b\le P^s,\ b\ {\rm odd}\\P^+(b)\le\sqrt P}}\frac1b,
$$
where 1 is allowed. Every odd $b\le P^s<P$ has at most one
prime factor $q>\sqrt P$ with multiplicity. Subtracting those
integers from the unrestricted odd harmonic sum gives
$$
H_P(s)=\sum_{\substack{b\le P^s\\ b\ {\rm odd}}}\frac1b
-\sum_{\sqrt P<q\le P^s,\ q\ {\rm prime}}\frac1q
 \sum_{\substack{m\le P^s/q\\m\ {\rm odd}}}\frac1m.
$$
The elementary odd harmonic estimate is
$(1/2)\log y+O(1)$ uniformly for $y\ge1$.
Mertens and partial summation, with $t=(\log q)/L$,
give uniformly on compact $s$ intervals in $[1/2,1)$,
$$
\frac{2H_P(s)}{L}
\to G(s)=s-\int_{1/2}^{s}\frac{s-t}{t}\,dt,
\qquad G'(s)=1-\log(2s).
\tag{6}
$$
The inner $O(1)$ errors cost $O(\sum_{\sqrt P<q\le P^s}1/q)=O(1)$.
The weighted sum in (5), divided by $X/2$ (the number
of even heights up to a factor $1+o(1)$), is therefore
$$
(1+o(1))\frac2L\sum_{\substack{P^a<b\le P^c,\ b\ {\rm odd\ smooth}}}
\frac1{b(K_0-\log b/L)}
\to\int_a^c\frac{1-\log(2s)}{K_0-s}\,ds.
$$
This follows by partial summation from the uniform limit (6),
since the test is continuously differentiable on the interval.
The result is uniform in $\ell$.
Summing over the prime indices and dividing by $P/L$,
then letting $\xi\downarrow0$, proves (2) including its
stronger witness interpretation.

For an exact lower bound, on the full window
$1-\log(2s)\ge1-\log(4/3)>709/1000$:
the alternating series gives
$\log(4/3)\le 1/3-1/18+1/81=47/162<291/1000$.
Also $K_0-s\le1+\delta=501/500$.
The window length is $3\delta/4=3/2000$, hence the integral exceeds
$$
\frac3{2000}\frac{709}{1002}>21/20000=0.00105.
$$
No assumption on the distribution of primes in varying residue
classes enters this average calculation.

### B2. The same reduction works throughout a fixed residual band

Fix $0<\epsilon<1/3$, $5/3\le K_N\le2-\epsilon$, and
use $\delta_\epsilon=\epsilon^2/100$ instead of the
numerical critical-block window. The proof of (3) is uniform
throughout this band. The square exception is now
$O(P^{1-\epsilon/2})=o_\epsilon(P/L)$.
The pair-envelope constant at most $32/\epsilon^2$ gives
the direct generalization
$$
\frac LP\#\{\text{window witness rows}\}
\ge w_{\delta_\epsilon}(N)
-\frac{15\delta_\epsilon^2}{\epsilon^2}-o_\epsilon(1)
=w_{\delta_\epsilon}(N)-\frac3{20}\delta_\epsilon-o_\epsilon(1).
\tag{7}
$$
Here we used $t^{-1}\le2$ and the same strip area $15\delta_\epsilon^2/64$.
Thus a uniform lower bound
$$
\boxed{w_{\delta_\epsilon}(N)\ge \delta_\epsilon/5-o_\epsilon(1)}
\tag{W_\epsilon}
$$
on this **entire fixed band**, together with the pair input,
would yield a strict saving in Ω, for instance
$\eta=\delta_\epsilon/25$ after absorbing the vanishing errors.

For each block $X=\lceil P^{K_0}\rceil$, $X\le N\le2X$,
$K_0\in[5/3,2-\epsilon]$, the identical mean argument gives,
uniformly in $K_0$, a lower bound by the integral over
$[K_0-1-\delta_\epsilon,K_0-1-\delta_\epsilon/4]$ of
$(1-\log(2s))/(K_0-s)$.
Since $s<1$, $\log2<7/10$
(e.g. $1+7/10+(7/10)^2/2+(7/10)^3/6>2$)
and $\delta_\epsilon\le1/900$, this integral is strictly larger than
$$
\frac{3\delta_\epsilon}{4}\frac{3}{10(1+1/900)}
>\frac{11}{50}\delta_\epsilon.
$$
This is larger than the requested pointwise window
$\delta_\epsilon/5$. All thresholds here may depend on epsilon.
The window condition is still a pointwise hypothesis and does
not follow from this uniform mean. This generalization closes
neither the band unconditionally nor the other Wall II zones.

### C. Why the missing pointwise step is not the existing BV statement

The needed window lies above $s=1/2$: it concerns the full
product of small primes, not the count of their individual
divisibilities. In particular detecting two medium prime factors
whose product exponent is near $2/3$ requires joint information
beyond the cutoff $\sqrt P$ used by Lemma T/PR #58.

A finite local marginal countermodel makes this distinction exact.
Let $a_0=1/3-1/2000$, $b_0=1/3-1/1000$, with sum
$2/3-3/2000$ in the desired window. Each exceeds 1/4.
Use two distinct abstract labelled bases and no other tracked
medium bases. Model A gives both labels to half the rows and
neither to half; model B gives only the first label to half,
only the second to half. All single-label inclusion probabilities
coincide. Every nonempty pair test on these labels has total
exponent $a_0+b_0>1/2$, so there is no nontrivial joint test
on these labels with a product exponent $\le1/2$.
Yet the tracked log-mass window probability is $1/2$ in A
and zero in B. This is only an information obstruction for
these low-product marginal tests, not a model of all arithmetic
constraints, not a counterexample to BV, and not an impossibility
theorem for proving (W) using further structure.

## First unsupported estimate / gaps

- PR #55's cell/pair estimate is an analytic *proposal*, not yet
  independently verified; the pinching implication is conditional
  on it. In particular the hybrid fourth moment, imprimitive
  conductor handling and global cell limit require audit.
- Even granting this envelope, (W) is completely open **pointwise**.
  The mean in (2) cannot be substituted for an infimum.
  A bad N could have an atypical small-prime-factor product law.
- The finite checks and Lean rational/elementary row-count
  implications do not verify the analytic distribution inputs.
- The numerical constant in (1) concerns $K_N=5/3+O(1/L)$; B2 gives the
  parameter-dependent implication throughout each fixed residual band.
  It is not an exclusion across the complementary bands or a finite-rank cutoff.

## Quantitative gain (or quantified obstruction)

The previous pair-coverage reduction charges the *entire* triangle
of pairs and needs a substantial improvement of the pair-density
constant. The new local route, conditional on the proposed existing
constant 288, needs no reduction of that constant: the strip of
possible pairs is only $O(\delta^2)$ because the full cofactor is
forced into $(P,P^{1+\delta}]$.
It converts any deterministic lower bound of order $\delta$
in this narrow small-factor log-mass window into Ω at the critical
block. At the chosen rational window, the pair charge $0.00054$
is strictly below the proposed uniform window mass $0.001$.
The unconditional mean lower bound exceeds $0.00105$.
A BadFamily must therefore have an explicit deficit in this
particular window relative to the ordinary odd-integer factor law
measured by (2). B2 extends the criterion throughout the core residual band with
$\delta_\epsilon=\epsilon^2/100$ and explicit conditional Ω saving
$\delta_\epsilon/25$. This is a different obstruction from the total
small-prime mass $P/2$ and the averaged exceptional sets in LS++.
No improvement to the full integrated Ω budget 3.24 is claimed.

**Finite probes.** The companion script sampled twelve even heights for
 each P=100003, 300007 and 1000003, checking exact integer window
endpoints and the residual prime/square/two-prime alternatives. Mean
window masses were 0.00097857, 0.00087578, 0.00088995 respectively;
7/12, 7/12 and 8/12 fell below 0.001. These finite lower-tail examples
show why the uncomputed asymptotic threshold matters. There were zero
distinct-pair rows in the sampled windows and one square row; no
pointwise lower bound is inferred.

## Next action

1. Independently audit the pair envelope of PR #55.
2. Seek a uniform lower bound specifically for the small-factor
   product in the moving window (W), perhaps by distribution of
   factored composite moduli of total exponent near 2/3 with a
   controlled upper tail of other small factors. Merely bounding
   the first-power total or repeating the low-modulus BV estimate
   does not establish it.
3. If the window can be excluded at exceptional heights (rather than
   on average), combine (1) with Lemma T. Keep the statement on the
   critical block until the endpoints and other bands are audited.
