# Consecutive gaps on ordinary heights and on translated prime indices

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task** Issue #1, Wall II, collective deficits
- **Status** Comparison and obstruction for review. The pointwise prime-index question remains open.
- **Inputs** [Adjacent gaps](chatgpt-2026-12-19-adjacent-gaps.md), [smooth partition model](chatgpt-2026-12-19-smooth-model.md), [pair mean square](chatgpt-2026-12-19-pair-mean.md) and the two-form sieve in §2 of [mean obstruction](chatgpt-2026-12-19-truncated-obstruction.md).
- **Checks** [Rational bounds](../../scripts/adjacent_model_20261219.py).

## 1. The ordinary range is narrow

Use $a=.954$, $y=.499$, $e_0=.00001$, $L=\log P$, $M=P/L$, $5/3\le K=\log_P N\le1.68$ and $G_\sigma$ of the adjacent-gaps note. Write $I$ for all odd prime indices. For fixed $P$, on each dyadic interval $[X,2X]$ meeting the band, outside $O(X^{1-c})$ heights for some $c>0$,
$$
 .07835<G_{36}(I)<.08630,\qquad .05588<G_8(I)<.08630.                 \tag{1}
$$
Indeed put
$$
 W(k)=\int_{k-y}^{k-e_0}(v-a)g(v)\,dv,\qquad
 J(k)=(k-a)y-y^2/2 .
$$
For $k$ as in §4 of the adjacent-gaps note the first moment $M^{-1}\sum_d v_d B_d$ is within any prescribed fixed positive error of $W(k)$ outside the stated exception. For the lower bound shrink the strip there at each end by $O(1/L)$ large enough that $d=(N-i)/(qr)$ is in the required range. Then $d<\sqrt P$ and the pair is unique. Indices dividing $N$ and the index 2 cost $o(M)$ rows. The upper bound follows by enlargement there. The span inequality of §2 of that note gives the first moment minus $J(k)/\sigma-o(1)$ as a lower bound on $G_\sigma(I)$, unconditionally. The first moment itself is an upper bound.

The derivative
$$
 W'(k)=(k-e_0-a)g(k-e_0)-(k-y-a)g(k-y)
$$
exceeds $y/8$ throughout, by the endpoint inequalities in the checker and the monotonicity on the two sides of $3/2$. Thus the lower comparisons use $k=5/3$ and the upper comparison uses $k=1.68$. The rational sums have strict margins, proving (1).

## 2. An obstruction with actual integer rows

Extend the definition of $G_\sigma$ to a set of distinct odd **integer** indices, keeping every other condition on the lists. In particular the quotient factors are still primes and the cofactor and gap are the actual ones at a common height.

Fix $5/3\le k\le1.68$. There exist $P\to\infty$, even heights $N$ in the band with $K\to k$ and sets $U\subset[1,P]$ with these properties.

1. $|U|=(1+o(1))M$. All indices are odd, composite, coprime to $N$ and eventually prime to every fixed modulus. They can be drawn from six translates of the primes, with all translations $P^{o(1)}$.
2. All integers $N-i$, $i\in U$, are $P$-smooth. They have exactly one or two distinct prime factors above $\sqrt P$, occurring to exponent one. Their log-factor distributions satisfy the factorial identities and bounds of the smooth partition model, in the limit for continuous tests supported away from zero. These statements also hold in every fixed reduced class of $i\bmod w$ after normalization by $M/\varphi(w)$.
3. The actual lists satisfy
$$
                       G_{36}(U)>.25318.                           \tag{2}
$$

This rules out deducing the proposed $.150$ upper bound from those limiting factor laws, fixed progression frequencies and the geometry of consecutive lists alone. The construction does not impose the primality of $i$, quantitative Bombieri–Vinogradov estimates for the selected indices, or inequalities for arbitrary weights on individual cofactors. In particular (2) does not refute the proposed bound on $I$.

## 3. Counting factor patterns in translated prime lists

Take $X=P^k$ and the dyadic interval $[X,2X]$, using $[X/2,X]$ at $k=1.68$. Let $N$ run over even heights in this interval. Fix a positive even shift $h_0$, a fixed modulus $w\mid h_0$, and a reduced class $s\bmod w$. Use indices $i=\ell+h_0\le P$ with $\ell$ prime and $i\equiv s\bmod w$. For a fixed number $j$ of ordered distinct prime factors $p_1,\ldots,p_j$ of $N-i$, with $P^\alpha\le p_r\le P$ for fixed $\alpha>0$, write $x_r=\log_P p_r$. For bounded Riemann integrable tests $f$ supported on $\sum x_r>k-1$ one has, in probability over $N$,
$$
 \frac1M\sum_i\sum_{p_1,\ldots,p_j}^{\rm distinct}
 f(x_1,\ldots,x_j)\mathbf1_{p_1\cdots p_j\mid N-i}
 \longrightarrow \frac1{\varphi(w)}\int_{k-1<\sum x_r<k}
      f(x_1,\ldots,x_j)\prod_r\frac{dx_r}{x_r}.                      \tag{3}
$$
The integral uses $\alpha\le x_r\le1$. Here and below a test on a restricted domain is extended by zero.

For detail first restrict the total to $[k-1+\eta,k-\eta]$ with $\eta>0$ fixed. Apply the proof of the pair mean square to the shifted height $N-h_0$, grouping the tests into coefficients of $m=\prod p_r$. These coefficients are bounded by $j!\|f\|_\infty$, have bounded reciprocal sum in absolute value and give a bounded divisor sum on integers of size $O(X)$ since each such integer has $O_\alpha(1)$ prime factors above $P^\alpha$. Restricting the prime index to $\ell\equiv s\bmod w$ replaces its Fourier sum by a fixed combination of translates through multiples of $1/w$. Use the original minor arc estimate outside the union of the translated major arcs. Centers on that union have denominator at most $wP^\delta$, still coprime to every $m$ for $\delta<\alpha/2$. In §3 of the pair-mean proof $S\asymp m$, $B\asymp X/S\gg P^\eta$, and $T_0/S\ll P^{2\delta-\eta}$. This last inequality is the needed replacement for $S\ge P$ there. The derivative estimates apply unchanged with $B\ll P^{1-\eta}$ and arbitrarily small $\delta$ depending on $\eta,\alpha$. The fixed translation and dyadic endpoints can be handled by using a smooth height cutoff equal to one on $[1/3,3]$ in units of $X$, enlarging the cofactor cutoff by fixed factors. Truncating $\ell$ at $P-h_0$ changes the count by $O_{h_0,\alpha}(1)$. The prime number theorem in fixed progressions and Mertens now give (3) on the restricted support.

For the omitted strips, averaging the absolute contribution over $N$ costs $O(1/m)$ per product and per prime index before normalization since $m\le2X$ on a contributing row. Reciprocal prime measure and the absence of atoms on the boundary hyperplanes give $O_{f,\alpha,j}(\eta)+o(1)$ in the normalized mean. This includes any terms with total slightly above $k$, since their total is at most $k+O(1/L)$. Markov and $\eta\downarrow0$ prove (3). The same strip argument permits $O(1/L)$ changes in the exponent cutoffs used below.

## 4. Selection rule on six translates

Put $b=k-1$, $D=2-k$ and
$$
 F_k(h)=\frac1D\log\frac{1-h}{\max(1/2,b-h)}\quad(0<h<1/2),
 \qquad
 J_2(v)=\int_{\max(1/2,v-1)}^{v/2}\frac{du}{u(v-u)}=g(v).
$$
Here $F_k$ is the small-total branch of the tilt called $G$ in the smooth-model note. For an integer parameter $Z\ge2$ put $W_0=\operatorname{lcm}(1,\ldots,Z)$ and use $h_0=jW_0$ for $1\le j\le6$. In taking limits first hold $Z$ fixed. Remove repeated indices between different translates and all prime indices. This costs $o_Z(M)$ by the two-form sieve for each fixed nonzero difference, after omitting the negligible indices where one prime is below $P^{.1}$. Also remove rows with a repeated prime factor above $\sqrt P$ in $N-i$. They cost
$$
 O\left(\sum_{\sqrt P<p\le\sqrt{2X}}(P/p^2+1)\right)=o(M).
$$
Remove $\ell\le Z$ as well.

Assign a weight $A_i$ in each translate as follows. The retained factor patterns are disjoint.

- For $N-i=dqr$ with $q<r$ primes in $(\sqrt P,P]$, $d<\sqrt P$, put $u=\log_P q$, $v=\log_P r$, $h=k-u-v$. Require $0<h<1/2$ and take $A_i=F_k(h)/J_2(k-h)$.
- For $N-i=dq$ with every prime factor of $d$ at most $\sqrt P$, $q$ prime, $b<u=\log_P q<1$, take $A_i=u/D$.
- Otherwise take weight zero.

These weights are at most $21/4$ by the pair-density calculation of the smooth-model note and $D\ge.32$. Select indices independently with probabilities $A_i/6$.

We check the limiting measure using (3). In the pair case the density for the large pair and additional ordered distinct small primes of total log-size $z$ is
$$
 \frac{F_k(h)}{J_2(k-h)}\mathbf1_{z<h}\frac{du\,dv}{uv}\prod_r\frac{dx_r}{x_r}.
$$
This is after summing the six translates and normalizing by $M/\varphi(w)$ for a fixed $w\mid W_0$. The bare pair determines $d$ uniquely. The required total in (3) is at least $k-1/2$. Replacing $\log_P d$ by $h$ costs only a vanishing boundary error since $\log_P(N-i)=k+O(1/L)$.

For the single case first count the large prime and the selected small factors. Subtract occurrences of one additional prime above $\sqrt P$. There is at most one such additional prime away from the boundary $u=b$, since $k-u<1$. To justify this uniformly first take $u>b+\eta$, then discard the boundary strip as in (3). Integrating out the subtracted prime gives the density
$$
 \frac{u}{D}\mathbf1_{z<k-u}\big(1-\log^+(2(k-u-z))\big)
 \frac{du}{u}\prod_r\frac{dx_r}{x_r}.
$$
These are precisely the two factorial densities obtained from the tilt in the smooth-model proof, including $z=0$. Thus their total mass is one, and the stated limiting tests follow by integration. For fixed tests away from zero the number of contributing tuples per row is bounded. Independent selection changes their normalized sums by $o(1)$ in probability by the variance bound $O(M)$ before normalization.

To ensure coprimality to $N$, no prime $p\le Z$ divides a remaining index. For $p>Z$ and $p\le\sqrt P$, Brun–Titchmarsh bounds the number of indices divisible by $p$ in one translate by $O(M/p)$ since $p\nmid h_0$ for $Z\ge6$. The proportion of heights divisible by $p$ is $O(1/p)$. For larger $p\le P$ the trivial count $P/p+1$ suffices. On average over $N$, removing all indices with $(i,N)>1$ costs $O(M/Z)+o(M)$. Hence one can choose heights and selections with $o(M)$ deletions as $Z\to\infty$, by Markov and diagonalization. More explicitly, fix successively larger finite families of tests drawn from countable dense families of continuous tests on compact exponent boxes away from zero, adding the interval tests for the lists below. Choose $Z$ and then $P$ sufficiently large at each step. This also ensures $6W_0=P^{o(1)}$. Bounded tuple counts on each such box give convergence for the remaining continuous tests. The fixed-progression conclusion follows since every fixed $w$ divides $W_0$ eventually.

## 5. Consecutive gaps in the construction

Integrating the conditional pair density over $u+v=k-h$ cancels $J_2(k-h)$. Thus the listed first moment converges to
$$
             \int_{e_0}^y(k-a-h)F_k(h)\,dh .
$$
The span proof in §2 of the adjacent-gaps note applies to arbitrary lists satisfying its geometric conditions and $(d,N)=1$. Therefore the lower bound for $G_{36}(U)$ is this integral minus $J(k)/36+o(1)$, with the error interpreted in the limiting sense. For fixed $k$, $F_k(h)$ increases up to $h=k-3/2$ and then decreases. For fixed $h$ it increases until $k=h+3/2$ and then decreases, using $\log t<t-1$ for $t>1$ on the latter branch. Its minimum over each rectangle occurs at a corner. The checker uses lower sums with both endpoints in $k$, replaces $k-a-h$ by its lower endpoint value and deducts $J(1.68)/36$. The result exceeds $.25318$, proving (2).

## 6. The multiplicity and internal deficiency tests also survive

The construction has a single subset $C\subset U$ with more than $.489M$ rows, meeting the divisor and incidence requirements 1–4 of [paired rows](chatgpt-2026-12-19-paired-rows.md) with the prime-index requirement relaxed to membership in $U$. In particular every prime power on a row of $C$ divides another row of $C$, and
$$
              G_{36}(C)>.25315.
$$

Start from just the listed rows. Their count divided by $M$ tends to $\int_{e_0}^y F_k(h)\,dh>.49$ by the same lower sums. Use $s=.500001$, $b_0=.999998$, $\gamma=.00002$, $\alpha=10^{-6}$. Remove rows having a large prime outside $(P^s,P^{b_0}]$. The single-large-part intensity in the smooth-model note is bounded by $6\,du/u$, so this costs at most $6(\log(2s)+\log(1/b_0))+o(1)$ in units of $M$. Every remaining prime power is at most $P^{b_0}$ since the entire small part is at most $P^y$.

Apply the three successive deletion rules from §3 of paired rows until stable, maintaining the thresholds $\gamma P/(qL)$ for large primes, $\alpha P/(dL^2)$ for divisors and the same threshold for complements of prime pairs. Each integer incurs each type of deletion at most once. Hence the additional cost is at most $\gamma\log 2+2\alpha+o(1)$ by Mertens and harmonic summation. The total cost is below $.000041$ in units of $M$. This proves the size bound and the multiplicity requirements, since $\alpha P^{1-b_0}/L^2\to\infty$. The weighted first moment loses at most $.726$ times the deletion fraction. Reapplying the span inequality gives the asserted bound on $G_{36}(C)$.

For the excess condition let $m_C(q)$ count the rows divisible by $q$, and take the primes $P^s<q\le P^{.97}$. Their total incidence exceeds
$$
 M\left(2(.49-.000041)-6\log(1/.97)-o(1)\right),
$$
since each surviving row contains two distinct large primes. Subtracting the reference values $1.001M/q$ leaves more than $.09M$ by the checker. For each such prime, Brun–Titchmarsh on each of the six translates gives $m_C(q)\le400M/q$ in total. Indeed $\ell\equiv N-h_0\bmod q$ is a reduced class unless only $\ell=q$ is possible, and $\log(P/q)\ge.03L$. Thus for the primes $E$ in this range satisfying $m_C(q)\ge1.001M/q$,
$$
       \sum_{q\in E}\frac{\log q}{qL}\ge\frac12\sum_{q\in E}\frac1q
                  > .09/800>.0001 .
$$
This verifies the excess on that same subset. The arithmetic distinction between an actual prime index and an index chosen from six translates remains essential to this comparison.
