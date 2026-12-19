# A large prime divisor at a four-almost-prime index at every height

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II
- **Status** Analytic proposal for independent review. The prime-index conclusion remains open.
- **Checks** [Rational bounds](../../scripts/large_factor_indices_20261219.py)
- **Inputs** [Mixed dual moment](chatgpt-2026-12-19-grouped-dual.md) §1, [Koukoulopoulos](https://arxiv.org/pdf/1405.6592#page=8) Lemma 3.1, the primitive Dirichlet functional equation, the linear sieve (Friedlander and Iwaniec, *Opera de Cribro*, Theorem 11.12, see also [Ford, Theorem LS and the formula for $f$](https://ford126.web.illinois.edu/Sieve_methods_notes_part6.pdf)), Mertens and the prime number theorem. The last comparison also uses the classical dual additive large sieve. No assumption on the original weighted pair sum or the signed dispersion proposal is needed.

## 1. Statements

Throughout let $N=P^K$ be even, $5/3\le K\le1.68$, $L=\log P$, $M=P/L$. Use $\Omega$ with multiplicity, and write $P^-$ and $P^+$ for the least and greatest prime factors of an integer greater than one.

**Direct bound.** At every such height for sufficiently large $P$, more than $.955M$ distinct integers $1<i\le P$ satisfy
$$
 \boxed{P^-(i)>P^{.044},\quad \Omega(i)\le4,\quad
                       P<P^+(N-i)<P^{1.274}.}                       \tag{1}
$$
They can all be required to be odd, squarefree and coprime to $N$. The large primes on the right are distinct across all these indices, since their common divisibility on two rows would force them to divide a difference below $P$. Two other choices give more than $.67M$ indices at cutoff $.05$ and more than $.15M$ at cutoff $.07$, both with $P^+(N-i)<P^{1.226}$.

**A test on composite indices alone.** For $k=6,7$ define
$$
 \mathcal C_k=\{1<i\le P:P^-(i)>P^{.04},\ 2\le\Omega(i)\le k\},\quad
 \mathcal Q=\{q\text{ prime}:P<q<P^{1.226}\},\qquad
 h_P=\sum_{q\in\mathcal Q}1/q .
$$
If every odd prime index $i\le P$ has $P^+(N-i)\le P$, then
$$
 \boxed{\frac1M\sum_{i\in\mathcal C_k}
       \left(\sum_{\substack{q\in\mathcal Q\\q\mid N-i}}1-h_P\right)
           >\begin{cases}.013&k=6,\\ .119&k=7.\end{cases}}         \tag{2}
$$
Both margins are strict in the limit. A smoothed version of (2) forces the same excess on the minor arcs alone. In a dyadic interval of heights at fixed $P$, the number of heights with either excess is $O(P^{1.452}L)$, including for the sharp test. No witness at a prime index is produced by (1) on its own.

## 2. Distribution of the candidate indices

For $1<C\le1.274$ put
$$
              \theta(C)=\min(.1599,1.9999-3C/2).
$$
Fix smooth $0\le U,W\le1$ compactly supported in $(1,C)$ and $(0,1)$ respectively. Write
$$
 A_i=W(i/P)\sum_{\substack{q\mid N-i\\q\ {\rm prime}}}U(\log_P q),
 \qquad X=P\int W\,\sum_{q\ {\rm prime}}\frac{U(\log_P q)}q .
$$
The weight is at most one since $N<P^2$. For some fixed $\delta>0$, uniformly for these heights,
$$
     \sum_{d\le P^{\theta(C)}}
       \left|\sum_{d\mid i}A_i-X/d\right|\ll_{U,W}P^{1-\delta}.       \tag{3}
$$
There is no coprimality restriction on $d$ in this estimate. The proof works equally with $i\equiv a\bmod d$ in place of $d\mid i$ for any fixed common $|a|\le P$, uniformly in that choice. The maximum over $a$ is taken **after** summing the absolute errors over $d$, with the same $a$ for every modulus.

### Reduction of the congruence

Fix $d$, put $g=(d,N-a)$, $l=d/g$, and use $N-i=gcn$, with $n$ initially a prime $q$ in the support. Since $q>d$, the original cofactor is indeed divisible by $g$. The congruence becomes
$$
      cn\equiv(N-a)/g\pmod l,\qquad (cn,l)=1 .
$$
The main term at fixed $n$ replaces the sum in $c$ by its integral with density $1/l$ subject to $(n,l)=1$. It equals $P\int W/(dn)$ for the original primes.

After this reduction replace the prime indicator by $\Lambda(n)/\log n$ on both sides. There are $P^{C/2+o(1)}$ higher prime powers in the range, each admitting at most one $c$ since $gn>P$. Its main term is bounded as well. Even summing trivially over the moduli this costs at most $P^{C/2+\theta(C)+o(1)}$, a power saving.

Put $\mu_0(n)=\mu(n)\mathbf1_{n\le P^{C/2}}$. On $n\le P^C$ the exact convolution identity
$$
       \Lambda=2\mu_0*\log-\mu_0*\mu_0*1*\log
$$
follows from the vanishing of $\Lambda*(\mathbf1_{\{1\}}-\mu_0*1)^{*2}$ in this range. Partition each variable by a smooth dyadic partition of unity. Only logarithmically many powers of $L$ are lost. Write $w$ for the sum of their scale exponents, so $1-O(1/L)\le w\le C+O(1/L)$. The smooth weight $U(\log_P n)/\log n$ may be separated when needed by Fourier inversion in the logarithm of $n$ divided by its block scale, with a fixed smooth cutoff equal to one on the block. The inversion kernel has bounded integral norm, since the rescaled weight and its first two derivatives are uniformly bounded. The resulting twists have absolute value one. The sharp cut on the Möbius variables can stay inside their coefficients.

### One long variable

If a variable has length $Y\ge P^{.90}$ it is unrestricted with weight $1$ or $\log$ apart from smooth cutoffs. Write $n=my$ with $y$ this variable. Keep the original smooth product weight in this step. For fixed $m$ coprime to $l$ and $(c,l)=1$ the sum over $y$ is in one class modulo $l$, on a smooth interval of scale
$$
                 P/(gcm)\asymp YP/N\ge P^{.22}.
$$
All derivatives of the weight at this scale are bounded up to logarithms. As $l\le P^{.1599}$, Poisson summation replaces it by $1/l$ times its integral with arbitrarily small power error, by repeated integration by parts. For the remaining $c$ sum the integrated weight is smooth at scale $B=N/(gmY)$, as seen by substituting $z=gcmy$ in that integral. Here $B\gg P^{5/3-.1599-1.274}$, larger than $l$ by a fixed power. Summing $c$ over the unit classes thus gives the factor $\varphi(l)/l$ on the continuous integral.

In the proposed main term, $c$ was already integrated with factor $1/l$. Integrate first in $c$ and sum the unit classes for $y$ by Poisson at scale $Y$. This gives the identical double integral with factor $\varphi(l)/l^2$. In both comparisons there are polynomially many remaining terms, so the errors are negligible. This argument includes $l=1$.

### Two groups and the dual cofactor

In all other blocks group the factors of $n$ into two products of lengths $R=P^u$, $Q=P^v$ with $u\le v\le .901$ and $u+v=w$. Indeed if the largest exponent is at least $.38$ take it alone, leaving at most $.894+O(1/L)$. Otherwise add exponents up to the first crossing of $.38$, ending below $.76$. Both groups have divisor-bounded coefficients of size $P^{o(1)}$ by the fixed convolution order.

Now $B=N/(gRQ)$. Insert a fixed smooth compactly supported weight on $c/B$ equal to one throughout the window on both sides. Use characters modulo $l$ and induce from primitive characters $\chi$ of conductor $h$, writing $l=he$ and $h\asymp H=P^s$. Hold $g,e$ fixed. Each sequence carries the restriction of coprimality to $e$. The primitive character enforces the remaining restrictions. In the principal case $h=1$, subtract from the cofactor polynomial its continuous integral with density $\varphi(e)/e$. Multiplication by $1/\varphi(l)$ then gives exactly the required factor $1/l$, retaining $(n,l)=1$.

Mellin inversion of the window has kernel bounded for every fixed $j$ by
$$
           O_j\big((P/N)(1+|t|P/N)^{-j}\big).
$$
Truncate at $T=P^{K-1+\xi}$ with $\xi=.00001$, and write $V=H^2T$, $D=HT/B$. Denote the unnormalized polynomials for the two groups by $\mathcal R,\mathcal Q_1$ and that of the cofactor after the indicated subtraction by $\mathcal B^*$. For integration through $T$ summed over primitive characters on the conductor block, the two estimates needed are
$$
 \int_*|\mathcal Q_1|^2 \ll P^{o(1)} Q(V+Q),\qquad
 \int_*|\mathcal R\mathcal B^*|^2\ll P^{o(1)}BR(V+RD).              \tag{4}
$$
The first is the hybrid large sieve. The second is the mixed dual estimate cited above. Its proof needs only the coefficient bounds on $\mathcal R$. To make the change of scale clear, expand coprimality to $e$ in $\mathcal B^*$ over $j\mid e$. For length $B/j$ the primitive functional equation after shifting past the principal pole gives dual blocks of length $Y\le P^\epsilon jD$ for arbitrarily small fixed $\epsilon>0$. Up to rapid Mellin weights in a variable $z$ and a factor $(B/j)^{1/2}$, their absolute values on returning to the critical line are those of
$$
        \sum_{m\asymp Y}\overline\chi(m)m^{-1/2+iz-it}.
$$
This is the contour calculation in [short hybrid](chatgpt-2026-12-19-short-hybrid.md) §2 through its truncation, with the restriction only on $e$. Conjugate inside the absolute value, then multiply by $\mathcal R$. The resulting polynomial has length $O(RY)$ and coefficient square sum $\ll P^{o(1)}R$ by the divisor bound. The hybrid large sieve gives $(B/j)R(V+RY)P^{o(1)}$, at most $P^{\epsilon+o(1)}BR(V+RD)$. Minkowski over the smooth transform, the dyads and the divisors gives (4), where $P^{o(1)}$ denotes a bound by $O_\eta(P^\eta)$ for every fixed $\eta>0$ after choosing $\epsilon$ sufficiently small. In particular the frequency signs must agree after the conjugation.

Using $1/\varphi(he)\ll L/(He)$ and Cauchy in (4), the absolute remainder on this block divided by $P$ is bounded by
$$
      \frac{P^{o(1)}}{e}\,
            \frac{\sqrt{(V+Q)(V+RD)}}{H\sqrt{gN}}.                 \tag{5}
$$
The factor $g$ in the denominator follows from $BRQ=N/g$. With $z=\log_P g$, the four exponents in the square of the last fraction in (5), up to at most $2\xi+o(1)$ each, are
$$
   2s+K-2-z,\quad s+2u+v-2,\quad v-1-z,\quad
                            2u+2v-1-K-s .                          \tag{6}
$$
The first is at most $-.0002$. For the second use $2u+v\le3w/2$ and $s\le\theta(C)$ to obtain at most $-.0001+O(1/L)$. The last two are at most $-.099$ and $2(1.274)-1-5/3+O(1/L)$. These bounds leave fixed slack. The $g$ sum is over divisors of $N-a$, hence costs only $P^{o(1)}$. The $1/e$ sum and the block counts cost logarithmic powers. This proves (3), including the error comparison for prime powers.

## 3. Sifting and subtracting the ordinary tail

For fixed $1\le c<C\le1.274$ take $U$ supported inside $(c,C)$. At any $z$ with $2<\theta(C)/z<4$, the lower linear sieve in dimension one applied to (3), with local densities $1/p$, gives in units $M$
$$
 \frac1M\sum_{P^-(i)>P^z} A_i
 \ \ge\ \int W\int_c^C U(t)\frac{dt}{t}\,
      \frac{2}{\theta(C)}\log\left(\frac{\theta(C)}z-1\right)-o(1).
                                                                  \tag{7}
$$
This uses $sf(s)=2e^\gamma\log(s-1)$ and Mertens. The sieve hypotheses follow from the product over all primes with local factors $1-1/p$ and the total error in (3). Changing an endpoint from strict to weak affects $O(P^{1-z})$ integers at most. Let the two smooth weights approach indicators from below after taking the limit. This gives the same lower bound for the sharp count, with the product of integrals replaced by $\log(C/c)$. The index one can be omitted. We may sum any fixed finite number of such estimates on disjoint exponent intervals since there is at most one prime above $P$ on a row.

For clarity define $R_1(s)=\mathbf1_{s\ge1}$ and, for $j\ge2$,
$$
             R_j(s)=\int_{j-1}^{s-1} R_{j-1}(t)\frac{dt}{t}
                    \quad(s\ge j),\qquad R_j(s)=0\quad(s<j).
$$
The number of all integers $1<i\le P$ with least prime factor above $P^z$ and $\Omega(i)=j$ equals $(R_j(1/z)+o(1))M$. Here is a derivation for fixed $z$. Multiple occurrences of any prime above $P^z$ cost $O(P^{1-z})$ integers in total. Weight by $\log i$, expand that logarithm as the sum over the $j$ primes, then order the remaining $j-1$ primes and divide by $(j-1)!$. The prime number theorem on the distinguished prime and reciprocal prime measure on the other primes give, after division by $P$,
$$
 \frac{1}{(j-1)!}
   \int_{t_l\ge1,\ \sum t_l\le 1/z-1}\prod_{l=1}^{j-1}\frac{dt_l}{t_l}.
$$
Indeed write $t_l=\log_P p_l/z$. The lower cutoff on the distinguished prime has negligible cost away from the boundary, and a strip of width tending to zero there has vanishing reciprocal measure. Restoring repetitions in this ordered count costs $o(P)$ with the logarithmic weight. Removing the logarithmic weight follows by first discarding $i<P/L^2$. The integral equals $R_j(1/z)$ by differentiation in $s=1/z$ on the moving face, using $\sum t_l=s-1$ there and symmetry. For $j=1$ the claim follows directly from the prime number theorem since our $z$ is below one.

For (1), take $z=.044$. Use one interval $(1,1.226)$ and then intervals of width $.0001$ through $1.274$, with the level at the right endpoint of each interval. The checker gives
$$
    \sum_{(c,C)}\log(C/c)\frac{2}{\theta(C)}
                 \log\left(\frac{\theta(C)}{.044}-1\right)>2.802,
       \qquad \sum_{j\ge5} R_j(1/.044)<1.847 .                      \tag{8}
$$
The difference exceeds $.955$. For $z=.05$ and $.07$ use only the first interval. The respective differences exceed $.676$ and $.154$. The rough indices are odd, and omitting squares costs $o(M)$. A prime dividing both $N$ and such an index is above $P^z$, so there are $O_z(1)$ possible common primes, costing $O_z(P^{1-z})$ more indices. This proves the direct result.

The script uses lower logarithms from the positive odd series in $(x-1)/(x+1)$ and upper sums for the recurrence on a mesh of width $1/6000$. On each cell $R_{j-1}$ is evaluated at the right endpoint and $1/t$ at the left, rounding the product with the width upwards. The final argument is rounded upwards. All comparisons are rational.

## 4. The residual test on composites

Set $C=1.226$, $\theta=.1599$, $z=.04$ and $H_0=\log C$. Now $2<\theta/z<4$. If all odd prime rows have restricted support, no prime survives on the left of (7). The total contribution from $\Omega(i)>k$ is bounded by the ordinary tail, since each weight is at most one. The checker gives
$$
 H_0\left[\frac{2}{\theta}\log(\theta/z-1)
                -\sum_{j=2}^k R_j(1/z)\right]-\sum_{j>k}R_j(1/z)
        >\begin{cases}.0136& k=6,\\ .1196& k=7.\end{cases}          \tag{9}
$$
Taking sharp cutoffs in (7) and using $h_P=H_0+o(1)$ proves (2). The same proof gives (2) with each index weighted by $W(i/P)$, the prime sum weighted by $U(\log_P q)$ and $h_P$ replaced by $h_U=\sum_q U(\log_P q)/q$, provided
$$
  \int W>1-10^{-5},\qquad
  \int_1^{1.226} U(t)\frac{dt}{t}>H_0-10^{-5}.
$$
The lower bound in (7) loses less than $.0002$ since its sieve coefficient is below $14$ and $H_0<.21$. The reference and discarded terms only decrease.

For the comparison over heights write $c_i=\mathbf1_{\mathcal C_k}(i)$ or its weighted variant. The centered expression before dividing by $M$ is exactly
$$
 \sum_{q\in\mathcal Q}\frac{u_q}{q}\sum_{j=1}^{q-1}
       e(jN/q)\sum_i c_i e(-ji/q),
$$
where $u_q=1$ or $U(\log_P q)$, and $e(t)=\exp(2\pi i t)$. By Parseval modulo $q>P$ the squared coefficient norm is at most $\sum_q q^{-1}\sum_i |c_i|^2\ll M$. The frequencies have spacing at least $P^{-2.452}$. On any dyadic interval of heights in this band, the dual large sieve and Chebyshev give $O(P^{2.452}/M)=O(P^{1.452}L)$ exceptions at any fixed positive threshold. This argument does not control a prescribed height.

## 5. Removing small rational frequencies at the individual height

For the smooth version put
$$
 F(\alpha)=\sum_i W(i/P)
   \left(\sum_{q\mid N-i,\ q\ {\rm prime}}U(\log_P q)-h_U\right)e(\alpha i),
 \qquad D_k(\alpha)=\sum_{i\in\mathcal C_k}e(\alpha i).
$$
Let $\mathfrak M$ be the union on the circle of the intervals
$$
     |\alpha-a/j|\le P^{-1+.001},\qquad 1\le j\le P^{.001},
                         \quad (a,j)=1 .
$$
At every individual height we have
$$
   \sup_{\mathfrak M}|F|\ll P^{.96},\qquad
   \int_{\mathfrak M}|F D_k|\ll P^{.97}.                             \tag{10}
$$
To verify this decompose the sum on each arc into residue classes modulo $j$ and absorb $e(\beta i)$, $\beta=\alpha-a/j$, into the window. Use the proof of (3) on one residue class at a time, now with $s\le .001$ and $\xi=.002$. The window kernel still has trivial bound $O(P/N)$. Its derivatives cost $O_m(P^{.001m})$ at order $m$ on the scaled interval, so the larger truncation still gives an arbitrarily small tail. The long-variable Poisson argument retains fixed slack, since the rescaled window width divided by the modulus is at least a constant times $P^{.22-.001}$ before the derivative loss. In (6) all four exponents including $2\xi$ are below $-.09$ with fixed slack, using $u+v\le1.226+o(1)$. Thus the error per class is $O(P^{.955})$. This uses absolute values on the character terms, hence works for a complex window. The subtracted $h_U$ sum in each class has precisely the continuous main term up to negligible Poisson error. Summing the class errors proves the first estimate in (10). The total arc length is $O(P^{-1+.003})$ and $|D_k|\le P$, proving the second.

Consequently restricted support at an individual height requires
$$
 \frac1M\Re\int_{\mathbb T\setminus\mathfrak M}
                F(\alpha)\overline{D_k(\alpha)}\,d\alpha
             >\begin{cases}.013&k=6,\\ .119&k=7.\end{cases}          \tag{11}
$$
This follows by orthogonality, (9) and (10). The remaining open upper estimate concerns only composite indices made of between two and six primes in the first case, or between two and seven in the second. An upper bound matching either threshold up to $o(1)$ would contradict the strict limiting margin. Existence of the indices in (1) leaves this last correlation unresolved.
