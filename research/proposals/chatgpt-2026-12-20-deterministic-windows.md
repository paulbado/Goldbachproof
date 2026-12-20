# A common witness for every admissible rank near a prescribed height

**Wall II · 20 December 2026 · proposed proof for review**

[Finite and rational checks](../../scripts/deterministic_windows_20261220.py) · [Earlier maximal bound](chatgpt-2026-12-20-semiprime-maximal.md) · [First height](../../Goldbach/WilliamsonFirstHeight.lean)

## 1. Quantifiers

Call an even height $N$ successful here if there exist primes $\ell,q$ with
$$
 3\le\ell\le\sqrt N,\qquad q>N^{3/5},\qquad q\mid N-\ell .           \tag{1}
$$
The **same** pair works for every real $P\in[\sqrt N,N^{3/5}]$. Existence of one such pair is stronger than the separate witness requirements. The cofactor $(N-\ell)/q$ need not equal one.

Fix an arbitrary sufficiently large **even integer** $X$. There is no averaging over the starting height. Put
$$
 Y=\lfloor X^{.494}/4\rfloor,\quad L=\log X,\quad U=X^{.493},\quad V=3X^{.6}.
$$
We obtain the following assertions with separate inputs.

* Using the published short-interval theorem of Jia, some even $0\le h\le X^{.025}$ gives (1) at $N=X+h$, with $\gg X^{.469}$ choices of $\ell$.
* With the stronger quantitative input of Li, Theorem 1.1, a positive proportion of the even shifts through $X^{.023}$ give $\gg Y/L$ choices each.
* Assuming the Riemann hypothesis for the Riemann zeta function, the positive-proportion statement holds through $C(\log X)^2$ for a sufficiently large absolute $C$.
* With Grogan's all-center minor-arc estimate, all but $O_A(H/L^A)$ even shifts in $[0,H)$ give $\gg Y/L$ choices each, where $H=\lceil X^{.066}\rceil$. This assertion uses neither Li's input nor RH.

Section 2 works at the **exact** height with a sieve weight. Section 5 isolates the missing step at zero shift. No proof of (1) at every prescribed height is claimed.

## 2. An estimate at every fixed height before primality of the index

For $X\le N\le X+Y$, $N$ even, let
$$
 g(s)=\sum_{\substack{q>V,\ q\mid s\\q\ {\rm prime}}}\frac{\log q}{L}
       \quad(1\le s\le2X),
$$
and set it to zero elsewhere. There is at most one such prime. Write $W$ for either $2$ or the product of primes below $R=\exp((\log Y)^{1/10})$. Set $B=W/\varphi(W)$ and $\rho(n)=B\mathbf1_{(n,W)=1}$. For both choices we claim
$$
 \frac1Y\sum_{Y<n\le2Y}\rho(n)g(N-n)
 \ge 1-.493-\frac{.6^2-.493^2}{.239}-o(1)
 >.0176 .                                                        \tag{2}
$$
In particular at $N=X$ more than $.0087Y$ odd $n$ in this interval have a complementary prime factor above $V$, by taking $W=2$ and using $g\le1+o(1)$.

### First powers and repeated powers

For $k$ even, $k\asymp L^{1/10}$, put
$$
 u(a)=\sum_{\substack{e\mid W,\ e\mid a\\ \omega(e)\le k}}\mu(e).
$$
This is a nonnegative majorant of coprimality by Bonferroni. Truncating at $k-1$ gives a minorant. Every such $e$ is at most $E=\exp(O(L^{1/5}))=X^{o(1)}$. In any product expansion here with local masses bounded by $2/p$ the omitted absolute main term is $O_A(L^{-A})$ for every fixed $A$. This follows by bounding the terms of degree $j$ by $(2\sum_{p\mid W}1/p)^j/j!$, since the sum in parentheses is $O(\log L)$. Hence $\sum_{Y<n\le2Y}\rho(n)=Y+O_A(YL^{-A})$. The total logarithm of the complements, weighted by $\rho$ and divided by $YL$, is $1+o(1)$.

For primes $p\le U$ with $p\nmid W$, the corresponding weighted number of $n\equiv N\bmod p$ is
$$
                 Y/p+O_A(YL^{-A}/p+BE)
$$
by the two truncations and CRT. For $p\mid W$ use the trivial upper bound $B(Y/p+1)$. Their total costs $O(B\log R/L)+o(1)=o(1)$ in this normalization, by Mertens. The accumulated rounding error through $U$ is negligible since $U E B=o(Y)$. Thus all first powers through $U$ cost at most $.493+o(1)$.

Higher powers have negligible cost. For $p\le X^{1/3}$ use $Y/p^j+1$ for $j\ge2$ and $p^j\le2X$. The unnormalized bound is $O(B(Y+X^{1/3}L))$ using convergence of $\sum_p(\log p)/(p(p-1))$. For larger $p$ write $N-n=mp^2$. Then $m\le2X^{1/3}$. For fixed $m$ the spacing is at least $mX^{1/3}$, giving $O(X^{1/3}+YX^{-1/3}L)$ rows in total. Even charging $O(BL)$ per such row suffices.

### A lattice count in the middle range

Take any subinterval $\mathcal Q$ of $(Q,2Q]$ inside $(U,V]$. In this paragraph the variable $q$ runs over **integers**. For $D\le X^{.239}$ coprime to $W$ and $e\mid W$, $e\le E$, count the pairs $(q,m)$ satisfying
$$
 q\in\mathcal Q,\quad D\mid q,\quad Y<N-mq\le2Y,\quad
 e\mid q(N-mq).
$$
The count is
$$
 \frac YD\left(\int_{\mathcal Q}\frac{dt}{t}\right)
            \prod_{p\mid e}\left(\frac2p-\frac1{p^2}\right)
        +\mathcal R(D,e),\qquad
 \sum_{D\le X^{.239},\ (D,W)=1}|\mathcal R(D,e)|\ll X^{.4931}.       \tag{3}
$$
The integral uses the real interval endpoints. The bound is uniform in $e$ and tolerates divisor-bounded weights at a cost $X^{o(1)}$.

Indeed write $q=Ds$ and split $s$ into classes modulo $e$. In one such class put $a=(s,e)$. As $e$ is squarefree, $m$ is in just one class modulo $e/a$. Its continuous count is $Ya/(qe)$. The class average of $a/e$ equals the displayed product, since at $p$ there is probability $1/p$ of no restriction and otherwise one class modulo $p$. Partial summation of $1/s$ in these progressions costs $O(eY/Q)$ per $D$.

For the fractional parts at either endpoint apply the Erdős–Turán inequality for interval discrepancy, integrating the discrepancy to handle a sawtooth and allowing either endpoint convention. Take $J=\lceil QX^{-.492}\rceil$. At frequency $1\le j\le J$ on one progression the variable phase, up to sign and a constant, is
$$
 \frac{j(N-c)}{(e/a)Ds},\qquad c=Y\ \text{or}\ 2Y .
$$
Its scale $F\asymp jX/((e/a)Q)$ lies between $X^{.4-o(1)}$ and $X^{.508+o(1)}$. The second derivative in the progression parameter is comparable to $F/(Q/(De))^2$. The second derivative estimate gives $O(\sqrt F+Q/(De\sqrt F))$, also on a partial interval. Sum over the $e$ progressions and frequencies with weights $1/j$. Including the discrepancy truncation and main term rounding, the sum over $D$ costs at most
$$
 X^{o(1)}\left(X^{.239}Y/Q+Q/J+
               X^{.239+.254}+QX^{-.2}+X^{.239}\right)\ll X^{.4931}.
$$
This proves (3). In particular the error saves a power before any sieve weights are used.

### Sifting the middle factor

Let $Z=X^{.239/2}$. Use Selberg weights $\lambda_d$ supported on squarefree $d\le Z$ coprime to $W$, with $\lambda_1=1$, $|\lambda_d|\le1$ and
$$
 \sum_{d,d'}\frac{\lambda_d\lambda_{d'}}{[d,d']}=\frac1G,\qquad
 G=\sum_{\substack{d\le Z\\(d,W)=1}}\frac{\mu^2(d)}{\varphi(d)}
                              \ge\frac{\log Z}B.
$$
For completeness, diagonalize the form using $(d,d')=\sum_{r\mid(d,d')}\varphi(r)$ and choose $\sum_{r\mid d}\lambda_d/d=\mu(r)/(G\varphi(r))$, where the sum is over supported multiples $d$ of $r$ and $r$ is in the support. Inversion gives $\lambda_1=1$ and the bound on $|\lambda_d|$ by including in $G$ every product of a divisor of $d$ with a supported integer through $Z/d$ coprime to $d$. For the lower bound on $G$ group the harmonic sum over integers coprime to $W$ through $Z$ by radical. The sum over all integers with a fixed radical $d$ is $1/\varphi(d)$. Removing prime factors dividing $W$ from the unrestricted harmonic sum costs a factor at most $B$.

When $q$ is prime in the middle range, $q>Z$ and $q\nmid W$. Its contribution with index $n=N-mq$ is majorized, before the log weight, by
$$
               B\,u(qn)\left(\sum_{d\mid q}\lambda_d\right)^2.
$$
This expression is nonnegative also for composite $q$. Sum over all integer pairs and expand. In (3) use $D=[d,d']$. There are at most $3^{\omega(D)}$ ways to obtain $D$. The error after all expansions is $O(X^{.4931+o(1)})$. The sum over $e$ in the main term gives $B^{-2}+O_A(L^{-A})$ by the product $\prod_{p\mid W}(1-1/p)^2$. Hence the weighted count for prime $q$ is at most
$$
              \frac Y{\log Z}\int_{\mathcal Q}\frac{dt}{t}
                     +O_A(YL^{-A}).
$$
The cancellation of $B$ here uses the joint condition on $q$ and $n$. Replacing the sieve by a separate upper bound for each signed summand would not justify this calculation.

On each dyad use the upper endpoint for $\log q/L$, at an extra cost $O(1/L)$ in the final normalized bound. Summing gives
$$
 \frac{2}{.239}\int_{.493}^{.6} t\,dt+o(1)
             =\frac{.6^2-.493^2}{.239}+o(1).
$$
Subtracting both ranges and the repeated powers proves (2).

## 3. Deterministic proximity to a height satisfying (1)

Choose $N=X$ and $W=2$ in (2). There are more than $.0087Y$ odd starts $Y<n\le2Y$ with $s=X-n$ divisible by a prime $q>V$. Whenever $\ell=n+h$ is prime with $0\le h=o(Y)$, the shift is even and
$$
                (X+h)-\ell=X-n=s .
$$
For large $X$, $\ell\le 3Y<\sqrt{X+h}$ and $q>V>(X+h)^{3/5}$. Thus (1) holds at the translated height. Different starts at one shift give different primes on both sides, because the starts differ by less than $q$.

[Jia, Acta Arithmetica 76 (1996)](https://doi.org/10.4064/aa-76-1-21-84) gives at least one prime for almost all starts at exponent $1/20+\epsilon$. Take $\epsilon=.0001$. The length $(3Y)^{1/20+\epsilon}$ is less than $X^{.025}$ eventually. A version stated for intervals ending at the integer instead of starting there also suffices, by moving the endpoint forward by that fixed length rounded up. The exceptional starts are $o(Y)$, so at least $.008Y$ incidences survive. Pigeonholing the shifts proves the first assertion.

[Li, preprint, Theorem 1.1](https://arxiv.org/pdf/2407.05651#page=2) gives $\gg n^{2/43+\epsilon}/\log n$ primes in the forward interval of length $n^{2/43+\epsilon}$ for all but $O_A(Y/L^A)$ starts. To use the full horizon $H=\lfloor X^{.023}\rfloor$, take fixed sufficiently small $0<\epsilon<.023/.494-2/43$ and subdivide into blocks of length $h_0=\lceil(3Y)^{2/43+\epsilon}\rceil+1=o(H)$. For each block offset $b$ the starts $n+b$ are distinct in $[Y,3Y]$ and the same exceptional-count bound applies. Each full block therefore yields $\gg Yh_0/L$ incidences. Summing gives $\gg YH/L$ incidences. For any shift there are $O(Y/L)$ prime choices by the prime number theorem. This proves the positive-proportion assertion without requiring a common set of good starts in all blocks.

For the RH version use [Selberg's mean square, equation (6.1.11)](https://air.unimi.it/bitstream/2434/153102/4/phd_unimi_R06995.pdf#page=77)
$$
 \int_1^{3Y}|\psi(t+H)-\psi(t)-H|^2dt\ll YH\log^2 Y .
$$
Take the integer $H=\lfloor CL^2\rfloor$. The integrand is constant on each half-open unit interval. With sufficiently large $C$ fewer than $.003Y$ starts have increment below $H/2$. At most $O(H\sqrt Y\log Y)=o(Y)$ starts encounter a proper prime power. Hence $\gg Y$ selected starts have $\gg H/L$ prime translates. The same counting argument applies. This use of RH is conditional.

## 4. A simultaneous estimate on every window of length $X^{.066}$

Here take the larger $W$ from §2. Write $e(t)=\exp(2\pi{\rm i}t)$, $\widehat f(\alpha)=\sum_n f(n)e(n\alpha)$ and
$$
 a(n)=\mathbf1_{Y<n\le2Y}(\Lambda(n)-\rho(n)),\qquad H=\lceil X^{.066}\rceil .
$$
Use [Grogan, Theorem 1.1](https://github.com/jconorgrogan/prime-minor-arcs-2-15/blob/main/paper/prime-pairs-pnt-threshold.tex) as an input. The theorem concerns the integral of the squared von Mangoldt sum on the minor part of **any** arc of length $1/H$, with bound $O_D(YL^{-D})$ and suitable logarithmic major-arc parameters, when $H\ge Y^{2/15+\epsilon}$. Here $.494(2/15+.0001)<.066$. For the older exponent $8/33$ see the [previous local replacement](chatgpt-2026-12-20-local-shift.md). We use the statement of the new estimate, without claiming a local replay of its [Lean project](https://github.com/jconorgrogan/prime-minor-arcs-2-15).

For clarity we check the model comparison. For every fixed $D$ it gives
$$
             \sup_{|J|=1/H}\int_J|\widehat a|^2\ll_D Y L^{-D}.       \tag{4}
$$
Take major arcs about reduced $r/v$, $v\le L^b$, of radius $L^c/Y$, increasing the two fixed exponents from the input if needed. Replace $\rho$ by $Bu$ on the interval at negligible squared $\ell^2$ cost. Indeed the $\ell^1$ error is $O_A(YL^{-A})$ by the two truncations and the third absolute moment is $O(YL^{O(1)})$ by $|u(n)|\le\tau(n)$, $\tau(n)^3\le\tau_8(n)$ and the harmonic sum. Apply Cauchy to the first and third powers.

The Fourier sum for $Bu$ is a sum of geometric kernels of length $Y$ centered at reduced rationals of denominators $v\le E$. Their coefficients are
$$
 b_v=B\sum_{\substack{d\mid W,\ v\mid d\\\omega(d)\le k}}\mu(d)/d,
 \qquad |b_v|\le B^2/v .
$$
For $v\le L^b$ they are $\mu(v)/\varphi(v)+O_A(L^{-A})$ by completing the Euler product, since $\omega(v)=O_b(\log L)=o(k)$. The centers have mutual spacing at least $E^{-2}$. On any arc of length $1/H=o(E^{-2})$ at most one center comes within $1/(4E^2)$. The other kernels together contribute pointwise $X^{o(1)}$ by the geometric sum bound, negligible in squared integral. On the minor part the possible nearby kernel costs $O(B^4YL^{-2b})$ in squared integral if $v>L^b$, by Parseval. Otherwise its tail costs $O(B^4YL^{-c})$ by integrating the inverse square of the distance. Take $b,c$ large enough depending on $D$.

On a major arc the Siegel–Walfisz theorem and partial summation give the same leading kernel with coefficient $\mu(v)/\varphi(v)$ for the von Mangoldt sum, with pointwise error $O_A(YL^{-A})$ for arbitrary $A$. This follows by summing the additive phase over the units and treating prime powers with bases dividing $v$ separately. The total measure of these arcs is $O(L^{2b+c}/Y)$, which proves (4).

Restrict $g$ to $[X-2Y,X+H-Y]$. Its squared norm is $O(Y)$. For any $|\epsilon_h|\le1$ and $T(\alpha)=\sum_{0\le h<H}\epsilon_h e(h\alpha)$ the elementary interval Sobolev bound on a partition into arcs of length $1/H$ gives
$$
 \sum_J\sup_J |T|^2\ll H\int|T|^2+H^{-1}\int|T'|^2\ll H^2.
$$
Take the phases of the convolution values, use Fourier inversion, Cauchy and (4). Thus
$$
 \sum_{0\le h<H}|(a*g)(X+h)|
 \le \|\widehat g\|_2\left(\int|\widehat a|^2|T|^2\right)^{1/2}
 \ll_D YH L^{-D/2}.
$$
By (2) with $N=X+h$, outside $O_A(HL^{-A})$ even shifts the von Mangoldt convolution exceeds $.01Y$. Proper powers contribute $O(\sqrt Y L^2)=o(Y)$. Each prime contributes $O(L)$, which proves the assertion.

## 5. The signed estimate that would remove the shift

Use the same $a$ and $g$ at $N=X$. A sufficient condition for (1) at the prescribed height is
$$
                 (a*g)(X)\ \ge\ -.0176Y .                          \tag{5}
$$
Indeed (2) has limiting margin greater than $.01766$, and proper powers cost $o(Y)$. Failure of (1) forces $(a*g)(X)<-.0176Y$ and makes every surviving index of the larger sieve model with $g(X-n)>0$ composite. By (2) there are more than $.017Y/B$ such distinct indices, all with least prime factor at least $R$. The condition here is stronger than necessary for a single rank, since (1) asks for a common witness with a stricter prime cutoff.

In Fourier terms (5) asks for a lower bound on the real part of the minor-arc integral of $\widehat a\widehat g\,e(-X\alpha)$, up to $o(Y)$ by the major-arc comparison. The estimate (4) is localized in frequency. Applying it to one specified height with $T=1$ still pays for $H$ arcs. The estimates above do not prove (5). Likewise, the implication at a [least failing height](../../Goldbach/WilliamsonFirstHeight.lean) requires successes at earlier admissible heights. Such successes do not imply that the same indices stay prime after translation back.

The [checker](../../scripts/deterministic_windows_20261220.py) tests the strict exponent inequalities, the local density at squarefree moduli, Bonferroni positivity, the Selberg square, and the translation with its parity and rank endpoints. It does not establish the analytic estimates.

## 6. Shifts chosen before seeing the height

Section 4 gives a uniform covering statement. For each sufficiently large $T$ there exists a single finite set of nonnegative even integers
$$
               \mathcal H_T\subset[0,2T^{.066}],\qquad
               |\mathcal H_T|=o(\log T/\log\log T),
$$
such that **every** even $X\in[T,2T]$ satisfies (1) at some $X+h$ with $h\in\mathcal H_T$. For this statement (1) has its own variable $N=X+h$. To see this, restrict all shift choices to $[0,\lfloor T^{.066}\rfloor)$, a fixed positive proportion of every horizon in §4. Pick $m=\lceil\eta\log T/\log\log T\rceil$ independent uniform even offsets from this interval. For each fixed $X$ the chance of missing is at most $(C_A(\log T)^{-A})^m$. Sum over at most $2T$ starts and take $A>2/\eta$. Some set works. The minimum cardinality satisfies the claimed little-oh since $\eta>0$ was arbitrary. This is an existence proof, with no efficient search asserted.

Here is a second statement with **two** offsets, at the cost of a longer range and a weaker success criterion. This paragraph takes the analytic estimates in [first rank, §§1–3](chatgpt-2026-12-19-first-rank.md) as additional inputs. Call a height bad if there exists an admissible **prime** $P$ for which all odd prime indices through $P$ have complements with prime factors at most $P$. This includes the relevant bad families. The cited estimate bounds the number of distinct bad heights for ranks in $[Z,2Z)$ by $O(Z^{.822})$, without any minimality hypothesis. On $[T,3T]$ sum geometrically up to $Z\le (3T)^{.6}$ to get a set $\mathcal E_T$ of size $O(T^{.4932})$.

At most $O(T^{.9864})$ positive differences occur in $\mathcal E_T-\mathcal E_T$. Consequently almost every even $h\in[2,T^{.9865}]$ has the following property. For every even $X\in[T,2T]$, at least one of $X,X+h$ admits an odd prime witness at each admissible prime rank. The witness may depend on the rank. This does not select which of the two heights succeeds.

## 7. A sufficient pointwise test with no height variable

There is a different way to target the isolated height. It uses only prime counts up to $P$ in residue classes, and the same terminal estimate from [first rank, §§1–3](chatgpt-2026-12-19-first-rank.md). Let $b=.911$, $I_P$ be the odd primes through $P$, $m=|I_P|$, and $n_q(a)=\#\{\ell\in I_P:\ell\equiv a\bmod q\}$. Define the nonnegative tail
$$
 \mathcal B(P)=\frac1P\sum_{\sqrt P<q\le P^b}\log q
       \left(\max_{a\bmod q}n_q(a)-1.009\,m/q\right)_+             \tag{6}
$$
over prime moduli. A sufficient condition for excluding every relevant bad family at all sufficiently large ranks is the eventual bound
$$
                         \mathcal B(P)\le .0001 .                  \tag{7}
$$
This is a sufficient condition, not a proved estimate. It drops the dependence of the selected residue on $N$, and hence may cost more than the original problem.

Indeed, at each $N=P^K$ the signed excess through $P^b$ normalized by $P$ is bounded by $.009(b-.5)+\mathcal B(P)+o(1)$ by Mertens. Under the cited terminal estimate a failure requires at least
$$
 K-b-6\log\left(1+\frac{2(1-b)}{3-K}\right)-o(1)
                   >.0038
$$
in this excess. The expression is concave in $K$, and both endpoints have strict margin by the [checker](../../scripts/deterministic_windows_20261220.py). This is incompatible with $.009\cdot.411+.0001=.003799$. The strict margin is small and asymptotic.

For example, the following **unproved** one-sided moment bound would suffice for (7). For every $Q$ from $\sqrt P$ to $P^b$, suppose that
$$
 \sum_{\substack{Q<q\le\min(2Q,P^b)\\q\ {\rm prime}}}
      \sum_{a\bmod q}\big(n_q(a)-m/q\big)_+^{21}
      \ll P^{o(1)}Q^2(P/Q)^{21/2}.                                  \tag{8}
$$
On a positive term of (6) the excess above $m/q$ exceeds $.009m/q$. Thus its first power is bounded by its twenty-first power divided by $(.009m/q)^{20}$. A dyad contributes at most $P^{o(1)} Q(Q/P)^{21/2}$ in (6), whose exponent is at most $.911-10.5\cdot.089=-.0235$. Summing the dyads gives $o(1)$. Neither the second-moment estimate for the deficits nor GRH by itself supplies (8).

Finite results actually warn against dropping the common residue constraint. The [checker](../../scripts/deterministic_windows_20261220.py) finds approximate values of (6) equal to $.73116$, $.83972$, $.87145$ and $.88287$ at ranks $1009,5003,30011,100003$ respectively. This is far above $.0001$. These are illustrations with floating-point logarithms. They neither verify nor refute the eventual bound. Each modulus can choose a different maximizing residue in (6), while a real failure would have to realize a large total using just the classes $N\bmod q$.
