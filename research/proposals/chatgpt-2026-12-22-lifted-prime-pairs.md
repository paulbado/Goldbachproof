# Short reflected prime pairs on large composite moduli

- **Author (lane):** ChatGPT, research for PI Idriss Olivier Bado
- **Date:** 2026-12-22
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a, comparison with PR #51 at b4dcd3b4552b36cdc9324bc59ae80e52e8206831
- **Task ID:** issue #1 / Wall II / signed endpoint correlation
- **Status:** proposal with proof of an unconditional central integral on a sub-band, a conditional extension and a synthetic obstruction. The signed tail and Wall II remain open.
- **Assumptions:** [Guth and Maynard, New large value estimates for Dirichlet polynomials, Corollary 1.3](https://arxiv.org/pdf/2405.20552#page=2) for the unconditional result. Only the extension uses RH for the Riemann zeta function, via the classical bound for $\vartheta$ recorded after (8.5) in [J. Li and J. Liu, §8.1](https://hexagonmath.org/pdf/2612.01076v1#page=55). Section 5 also uses Siegel–Walfisz and Brun–Titchmarsh as cited there. The required forms are given below.
- **Dependencies:** Goldbach/WilliamsonMurII.lean for BadFamily, scripts/check_lifted_prime_pairs.py for diagnostics. The arithmetic argument uses the test functions in PR #51 as an example. No spectral estimate or Dirichlet GRH is required.

## Statement

Fix $0<\delta<30/17-5/3$. Let $P$ tend to infinity through integers, $L=\log P$, and let $N$ be **any even integer**
$$
 P^{5/3}\le N\le P^{30/17-\delta}.
$$
Alternatively assume RH and use $P^{5/3}\le N\le P^{2-\epsilon}$ for any fixed $0<\epsilon<1/3$. Let $F,H_-,H_+$ be fixed nonnegative bounded functions of bounded variation on $[0,1]$. Write $G=H_--H_+$ and $I=\int_0^1 FG>0$. For $1\le n,m\le P$ put
$$
 a_n=F(n/P)\vartheta_1(n),\qquad
 b_m=H_-(m/P)\vartheta_1(N-m)-H_+(m/P)\vartheta_1(N+m),
$$
where $\vartheta_1(k)=\log k$ at odd primes and zero elsewhere. The signed diagonal is
$$
 D=\frac1P\sum_n a_n b_n.
$$
In particular, $D\gg1$ gives $\gg P/L^2$ distinct rows with $\ell$ and $N-\ell$ prime, excluding BadFamily. At the weights of PR #51, take
$$
 F(x)=31\sqrt x-36x+9x^{5/2}-4x^3,\quad
 G(x)=\int_0^1\min(x,y)F(y)\,dy,\quad H_\mp=4/5\pm G/2.
$$
Here $I=617333/139230$. This is the prime part of $(W_--W_+)/d$ there, $d=P/N$. The omitted prime powers cost $o(1)$ by §2 of that note, and a prime pair at these heights is automatically coprime to $N$. Positivity of $D$ is a direct sufficient condition. We do not assert the quantitative operator norm bound of PR #51.

For $q$ even put
$$
 U_q(t)=\frac{q}{P^2}\sum_{n\equiv m\bmod q}a_n b_m e^{it(n-m)/P},
 \qquad E_q=\frac{\pi P}{q}.
$$
Fix $A>1$, $0<\beta<A-1$, set $T=L^\beta$, $R=P/(2L^A)$, $z=L^A$, and use the finite family
$$
 \mathcal R=\{R<r\le2R:\ p\mid r\Longrightarrow p>z\ \text{for every prime }p\},
 \qquad q=2r.
$$
Each $r$ may be composite. For the transform $\widehat h(t)=\int_0^1 h(x)e^{itx}dx$ we have
$$
 \frac1{|\mathcal R|}\sum_{r\in\mathcal R}
 \int_{-T}^T |U_{2r}(t)-2\widehat F(t)\widehat G(-t)|\,dt
 \ll_{A,\beta,F,H_\pm,\delta} L^{1+\beta-A}\log L. \tag{1}
$$
Replace $\delta$ by $\epsilon$ in the conditional version. In particular, for each admissible $N$ and all but $o(|\mathcal R|)$ lifts, with a uniform exceptional **fraction**,
$$
 D=2I+\mathcal T_q+o(1),\qquad
 \mathcal T_q=\frac1{2\pi}\int_{T<|t|\le E_q} U_q(t)\,dt . \tag{2}
$$
The exceptional lifts can depend on $N$. The factor 2 is the odd-residue density. Other local factors have not been extracted.

For a signed mean over the lifts, §5 proves (5) with periods of order $H$ for any $H$ tending to infinity at most polylogarithmically, retaining an explicit diagonal correction.

## Proof or derivation

### 1. Coarse distributions

In the unconditional band, $P\ge N^{17/30+c}$ for some fixed $c>0$. Guth–Maynard give
$\pi(x+y)-\pi(x)=y/\log x+O_\nu(y\exp(-(\log x)^{1/4}))$
for $x^{17/30+\nu}\le y\le x^{0.99}$. For either interval of length $y\le P$ adjacent to $N$, this applies with $\nu=c/2$ whenever $y\ge P/L^{J+3}$, for any fixed $J>0$ and sufficiently large $P$. Multiplication by $\log x$ incurs an additional log-weight variation $O(y^2/x)$ by counting integers. On shorter segments use $O((y+1)\log N)$ directly. Consequently, uniformly for $0\le y\le P$,
$$
 \sum_{1\le m\le y}\vartheta_1(N\pm m)=y+O_J(P/L^J).
$$
Changing endpoint conventions costs $O(\log N)$. Under RH the same conclusion follows from $\vartheta(x)=x+O(\sqrt x\log^2 x)$ and $\sqrt N\le P^{1-\epsilon/2}$. The ordinary left prime number theorem with arbitrary log savings follows as well from Corollary 1.3 by dividing each dyadic interval into pieces of length comparable with $x^{0.9}$, omitting the part below $\sqrt P$ trivially.

Thus $\sum |a_n|^2+\sum |b_n|^2\ll PL$ by the log cap. By partial summation the normalized exponential sums of $a,b$ on $[1,P]$ differ from $\widehat F,\widehat G$ by $O_J((1+|t|)L^{-J})$. Since both sequences vanish on even indices, $U_2(t)=2\widehat F(t)\widehat G(-t)+O_J((1+|t|)L^{-J})$.

### 2. Counting lifts

We use $|\mathcal R|\gg R/\log z$. Here are elementary details. The preceding prime count gives $\pi(x)=x/\log x+O(x/\log^2 x)$ by partial summation, hence $\sum_{p\le z}1/p=\log\log z+O(1)$ and $\prod_{p\le z}(1-1/p)\asymp1/\log z$. Truncate inclusion–exclusion at an odd order $j$ between $20\log\log z$ and $20\log\log z+2$. This gives a lower bound because the truncated alternating sum on an integer with $k>0$ selected divisors among the primes is $-\binom{k-1}{j}$. Floor errors cost $O((j+1)z^j)=P^{o(1)}$. The omitted product terms have absolute sum at most $\sum_{h>j}(\sum_{p\le z}1/p)^h/h!=o(1/\log z)$ by $h!\ge(h/e)^h$.

### 3. Lifting the congruence

Write $n=2h+1$, $m=2j+1$ and define
$$
 X_t(\alpha)=\sum_h a_{2h+1}e^{it(2h+1)/P}e^{2\pi i h\alpha},\qquad
 Y_t(\alpha)=\sum_j b_{2j+1}e^{it(2j+1)/P}e^{2\pi i j\alpha},
$$
where the indices are restricted by $1\le n,m\le P$. Additive orthogonality gives
$$
 U_{2r}(t)-U_2(t)=\frac{2}{P^2}\sum_{k=1}^{r-1}
       X_t(k/r)\overline{Y_t(k/r)}. \tag{3}
$$
Every reduced denominator $s$ in this sum exceeds $z$. In a block $B<s\le2B$ the multiplicity of a fixed reduced fraction across all $r$ is at most $2R/B$. Distinct reduced fractions are separated on the circle by at least $1/(4B^2)$.

For a trigonometric polynomial $X$ of degree at most $P$, sampling $|X|^2$ on such points costs at most $(4B^2+4\pi P)\int_0^1|X|^2$. Indeed average on disjoint arcs of length $1/(4B^2)$ and sum the variation errors, bounded by $2\|X\|_2\|X'\|_2$. Parseval gives the claim. Applying this bound to both polynomials and using Cauchy–Schwarz on the distinct fractions in the block gives
$$
 \sum_{r\in\mathcal R}|U_{2r}(t)-U_2(t)|
 \ll\frac{RL}{P}\sum_{B=z,2z,\ldots;\ B\le2R}
              \left(\frac{P}{B}+B\right)
 \ll RL(1/z+R/P).
$$
All bounds are uniform in real $t$. Divide by the lift count, integrate and choose $J$ sufficiently large in §1. This proves (1). Using prime $r$ only with the same spacing method would give the weaker large-denominator contribution $TL^2R/P$, from the smaller number of lifts. Rough composite lifts replace one $L$ there by $\log L$.

### 4. The signed tail

Exactly,
$$
 \frac1{2\pi}\int_{-E_q}^{E_q}U_q(t)\,dt=D .
$$
Indeed $(n-m)/q$ is integral and the diagonal integral supplies the missing factor $P/q$. All these symmetric integrals are real. For functions of bounded variation the transforms are $O((1+|t|)^{-1})$. By Parseval the integral of $2\widehat F(t)\widehat G(-t)$ on $[-T,T]$ divided by $2\pi$ equals $2I+O(1/T)$. Equation (1) and Markov's inequality give (2). The mean absolute error in (2) is $O(L^{-\beta}+L^{1+\beta-A}\log L)$.

### 5. A shorter period for the signed mean, by reversing the order of summation

Here we prove a different estimate. It puts the absolute value **after** the average over the auxiliary moduli and keeps the exact diagonal term. This allows arbitrarily slowly diverging periods. In addition to §1 we use the classical Siegel–Walfisz theorem as stated immediately before (1.1) in [Dey and Savalia](https://arxiv.org/pdf/2301.12669#page=1), and [G. Oh, Theorem 2.1 (Brun–Titchmarsh)](https://web.math.princeton.edu/~gyujino/Selbergsieve.pdf#page=2). Both suffice in the unconditional band of §1.

Fix $C_0>0$. Take **any** $H=H(P)\to\infty$ with $H\le L^{C_0}$, and reset the lift parameters in this section to
$$
 R=P/(2H),\quad z=(\log H)/10,\quad B=\prod_{p\le z}p,\quad
 \mathcal R=\{R<r\le2R:(r,B)=1\},\quad T=\sqrt z.
$$
By the ordinary PNT $B=H^{1/10+o(1)}$. Use a bar for the uniform average over these $r$, $q=2r$. Then
$$
 \int_{-T}^T
 \left|\overline{U_q(t)}-\overline{q/P}\,D-2\widehat F(t)\widehat G(-t)\right|dt=o(1).
 \tag{4}
$$
In particular, defining the tail as in (2) with the new $T$ gives
$$
 \left(1-\frac T\pi\overline{q/P}\right)D=2I+\overline{\mathcal T_q}+o(1).
 \tag{5}
$$
The prefactor is $1-O(T/H)$ and eventually positive. This is valid, for instance, for $H=\log\log P$. Each lift then has fewer than $2H+1$ possible multiples of $q$ as differences, and $E_q\le\pi H$. The sign of the **mean** tail is still essential. We never assume $D=O(1)$ to delete the term at frequency zero.

**Proof.** Remove the diagonal from $U_q$ and write $n=m+2kr$ for $0<|k|\le H$. Extend $F$ by zero outside $(0,1]$. For fixed odd $m$, fixed $k$, and $r\equiv u\bmod B$ with $(u,B)=1$, the varying left argument $n$ runs through a single progression modulo $2|k|B$. Its residue is $m+2ku$. On this progression replace the odd prime log weight at $n$ by
$$
 \frac{2|k|B}{\varphi(2|k|B)}1_{(m+2ku,2|k|B)=1}
$$
in the continuous integral with $dr/B$. Indeed for reduced classes the left prime log sums up to each $x\le P$ have error $O_J(P/L^J)$ for every fixed $J$, by Siegel–Walfisz and partial summation. For $x<\sqrt P$ count integers directly. Nonreduced classes can contain only a prime dividing the modulus and cost $O(\log(2|k|B))$. In the variable $x=r/R$ the remaining weight is
$x F(m/P+kx/H)\exp(itkx/H)$
on $1<x\le2$, with variation $O(1+|t|)$. The factor $2R/P=1/H$ comes from $q/P$. Since $H,B$ are at most fixed powers of $L$, the partial summation errors summed over $k,u$ and averaged over $r$ save any power of $L$. This also uses $|\mathcal R|=R\varphi(B)/B+O(B)$ and $\sum_m |b_m|\ll P$. More explicitly, per $m$ the accumulated normalized error is $O_J((1+|t|)B^2 H L^{-J})$ using $|\mathcal R|\gg R/B$. Replacing the lift count by its main term costs a relative $O(B^2/R)$.

Thus after subtracting $\overline{q/P}\,D$, the mean equals $P^{-1}\sum_m b_m Z_m(t)$ up to an arbitrarily small log-power error, where
$$
 Z_m(t)=\frac1H\sum_{0<|k|\le H} A_k(m)
  \int_1^2 x F(m/P+kx/H)e^{itkx/H}\,dx ,
 \quad
 A_k(m)=\frac{2|k|B}{\varphi(2|k|B)}
 \frac{\#\{u\bmod B:(u,B)=1,\ (m+2ku,2|k|B)=1\}}{\varphi(B)} .
$$
By the Chinese remainder theorem
$$
 A_k(m)=2 C_B(k,m)\prod_{p\mid k,\ p>z}\left(\frac{p}{p-1}1_{p\nmid m}\right),
$$
where $C_B$ is the product over odd primes $p\le z$ of
$$
 \frac{p}{p-1}\,\frac{\#\{u\bmod p:u\ne0,\ m+2ku\ne0\bmod p\}}{p-1}.
$$
Each local factor averages to 1 over $k\bmod p$ **for each fixed $m$**, by summing over $k$ before $u$. Therefore $C_B$ is nonnegative with mean 1 over a period $B$, and $C_B\ll\log z$ by the prime harmonic estimate in §2.

We may discard the product over $p>z$ at total cost $O(\log z/z)$ per $t$ after the $m,k$ averages. For the excess above one use
$$
 \frac1H\sum_{1\le k\le H}\left(\prod_{p\mid k,\ p>z}\frac p{p-1}-1\right)
 \le\prod_{p>z}\left(1+\frac1{p(p-1)}\right)-1\ll1/z.
$$
For the loss when a prime divides both $k,m$, bound the absolute difference from one by this excess plus $\sum_{p\mid k,\ p>z}1_{p\mid m}$. For $z<p\le H$,
$\sum_{p\mid m}|b_m|\ll P/p$
where the sum here is over $1\le m\le P$ divisible by the fixed prime $p$. This follows by Brun–Titchmarsh applied to $N\pm m\equiv N\bmod p$ on intervals of length $P$, since $p\le L^{C_0}$. If $p\mid N$ there are no such prime arguments. Summing $1/p^2$ proves the cost.

Finally the partial sums of $C_B(k,m)-1$ are bounded by $O(B)$ by positivity and periodicity. Partial summation and ordinary Riemann sums in $k/H$ therefore replace the weighted sum by its integral with error $O((1+|t|)B/H)$, including omission of $k=0$. With $u=m/P+kx/H$ this integral is exactly $2e^{-itm/P}\widehat F(t)$ since $x\ge1$ and the factor $x$ cancels the Jacobian. Apply §1 to $b_m$. The integrated errors are
$$
 \ll T\log z/z+(T+T^2)B/H+o(1)=o(1).
$$
This proves (4), and full-period inversion followed by averaging proves (5). The cutoff $T$ is common, while the upper endpoint $E_q$ stays inside the average. No assertion about a typical lift at this shorter scale follows from (4).

## First unsupported estimate / gaps

For (5), it would suffice to prove $\overline{\mathcal T_q}\ge -2I+\sigma$ at each height with fixed $\sigma>0$, even for $H=\log\log P$. For the typical-lift result, for example choose $A=2$, $\beta=1/2$. At each height a lower bound $\mathcal T_q\ge-2I+\sigma$ with fixed $\sigma>0$ on a fixed positive fraction of the lifts in (2) would suffice. A bound on the **average** of $\mathcal T_q$ of that strength would also suffice by the last mean error estimate. This remains open. The individual tail is an exact encoding of the diagonal minus the central integral. The averaging here concerns auxiliary moduli at one height.

## Quantitative gain (or quantified obstruction)

[Leiming Fu, Finite tests and arithmetic obstructions for the Li–Liu spectral hypothesis S, Theorems 7.1 and 8.1](https://github.com/RaymondVoldemortFu/li-liu-spectral-hypotheses-lean/blob/b8d3442a9351c416c4e660b907581415f9a040b4/paper/S/hypothesis-S.tex) uses two long weights, a primorial and its dyadic lifts, with a Dirichlet GRH input for the large moduli. Here the second interval is translated to $N\pm[1,P]$ and has length $P=o(N)$. We retain just parity as the coarse modulus and obtain (1) for typical rough lifts. The result at the bottom of the band is unconditional.

The gain is a proved integral estimate on congruences with $q\asymp P/L^A$. Only $O(L^A)$ different multiples of $q$ occur as $n-m$. The projected sum now has a period of length $O(L^A)$ in $t$, whereas in the unprojected product the corresponding period can be taken to have length $2\pi P$. In the rescaled variable $tq/P$ every full period has length $2\pi$. The central estimate covers a vanishing fraction of that period. Formula (3) still samples many fractions. The change of variables by itself gives no saving in a bound for the tail.

### A disjoint-support obstruction at the same scales

The following artificial data obey the same low-frequency asymptotic (1) and size budgets, with $D=0$. At each odd $n$ independently assign one of three labels with probability $2/L$ each, or leave the position blank. Use the labels for the left, minus and plus sequences respectively, with masses $LF(n/P), LH_-(n/P), LH_+(n/P)$ on those positions only. Keep even indices zero and take the difference on the right as before. These are not primes. The $\ell^2$ budgets hold with probability tending to one by the elementary variance bound on the total number of labeled sites.

Write $U_q^0$ for the deterministic model with values $2F,2G$ on all odd positions. Uniformly for even $q\asymp P/L^A$,
$$
 \mathbb E U_q(t)=U_q^0(t)-\frac qP(2I+O(1/P)).
$$
Products at distinct indices have the independent means, and the diagonal disappears. For $|t|\le T$, summing first in $m$ along each progression of step $q$ and then in the odd $n$ by bounded-variation Riemann sums gives
$$
 U_q^0(t)=2\widehat F(t)\widehat G(-t)+O((1+|t|)q/P).
$$
A sharper integrated comparison for arbitrary $\beta<A-1$ follows directly by applying the proof of (1) to $U_q^0$, whose coarse sums have ordinary Riemann errors $O((1+|t|)/P)$. The constant subtraction integrates to $O(Tq/P)=o(1)$ in the center and to $2I+O(1/P)$ in the full period.

For completeness, the random functions concentrate to $O(L^3/\sqrt P)$ about their expectations simultaneously on all these $q$ and $|t|\le E_q$. Changing one label costs $O(L^2/P)$ since it affects $O(P/q)$ pairs. Reveal the labels successively and take conditional expectations of the real or imaginary part. Each increment has mean zero conditional on the past and absolute value at most $b=C L^2/P$. Its conditional exponential moment at $\lambda$ is at most $\cosh(\lambda b)\le e^{\lambda^2b^2/2}$ by convexity. Iteration and optimization give tail probability at most $2e^{-u^2/(2Pb^2)}$ at deviation $u$. Take $u=L^3/\sqrt P$, union bound over all these $q$ and a mesh of spacing $1/P$, then use the deterministic derivative bound $O(L^2)$ between mesh points. Thus actual assignments exist with (1) and complete cancellation in (2). This obstruction concerns the information in (1) alone.

### Finite diagnostics

The script first checks 408 local factors and 12 complete periods in §5 by exact arithmetic. It also checks the congruence projector, exact-frequency integration formula in floating point and a second discrete inversion for 78 toy lifts including 29 composite ones. In an additional small prime-data test $P=17,N=128,q=10,T=(\log P)^{1/4}$, the central integral is about $1.08543$ and the tail about $-2.16663$, giving $D\simeq-1.08120$. This illustrates sign reversal. The toy ranges have no asymptotic force.

## Next action

Seek cancellation in (3) integrated on the complement using the actual shifted prime weights. Any argument using just the central estimate and the log-weighted second moments must also confront the disjoint-support model above.
