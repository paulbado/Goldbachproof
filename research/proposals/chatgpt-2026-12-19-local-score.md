# Removing the local factor from the small-cofactor target

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Analytical proposal for independent review. Wall II remains open.
- **Inputs** [Short-interval obstruction](chatgpt-2026-12-19-truncated-obstruction.md), [progression estimates](chatgpt-2026-12-19-smooth-layer.md), [hybrid calculation](chatgpt-2026-12-19-short-hybrid.md), [integer moments](chatgpt-2026-12-19-tuple-moments.md) and [variance bound](chatgpt-2026-12-19-variance.md).
- **Checks** [Rational bounds](../../scripts/local_score_20261219.py) using the pair integration in [short hybrid](../../scripts/short_hybrid_20261219.py).

## 1. What can replace the universal target?

Use the truncated $A=A_4^{\le .499}(I)$ on **all** odd prime indices, with $P^{.00001}\le d\le P^{.499}$ and horizon $8\rho L^2$ as in the obstruction note. Define
$$
 C_N=\prod_{p\nmid N}(1+(p-1)^{-3}),\qquad \mathcal R(N,P)=A/C_N ,
 \qquad L=\log P,\quad M=P/L,\quad \rho=\varphi(N)/N.
$$
For $5/3\le K=\log_P N\le1.68$ the obstruction proves that the proposed universal upper estimate $A\le.300+o(1)$ fails. The corrected statistic has a different comparison. Averaging the class estimates (2) of that note and using its §6, the corresponding mean lower bound for $\mathcal R$ is
$$
                 4\int_{.00001}^{.499} g(K-x)^2\,dx-o(1)
$$
on intervals as in that note, with $K$ evaluated at the left endpoint. Indeed $C_N=C_n^{(W)}(1+O(R^{-2}))$ uniformly on the classes there, by the tail product. The displayed main term is less than $.273$ by [truncated A4](chatgpt-2026-12-19-truncated-a4.md). This is a lower comparison, with no assertion of an asymptotic mean or a uniform upper estimate.

Under **restricted support**, meaning that $N-i$ has no prime factor above $P$ for every odd prime $i\le P$, the following inequalities are necessary for all sufficiently large $P$. They use no factorable single-prime estimate and no signed differencing. Each line starts at $5/3$. The order refers to the mean value for the free cofactor polynomial in the excluded triangle.

| Largest $K$ | Order | Parameter $\Gamma$ | Lower bound for $\mathcal R$ |
|---:|---:|---:|---|
| 1.67 | 4 | 6.91 | $.358+.109(1-1/C_N)$ |
| 1.68 | 4 | 6.24 | $.302+.099(1-1/C_N)$ |
| 1.67 | 6 | 7.54 | $.428+.118(1-1/C_N)$ |
| 1.68 | 6 | 7.05 | $.388+.111(1-1/C_N)$ |
| 1.69 | 6 | 6.48 | $.339+.103(1-1/C_N)$ |
| 1.70 | 6 | 5.83 | $.283+.093(1-1/C_N)$ |

In particular a uniform upper estimate $\mathcal R\le .300+o(1)$ would suffice through $K=1.68$ even with the order-four calculation. The order-six calculation gives more room. The [other lower bounds](chatgpt-2026-12-19-short-hybrid.md) use stronger single-prime inputs and apply to $A$ itself. Take the larger applicable threshold after converting to the same units.

## 2. First moment in each fixed divisibility class

Put $a=.946$, $y=.499$, $R_0=K-a$, $v_d=R_0-\log_P d$. For $B_d$ count the records $N-i=dqr$ in the indicated range, with $\sqrt P<q<r\le P$ prime and $(d,N)=1$, without imposing a second row. For each **fixed** odd squarefree $w$ coprime to $N$ we claim
$$
 \frac{\varphi(w)}M\sum_{w\mid d} B_d v_d\ge B(K)-o_w(1),
 \qquad
 B(K)=K-\frac12-a-V(K)-E(K)-.000045.                     \tag{1}
$$
Here
$$
 V(K)=\int_a^1 (1-a/t)\frac{16}{5-K-2t}\,dt,\qquad
 E(K)=\int_{1/2}^{(K-y)/2}\int_u^{K-y-u}
          \frac{u+v-2a/3}{uv\lambda(u,v)}\,dv\,du .
$$
For order four use $\lambda=(3-K)/2-u$, and for order six use (4) of the hybrid calculation.

Work first on odd prime indices $i\le P$ in the class $N\bmod w$, removing those dividing $N$. Their number is $(1+o(1))M/\varphi(w)$. The mean mass on distinct factors above $\sqrt P$, in exponents to base $P$, is at least $K-1/2-o(1)$. For fixed $w$ this follows from ordinary Bombieri–Vinogradov on $wq$ for $q\le P^{1/2-\xi}$, then Brun–Titchmarsh on the remaining strip for $q\le\sqrt P$, followed by $\xi\downarrow0$. The required bound for higher powers follows exactly as in §1 of the progression note. Its §2 from $.946$ onward gives the tail charge $V(K)$, since the argument there works for every fixed odd $w$ coprime to $N$. That section needs only the Selberg square, Poisson summation and the derivative estimates, independently of the varying-progression input.

Use the row score $\sum_{q>\sqrt P,\ q\mid N-i}\min(\log_P q,a)-a$. Rows with at most one such prime can be omitted. For doubles with $d\le P^y$ the score is at most $v_d$, and $w\mid d$ since $q,r$ exceed the primes in $w$. For the omitted lower interval $d<P^{.00001}$ the total cost in units $M/\varphi(w)$ is at most
$$
          \frac{2\cdot .00001}{.5-.00001}+o(1)<.000045 .
$$
Indeed $d$ is the entire small part in this range, $v_d\le1$, and [the small-part upper sieve](chatgpt-2026-12-19-cofactor-cdf.md) (2) allows the weight $\mathbf1_{w\mid d}$. Use the singular-factor sum over multiples of $w$ in §3 of the progression note. Since $w$ is fixed the errors remain negligible.

An excluded double with $d>P^y$ and each pair of a triple are charged as in the hybrid calculation by $(u+v)/2-a/3$, with $u+v\le K-y<4a/3$. This costs at most $E(K)+o(1)$ in the same units. For detail, each such record has free cofactor divisible by $w$. Set that cofactor equal to $w b'$ in the proof of the [hybrid sieve](chatgpt-2026-12-19-hybrid-pairs.md). The free length is divided by fixed $w$ and sieve moduli are now coprime to $wN$. In the character calculation the extra character factor is of modulus one and all lengths change by fixed factors. The main mass acquires $1/w$ and the lower bound on the sieve denominator acquires $\varphi(w)/w$, giving $1/\varphi(w)$ before normalization. This reasoning applies to the sixth moment too, since (5) in the hybrid calculation is unchanged up to fixed constants. For the adjacent corner $v\ge K-1$ one may use the same modification of the first region of the hybrid sieve, as detailed in §3 of the variance note. The upper cutoffs and diagonal are handled by the same compact approximations as in the hybrid calculation. This proves (1). No selection or simultaneous peeling of distinct cores is required.

## 3. Combining the progressions

For fixed $Z$ let $W$ be the product of odd primes $\le Z$ not dividing $N$, and set
$$
 f(d)=\prod_{p\mid W}
 \begin{cases}
 p/(p-1),&p\mid d,\\
 p(p-2)/(p-1)^2,&p\nmid d.
 \end{cases}
$$
Under the harmonic cofactor law, divisibility by the distinct primes of $W$ has independent probabilities $1/p$. In particular $\mathbb E f=1$ and $\mathbb E f^2=C(W)=\prod_{p\mid W}(1+(p-1)^{-3})$. Also $\mathbb E(f\mathbf1_{w\mid d})=1/\varphi(w)$ for $w\mid W$. These identities follow by multiplying the single-prime factors. The expansion of $f$ in the indicators $\mathbf1_{w\mid d}$ has nonnegative coefficients. Thus (1) gives
$$
 \frac1M\sum_d B_d v_d f(d)\ge B(K)C(W)-o_Z(1).
$$
There are only finitely many $W$ at fixed $Z$. The harmonic law in this calculation is justified by writing $d=ws$ and summing $1/s$ over $(s,N)=1$, using the coprime harmonic estimate in the small-part note. For any nonnegative bounded continuous weight of $\log_P d$ used below, the normalized mass $1/(\rho dL)$ on the multiples of $w$ tends to the corresponding integral times $1/w$, uniformly in the permitted $N$.

In the [sliding count](chatgpt-2026-12-19-tuple-moments.md) take the linear parameter $z=\Gamma f(d)v_d$. The identity
$\binom m2\ge zm-(z^2+z)/2-1/8$
follows from completing a square. Integrate it on the window of width $8\rho L^2$, summing over $d$. The endpoint losses are $O_Z(P^y/M)=o(1)$. Enlarging the positive cost integral down to zero and then sending $Z$ to infinity gives
$$
 A\ge C_N\left(\Gamma B(K)-\Gamma^2 D/16\right)-\Gamma J/16-y/64-o(1),
 \quad J=R_0 y-y^2/2,\quad D=(R_0^3-(R_0-y)^3)/3 .
$$
Indeed $C(W)=C_N+O(Z^{-2})$ uniformly. Hence, writing $p_0=\Gamma J/16+y/64$,
$$
 \mathcal R\ge
 \left(\Gamma B(K)-\Gamma^2 D/16-p_0\right)+p_0(1-1/C_N)-o(1). \tag{2}
$$
For fixed $\Gamma$ the parenthesis is concave in $K$. The proof for $E$ is exactly §3 of the hybrid calculation, with $u\le .6005<2a/3$. The remaining subtracted functions are convex. The penalty $p_0$ increases with $K$. Evaluating the parenthesis at the endpoints and $p_0$ at $5/3$ proves the table using the linked rational checker. It uses the same mesh and rounding rules as the hybrid calculation, with the replacement of the single-factor profile as in (1).

## 4. The outstanding upper bound

In the variance note (5), divide by $C_N$ and put $X'=X/C_N$. Its estimate $D_{\rm var}\le 3.076 C_N+o(1)$ gives, through $K=1.68$,
$$
 X'\le128(15/7)\cdot3.076+\sqrt{X'\cdot17.039}+o(1)
$$
in the limiting sense of that proof, since $C_N\ge1$. The positive root gives $\mathcal R<487$ and still leaves a large gap to (2). Normalizing explains why the raw $.300$ target is untenable while the corrected target is not contradicted by the mean argument. It does not establish the corrected upper bound.
