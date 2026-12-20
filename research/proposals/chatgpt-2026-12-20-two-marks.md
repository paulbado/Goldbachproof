# A certificate with two marked prime factors at prescribed height

[Rational verifier](../../scripts/two_marks_20261220.py) · [Dispersion comparison](chatgpt-2026-12-19-dispersion.md)

This is a deterministic reduction. The distribution bound needed to exclude every exceptional height remains open. The finite calculation is independent of GRH and of the proposed estimates for primes above the cutoff.

## Statement

Let $P\to\infty$, $M=P/\log P$, $N$ even, $K=\log_P N$, and
$0\le\eta=30K-50\le .005$. Thus $5/3\le K\le 5/3+1/6000$.
Write $R$ for $1/M$ times the number of primes $\ell\le P$ for which $N-\ell$ has a prime factor exceeding $P$. Here $W_1$ includes the index 2, whose contribution is negligible. In the notation of the residual-band note, $W_1\ge R$.

For primes $p$ write $x_p=30\log_P p$. Split the factors of a row $N-\ell$, with multiplicity, into small factors $x_p\le10$, medium factors $10<x_p\le27$, and the remaining factors. For a medium occurrence $x$ write $i=i(x)$ when $i<x\le i+1$. Read the coefficients $\lambda,\mu,w_i,B_i,C_{ij}$ from the verifier, dividing the stored integers by $10^9$. Both $w_i,B_i$ are affine between the two listed endpoints of the cell. Put $C_{ij}=0$ for unlisted pairs, and extend symmetrically.

For squarefree $d\le P^{.9}$ define $a_d$ by this table, with zero elsewhere. The arguments $x,y$ are the scaled logarithms of the indicated prime factors.

| $d$ | factors | $a_d$ |
|---|---|---|
| prime | small $x$ | $\lambda x+\mu x^2$ |
| prime | medium $x$ | $w_i(x)$ |
| product of distinct primes | both small | $2\mu xy$ |
| product of distinct primes | small $y$, medium $x$ | $-yB_i(x)$ |
| product of distinct primes | both medium | $-C_{ij}$ |

Define the signed discrepancy at the very same $N$ by
$$
 H=\frac1M\sum_{\substack{d\le P^{.9}\\(d,N)=1}}a_d
 \left(\pi(P;d,N)-\frac{\pi(P)}{\varphi(d)}\right).
$$
Then uniformly in the stated range,
$$
 \boxed{R+H\ \ge\ .0026279-.45\eta-o(1).}
$$
In particular an all-smooth family with $K\to5/3$ forces $H\ge .0026279-o(1)$. A one-sided bound $H\le .0026$ at such a family would contradict it. On the full short interval the sufficient bound is $H\le .00037$. Elliott–Halberstam at level $.9$ restricted to these moduli would imply $H=o(1)$, since the coefficients are bounded. Bombieri–Vinogradov already removes $d\le P^{1/2}/(\log P)^A$ for suitable fixed $A$. The part above that cutoff is unresolved.

Compared with section 4 of the dispersion proposal of 19 December, the largest modulus exponent is reduced from $.9006$ to $.9000$ near $5/3$ and there is no separate upper-bound input for the terminal primes. The tradeoff is that products of two distinct primes enter $H$, and the proven interval for this certificate is shorter. The two signed discrepancies have different weights, so their numerical thresholds are not directly comparable.

## The pointwise certificate

Let $s$ be the sum of the small logarithms. For each row take
$$
 F=\lambda s+\mu s^2+
 \sum_{x\ {\rm medium}}\left(w_i(x)-B_i(x)
       \sum_{\substack{y\ {\rm small}\\x+y\le27}} y\right)
 -\sum_{\substack{\{x,y\}\ {\rm medium}\\ x+y\le27}} C_{ij}.
$$
The last sum runs over unordered pairs of different occurrences, including equal prime values if repeated. Replace the inner sum by $s$ and include all medium pairs. Denote this relaxed expression by $G$. We have $F\ge G$ because if $i\le16$ the small sum is already complete, and if $i\ge17$ both endpoints of $B_i$ are nonnegative. All $C_{ij}$ are nonnegative. In particular the small negative endpoint of $B_{10}$ is harmless.

First suppose the row is $P$-smooth. There are $h=0$ or $1$ factors with $27<x\le30$ since the total is at most $50.005$. Start with the model of total exactly $50$. The exposed coordinates have
$$
 50-30h \le s+\sum x\le 50-27h.
$$
For fixed medium cells additionally restrict $k\le s\le k+1$ for any integer $k\ge0$. All vertices of this closed polytope have integer coordinates. Indeed, with two interior coordinates one can perturb them in opposite directions, and with one interior coordinate a tight integral sum forces that coordinate to be integral. The other coordinates are already at integer endpoints. It follows that the given point is the mean of a random vertex $(S,X_1,\ldots,X_m)$. Each coordinate has variance at most $1/4$, and the absolute covariance of any two is at most $1/4$. Affineness and $\mu\ge0$ now give
$$
 G(s,\mathbf x)\ \ge\
 \mathbb E\left[G(S,\mathbf X)-\frac{\mu}4-
             \frac14\sum_j |B_{i_j}(i_j+1)-B_{i_j}(i_j)|\right].
$$
The verifier checks the expression in brackets on 3952 such tuples, allowing redundant endpoints. The minimum is $L=.999999996$.

In a genuine row the total is $50+\eta+O(P^{-2/3}/\log P)$ and at most $50+\eta$. If the exposed sum is too low, increase $s$ by $o(1)$. If it is too high, reduce $s$ and the $x$'s by at most $\eta$ in total, keeping $s\ge0$ and $x\ge i$. This is feasible because the sum of the integer lower endpoints is at most $50-27h+\eta$ and therefore at most $50-27h$. The closed cells retain their initial indices throughout this comparison. The derivatives of $G$ in absolute value are at most $.45$ along these segments. Indeed, there are at most five medium coordinates, $-.01<B_i<.078$, $0\le\lambda<.002$, $0\le\mu<.0025$, $s\le50.1$. For the derivative in $x$ the verifier checks $|\Delta w_i-s\Delta B_i|$ at $s=0,50.1-i$. Thus on smooth rows $F\ge L-.45\eta-o(1)$.

If a prime factor exceeds $P$, the exposed sum is at most $20.005$. With one medium factor in cell 10, $w>.65$, $B<.007$, $s\le10.005$. In cells 11 through 20, $w>1$, $B<.078$, $s\le9.005$. With two medium factors both lie in cell 10 and $s\le .005$, while $C_{10,10}<.67$. With none, only the nonnegative small contribution remains. Thus $F\ge G\ge0$ on every nonsmooth row. Altogether,
$$
 R+\frac1M\sum_{\substack{\ell\le P\\\ell\ {\rm prime}}}F(N-\ell)\ge L-.45\eta-o(1).
$$

## Averaging and cost

Removing rows $\ell\mid N$ costs $o(1)$ in the normalized sum since there are $O(\log P)$ and $F$ is bounded. On the other rows all factors are coprime to $N$. We may erase repeated occurrences in $F$ at total normalized cost $o(1)$. For medium primes a union bound gives $O(P^{2/3}+P^{.9})$ rows by summing $P/p^2+1$. For small primes, removing one occurrence changes $F$ by $O(x_p)$ uniformly, including the change to $s^2$. The contribution of repeated powers $p^a\le P^{.1}$, $a\ge2$, is $O(1/\log P)$ by Brun–Titchmarsh and convergence of $\sum_p\sum_{a\ge2}\log p/\varphi(p^a)$. For $p\le P^{.05}$ sum $P/p^a+1$ over just the first power exceeding $P^{.1}$, giving $O(P^{.95})$ affected rows. For $P^{.05}<p\le P^{1/3}$ sum $P/p^2+1$ with the same bound.

The resulting expression is $\sum_{d\mid N-\ell} a_d$. Reinserting excluded prime rows for coprime $d$ costs $o(1)$ by the bounded absolute row weight. Expanding the definition of $H$ gives the mean $H+A+o(1)$ with
$$
\begin{aligned}
 A={}&10\lambda+150\mu+
  \sum_{i=10}^{26}\int_i^{i+1}
      \left(w_i(x)-B_i(x)\min(10,27-x)\right)\frac{dx}{x}\\
 &-\sum_{10\le i\le j,\ i+j<27}
 \frac{C_{ij}}{1+\mathbf1_{i=j}}
 \iint_{\substack{i<x\le i+1,\ j<y\le j+1\\x+y\le27}}\frac{dx\,dy}{xy}.
\end{aligned}
$$
Indeed the prime measure $\sum_{p\le P^{.9}} x_p\delta_{x_p}/(p-1)$ converges weakly to $dx$ on $[0,27]$ by Mertens. Removing $p\mid N$ changes its mass by $o(1)$ uniformly, by splitting at $\log P$ and using $\sum_{p\mid N}\log p\le2\log P$. The limit has no atoms, so the pair diagonal disappears, and all cell and cutoff boundaries have measure zero. The small second moment is $10^2+\int_0^{10}x\,dx=150$. This also explains the same-cell factor $1/2$ in the last integral.

The verifier integrates affine weights using the alternating series through terms 13 and 14 for $\log(1+1/i)$. For $i+j=26$ it lower-bounds the triangular integral by area times the value of the convex function $1/(xy)$ at the centroid. Since each $C_{ij}\ge0$, this gives an upper bound on cost. The rational checks give $A<.997372052527$ and $L-A>.0026279$.

| Projected term | Value or directed upper bound, rounded up |
|---|---:|
| small | .379290520000 |
| medium singles | 1.064552942956 |
| mixed small/medium | −.410807806344 |
| medium pairs | −.035663604084 |

The mixed term is the principal saving. Its sign makes a lower distribution estimate for many two-prime moduli relevant. The verifier checks only the coefficient inequalities, interpolation and projected integrals. It does not prove the missing upper bound for $H$.

