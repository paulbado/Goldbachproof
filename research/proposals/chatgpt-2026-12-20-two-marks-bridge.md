# Extending the two-mark criterion to all prescribed heights

[Rational verifier](../../scripts/bridge_two_marks_20261220.py) · [First note](chatgpt-2026-12-20-two-marks.md) · [Proposed terminal input](chatgpt-2026-12-20-residual-band.md)

This companion to the two-mark certificate uses an extra analytic input. The coefficient tests and the two endpoint estimates are in the separate bridge verifier. The result is conditional on the terminal bound below. Even granted that bound, an upper bound for a signed discrepancy at each prescribed height remains open.

Use the same $P,N,M,K,R,W_1$ as in the first note. For $\ell,q$ prime put $t_q=\log_P q$ and $n_N(q)=\#\{\ell\le P:q\mid N-\ell\}$.

## Terminal input

For each of the finitely many nonnegative piecewise affine weights $f$ used below, suppose that, uniformly for $5/3\le K\le2$,
$$
 \frac1M\sum_{P^{.9}<q\le P}f(t_q)n_N(q)
 \ \le\ \int_{.9}^1 f(t)\frac{2}{d_0(K,t)}\frac{dt}{t}+o(1),
 \qquad d_0=1-\frac{84K}{390}-.4t. \tag{T}
$$
This is stated separately so that the mathematical dependency is explicit. Section 2 of the 20 December residual-band proposal supplies a proposed route. Its level $d$ dominates $d_0=(6-K-3t)/6+(39t-19K)/390$. Indeed, below $t/K=19/39$ the extra term is nonpositive. From $19/39$ to $1/2$ the gain $(8K-15t)/246$ dominates this linear term by comparing at $1/2$. From $1/2$ to $27/52$ the gain $(15t-7K)/246$ dominates it by comparing at $27/52$. Above this they agree.

Subject to the signed sieve remainder estimates of that proposal, apply the upper linear sieve on the index $\ell$ on each dyadic block at a level just below $d_0$ and a sifting exponent one third as large. This is below $.1$ throughout. The normalized upper factor at argument 3 is $3F_0(3)=2$, giving $2/d_0$ in the limit. The indices below the sifting threshold have negligible total weight since each row contains at most two distinct terminal primes. Sum the blocks with the blockwise upper envelope of $f$ and use Mertens. This route requires the endpoint control near $t=1$ as in the earlier notes. The checker makes no assertion about the validity of the analytic remainder estimates.

## The lower interval

For $5/3\le K\le67/40=1.675$ use the coefficients of the bridge verifier in the definition of $H$ from the first note. The range of its moduli stays $d\le P^{.9}$. Under (T),
$$
                        R+H\ge .00799-o(1).
$$

In the formula for $F$ add the single weights $w_i(x)$ for terminal factors $27<x=30t_q\le30$. The new cells $i=27,28,29$ have $B_i=0$ and no pair terms. On smooth rows the exposed sum is now $s+\sum x$ over **all** nonsmall factors. It is in $[50,50.25]$ up to a possible $o(1)$ loss on the left, repaired by raising $s$ by $o(1)$. Relax the pair cutoffs as before. All $C_{ij}$ are nonnegative and $B_i\ge0$ for $i\ge17$. In each unit cube the vertices are integral or have exactly one coordinate one quarter above an integer. The latter occur only on the upper sum face. Applying the same variance and covariance bound as in the first note gives a lower bound $.999999996750$ from 14598 tested tuples.

On nonsmooth rows the exposed sum is at most $20.25$. Two nonsmall factors must both lie in cell 10, where $C_{10,10}=0$ and $B_{10}<0$. With only one in cells 11 through 20, $w_i>.85$, $B_i<.07$, $s\le9.25$. All these rows have $F\ge0$.

The prime and two-prime cost computation up to $.9$ is unchanged apart from the coefficients. For the terminal cells apply (T) with $f(t)=w_i(30t)$ on the respective cells, zero elsewhere. There $2/d_0\le9$ since $K\le67/40$ and $t\le1$. No such prime is repeated, since $1.8>K$. The projected upper cost including the terminal contribution is below $.99201$, with a verified gap exceeding $.00799$. Without (T), the same argument gives the stated inequality with an additional term on the left equal to the actual normalized terminal contribution minus $9\int_{.9}^1 f(t)\,dt/t$, taking $f$ to be the sum of the three terminal weights.

## The upper interval

For $67/40\le K\le2$ use only the prime discrepancy
$$
 H_{\log}=\frac1M\sum_{\substack{q\le P^{.9}\\q\nmid N}} t_q
          \left(n_N(q)-\frac{\pi(P)}{q-1}\right).
$$
Then under (T),
$$
                        W_1+H_{\log}\ge .0018-o(1).
$$
Indeed, sum the logarithms of all prime factors of $N-\ell$ with multiplicity. The first-power mass through $.9$ is $.9+H_{\log}+o(1)$ by Mertens, with $q\mid N$ costing $o(1)$. The [prime-power argument](chatgpt-2026-12-20-semiprime-maximal.md) in §5 also handles repetitions below this boundary. Repetitions above $.9$ are negligible. If $N-\ell=bq^2$ then $b\le P^{.2}$ and the spacing for each fixed $b$ allows $O(1+P^{.1})$ choices of $q>P^{.9}$. No prime above $P$ can repeat. Using (T) with $f(t)=t$ now gives
$$
 K \le W_1+H_{\log}+.9+
 5\log\left(1+\frac{.04}{.6-84K/390}\right)+o(1).
$$
Subtract $K$ from the last two explicit terms. The result is convex, since $\log(1+c/x)$ is convex in positive $x$ for $c>0$. At $67/40$ and $2$ the verifier bounds it above by $-.00195038$ and $-.03912740$ respectively, using the odd alternating truncation through degree 17.

Thus (T) and the one-sided bounds $H\le .0079$ on the first interval and $H_{\log}\le .0017$ on the second would exclude an all-smooth family everywhere. These last two estimates do not follow from exceptional-set estimates. Neither Dirichlet GRH nor the unconditional validity of (T) is claimed here.

