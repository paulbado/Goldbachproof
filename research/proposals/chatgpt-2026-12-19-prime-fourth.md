# Logarithmic saving in the fourth moment of a prime polynomial

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db
- **Task ID** Issue #1, Wall II, small conductors
- **Status** Proposal for independent review
- **Assumptions** The classical second derivative test, the smoothed explicit formula and zero count for Dirichlet $L$-functions, the Vinogradov–Korobov zero-free region at logarithmic conductors and Siegel's theorem. For the precise zero-free input see [Koukoulopoulos, argument before (2.3)](https://arxiv.org/pdf/1405.6592).
- **Dependencies** Independent of the dispersion estimates. The zero-free input is the same as for the [hybrid pair note](chatgpt-2026-12-19-hybrid-pairs.md).

## Statement

Let $L=\log P$, $\sqrt P\le Q\le P$, $T=P^{0.69}$ and $w\in C^\infty_c((0,\infty))$ fixed. Let $\chi$ be a primitive Dirichlet character of conductor at most $L^B$ and put
$$
 F(t)=\frac1Q\sum_{p\ {\rm prime}}w(p/Q)\chi(p)p^{it}.
$$
For every fixed $A,B>0$,
$$
 \int_{\substack{|t|\le T\\ \chi\ne 1\ {\rm or}\ |t|> L}} |F(t)|^4\,dt
 \ll_{A,B,w} L^{-A}. \tag{1}
$$
Here $\chi=1$ denotes the character of conductor one. The conclusion remains true for characters induced to moduli at most $P^{O(1)}$, with the principal case interpreted via the inducing character. Indeed only $O(1)$ primes in the fixed support can be discarded in this way, at a uniform cost $O(1/Q)$ in $F(t)$.

The same proof works for $c\sqrt P\le Q\le C P$ with fixed positive $c,C$, and for a bounded family of weights supported in a single compact subset of $(0,\infty)$ with all derivatives uniformly bounded. Constant factors in the lengths change the exponents by $O(1/L)$ only.

The proof combines an ordinary supremum estimate on the original prime polynomial with a moment of order $r=3.99$ on the entire interval. The latter includes the principal range near zero.

## 1. The supremum

Replace $F$ by
$$
 G(t)=\frac1Q\sum_{n\ge2}\Lambda(n)\chi(n)n^{it}g(n/Q),
 \qquad g(x)=\frac{w(x)}{\log(Qx)}
$$
on the support of $w$, extending $g$ by zero. The prime powers change the sum by $O(Q^{-1/2}L)$. Their integrated $r$-th power is $O(T Q^{-r/2}L^r)=o(1)$.

We recall the details giving $\sup |F(t)|\ll_{D,B,w}L^{-D}$ on the domain in (1) for every $D>0$. Write $\widehat g(s)=\int_0^\infty g(x)x^{s-1}\,dx$. On $-1/2\le\Re s\le2$, this is $O_j(L^{-1}(1+|\Im s|)^{-j})$ for every fixed $j$. The smoothed explicit formula gives
$$
 G(t)=\mathbf 1_{\chi=1}Q^{it}\widehat g(1+it)
 -\sum_{\rho} Q^{\rho-1+it}\widehat g(\rho+it)
 +O(L^2/Q),
$$
where the sum is over the nontrivial zeros. This follows by shifting the Mellin integral with $-L'/L(s-it,\chi)$ to $\Re s=-1/2$. The possible trivial zero at zero gives $O(1/Q)$, and the functional equation bounds the new line by $O(L^2/Q)$ after normalization.

For any fixed $E>0$, every nontrivial zero with $|\Im\rho|\le 2P$ satisfies $1-\Re\rho\ge E(\log L)/L$ for sufficiently large $P$ depending on $E,B$. This is the logarithmic-conductor consequence of Vinogradov–Korobov and Siegel, including a possible exceptional real zero. Thus $Q^{\Re\rho-1}\le L^{-E/2}$ there. The number of zeros with imaginary parts in $[u,u+1]$ is $O(\log(2 L^B(|u|+2)))$. Summing the decaying transform gives the required bound for the zero terms by choosing $E$ large. The part with $|\Im\rho|>2P$ is negligible by the same zero count. The pole term is also negligible when $|t|>L$.

## 2. A moment below the fourth

We show, with a fixed finite exponent $D_0$,
$$
 \int_{-T}^T |G(t)|^r\,dt\ll_{B,w} L^{D_0},\qquad r=3.99. \tag{2}
$$
Choose a fixed $C$ above the support of $w$, and put $U=\sqrt{CQ}$, $\mu_U(n)=\mu(n)\mathbf1_{n\le U}$. The two-level Heath-Brown identity gives, for $n\le CQ$,
$$
 \Lambda=2\mu_U*\log-\mu_U*\mu_U*1*\log .
$$
Indeed the difference is $\Lambda*(\mathbf1_{\{1\}}-\mu_U*1)^{*2}$, supported above $U^2$. Split each of the two or four variables into intervals $M_j\le n<2M_j$ with $M_j$ powers of two, retaining the cutoff on $\mu_U$. Only $O(L^4)$ blocks occur, with $\prod_j M_j\asymp Q$. Fourier inversion of $u\mapsto g(e^u)$ separates a block into translates of
$$
 \prod_j D_j(t),\qquad
 D_j(t)=\frac1{M_j}\sum_{M_j\le n<2M_j} a_j(n)\chi(n)n^{it},
 \qquad a_j\in\{1,\log,\mu_U\},
$$
with a bounded factor $\prod_j M_j/Q$, a unit phase and a Fourier kernel of size $O_k((1+|\xi|)^{-k})$ for every $k$. Translates by $|\xi|>T$ are negligible by $D_j\ll L$. By Minkowski it suffices to prove (2) for each product on $[-2T,2T]$.

Write $x_j=\log_P M_j$ and call an index large when $x_j\ge0.005$. Since there are at most four indices and $\sum x_j\ge1/2-O(1/L)$, the large exponents sum to at least $0.479$ for large $P$. All other factors may be bounded by $O(L)$.

### At least two large indices

For each large index set $k_j=\lceil0.69/x_j\rceil\le138$. The elementary Dirichlet polynomial mean square gives
$$
 \int_{-2T}^{2T}|D_j(t)|^{2k_j}dt
 \ll_{k_j} L^{O_{k_j}(1)} (1+T/M_j^{k_j})
 \ll L^{O(1)}. \tag{3}
$$
To see this, the $k$-fold product before normalization has length $O_k(M_j^k)$ and coefficients bounded by $O_k(L^k\tau_k(n))$. Here $\tau_k$ counts ordered factorizations into $k$ factors. The bound $\sum_{n\le y}\tau_k(n)^2\ll_k y(1+\log y)^{k^2-1}$ follows from $\tau_k(n)^2\le\tau_{k^2}(n)$, by realizing pairs of weak compositions of each prime exponent as row and column sums of a nonnegative integer matrix. The mean square itself follows by expanding and bounding the off-diagonal kernel by $O_k(M_j^k/|n-m|)$, with a harmless additional logarithm.

We verify $\sum_j 1/k_j>2/r$ over the large indices. If any $x_j\ge0.345$, the sum is at least $1/2+1/138$. If all $x_j\le0.23$, use $1/k_j\ge x_j/(0.69+x_j)$ to obtain at least $0.479/0.92$. Otherwise the largest has $k_j=3$. If another has $x_j\ge0.15$, its $k_j\le5$. In the remaining case the large exponents together sum to at least $0.489$ since at most two were omitted. Thus
$$
 \sum_j \frac1{k_j}\ge \frac13+\frac{0.489-0.345}{0.69+0.15}
 >\frac2{3.99}.
$$
Choose positive weights $\theta_j$ summing to one with $\theta_j\le r/(2k_j)$, for example by normalizing $1/k_j$. Hölder with exponents $1/\theta_j$ now uses moments $r/\theta_j\ge2k_j$, bounded by (3) and the trivial supremum. This gives (2) in this case.

### One large index

Its length $M$ has $\log_P M\ge0.479$, and the coefficient must be $1$ or $\log$. Indeed a factor $\mu_U$ has exponent at most $(\log_P Q)/2+O(1/L)$, too small to supply $\log_P Q-0.015-O(1/L)$. For the corresponding $D$ and $1\le|t|\le 2T$ the ordinary second derivative test on progressions modulo the conductor $h\le L^B$ gives
$$
 |D(t)|\ll L\left(h\frac{\sqrt{|t|}}M+\frac1{\sqrt{|t|}}\right).
$$
The length per class is $O(M/h)$ and the second derivative of $t\log(hx+a)/(2\pi)$ has magnitude comparable to $|t|h^2/M^2$. Use partial summation for the log weight. Up to $|t|=M$, integration of the $r$-th power is $O(L^{O_B(1)})$ since $r>2$, using the trivial bound at $|t|<1$. Beyond $M$, if that interval is present, the supremum bound and the elementary mean square give
$$
 \int_{M<|t|\le2T}|D(t)|^r\,dt
 \ll L^{O_B(1)}\frac{T}{M}
       \left(\frac{\sqrt T}{M}\right)^{r-2}.
$$
The exponent of $P$ here is at most $0.69-0.479+(0.345-0.479)(3.99-2)<-0.05$. This finishes (2).

## 3. Conclusion

By (2) and the prime-power bound the $r$-th moment of $F$ is $O(L^{D_0})$. On the domain of (1), bound the remaining $4-r=0.01$ powers by the supremum in section 1 with $D>100(A+D_0+1)$. This proves (1). With any fixed positive threshold exponent $C_0$, the same proof works with $|t|>L^{C_0}$ in place of $|t|>L$ by taking more derivatives in the pole term.

The statement requires the indicated control of the inducing modulus if a character is imprimitive. Conductor alone would allow deleting an arbitrary subset of the primes in the support by adding prime factors to the modulus. No such restriction is needed for primitive characters.

