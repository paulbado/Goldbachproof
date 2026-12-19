# Differencing the completed modulus frequency

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II
- **Status** Proposed distribution levels for review. The prime-only problem remains open.
- **Inputs** [Semiprime indices](chatgpt-2026-12-19-semiprime-indices.md) §3, [stationary phase](chatgpt-2026-12-19-dispersion.md) §1, [the two original frequencies](chatgpt-2026-12-19-dual-shifts.md) for comparison, Poisson summation, Weil–Estermann and the second derivative test.
- **Checks** [Rational exponents and finite tests](../../scripts/dual_modulus_20261219.py)

## 1. Two levels

Let $N=P^K$ be even, $5/3\le K\le2$, $Q=P^t$ and $1/2<t<1$. Write
$$
 d_A^*=(5-K-2t)/6,\qquad d_F^*=(6-K-3t)/6 .
$$
We give two improvements for the divisor level in §3 of the semiprime note. The level $1-t$ remains available throughout. The estimates below are uniform on compact subintervals of their stated strict inequalities. As usual, a level $d$ means that $P^{d-\eta}$ is used with fixed sufficiently small $\eta>0$.

**Absolute sum on squarefree divisors.** For $t<(K+1)/3$ take
$$
 \begin{aligned}
 d&=d_A^*+\delta_A,\\
 \delta_A&=\min\left\{
 \frac{K+1-3t}{18},\ \frac{2K+2-5t}{66},\ \frac{K-1}{24},
 \ \frac{5K-1-8t}{66}\right\}.
 \end{aligned}                                                    \tag{1}
$$
For arbitrary divisor-bounded coefficients $\beta_q$ on primes in $(Q,2Q]$, there is $c>0$ such that
$$
 \sum_{a\le P^{d-\eta}}\mu^2(a)
  \left|\sum_{Q<q\le2Q}\beta_q
  \left(\#\{1\le i\le P:a\mid i,\ q\mid N-i\}-\frac P{aq}\right)\right|
      \ll P^{1-c}.                                                \tag{2}
$$
This improves both $1-t$ and $d_A^*$ for $(K+1)/4<t<(K+1)/3$, as well as for some smaller $t$. The outer sum may include a divisor-bounded weight. The conditional squarefree divisors in §3 of [marked indices](chatgpt-2026-12-19-marked-indices.md) are admissible since the primes sifting $i/p$ are smaller than $p$.

**Bilinear coefficients.** For $3K/10<t<K/2$ take
$$
 \boxed{\quad d=d_F^*+\delta_F,\qquad
 \delta_F=\min\left\{\frac{K-2t}{18},\ \frac{2K-3t}{66},
                    \ \frac{K-1}{24}\right\}.\quad}               \tag{3}
$$
This improves both $1-t$ and $d_F^*$ on this interval. At $K=5/3$ it covers $1/2<t<5/6$. In (2) replace the absolute sum by a signed sum with coefficients $\alpha_r\gamma_b$ on $a=rb$ restricted to squarefree $rb$. Here the coefficients are divisor-bounded,
$$
          b\le P^{1-t-\eta},\qquad r\le P^{d+t-1},
$$
and every prime factor of $b$ is at most $P^{.1}$. One may use $P^{.12}$ for $t\le .78$. This gives the new level for Iwaniec's bilinear remainder in the semiprime estimate with cutoff at most $\min(P^{.1},P^{(d-\eta)/2})$. For the upper bound on $.1$-rough indices one may always sift at exponent $\min(.1,(d-\eta)/3)$. The odd-index versions of both estimates hold for odd $a$ with continuous term $P/(2aq)$.

The proof uses the longer variable that appears when one completes the sum in the original modulus $q$. The relevant period factors are determined by the squarefree divisors. The increase in (3) near $t=K/3$ uses shifts longer than the minimal lengths needed for the two diagonals. For example at $K=5/3$, $t=.6$, the level in (3) is $49/110$ instead of $19/45$. At $t=.78$ for this same $K$, (1) gives $103/330$ instead of $133/450$.

## 2. Interpolating the split

The same proof permits intermediate factorizations. Choose $0\le s\le1-t$ and set
$$
 \begin{aligned}
 d&=d_A^*+s/6+\delta, & r_0&=d-s,& h&=d+t-1,\\
 j_0&=K-2t+h+r_0=\frac{2K+2-5t-2s}{3}+2\delta,
 & x&=3\delta.
 \end{aligned}
$$
Assume $h>0$ and $\delta>0$ with
$$
 \delta\le\min\left\{\frac{K+1-3t-s}{18}, \frac{2K+2-5t-2s}{66},\ \frac{K-1}{24}, \frac{5K-1-8t+s}{66}\right\}.                                  \tag{4}
$$
When $h\le0$ the ordinary trivial estimate already gives the desired level. Put $s'=\max(0,s-\eta)$ and use $b\le P^{s'}$, $r\le P^{d-\eta-s'}$. Every $b$ used must have a factorization $b=b_1b_2$ satisfying
$$
 \log_P b_1\le j_0-r_0-2x,\qquad
 \log_P b_2\le j_0-r_0-4x .                                      \tag{5}
$$
Both caps are nonnegative by the last part of (4). A sufficient condition is that every prime divisor of $b$ has exponent at most
$$
        2j_0-2r_0-s-6x=(5K-1-8t-2s)/3-16\delta.                  \tag{6}
$$
Indeed multiply prime factors into $b_1$ until the remaining product fits the second cap. The last factor cannot cause an overflow at the first cap by (6). This is a split of an individual modulus made after Cauchy, so the coefficients of $b$ need no further factorization.

At $s=0$, use $b=1$ and phases on $r$ to obtain (1)–(2). At $s=1-t$ the last bound of (4) is automatic since
$$
 (5K-9t)/66-(K-2t)/18=(4K-5t)/198>0.
$$
Here $h=d_F^*+\delta_F+t-1>0$ because $t>3K/10$ and $K\ge5/3$. For instance the third entry of (3) gives $h=(12t-3K-1)/24>0$ and the other two give $(7t-2K)/18$ and $(10t-3K)/22$. At this split, (6) is at least $(7K-9-2t)/9\ge1/9$, and at least $.122$ for $t\le .78$. Thus the assumptions of (3) suffice.

## 3. The completed frequency

Use the smooth Fourier reduction in the semiprime note §3 with $n=N$ for (2), and $n=N/2$ for the odd version. We may take $d<t$ since the second bound in (4) implies
$$
 d\le (57-9K-27t+9s)/66\le (22-3K-12t)/22<t.
$$
The nonzero Fourier variables have $0<|h_i|\ll H=P^{O(\xi)}RSQ/P$, where $R,S$ are the local dyadic lengths of $r,b$. Take $\xi$ sufficiently small after $\eta$ and ignore empty ranges. The parameter $P^{O(\xi)}$ allows a smooth endpoint approximation as in §3 of the marked note. The two discarded strips of length $O(P^{1-\xi})$ have summed error $O(P^{1-\xi+o(1)})$ for the actual count, since the rows have divisor-bounded multiplicity and each $N-i$ has $O(1)$ prime factors above $Q$. The reference term changes by the same order up to logarithmic factors. Cauchy in $q,b$ gives a diagonal cost $\ll P^{O(\xi)+o(1)}\sqrt{PQS}$, saving a power since $t+s'\le1-\min(1-t,\eta)$.

For the off-diagonal take $r_1=gu$, $r_2=gv$, $(u,v)=1$ and
$$
          m=guvb,\qquad k=h_1v-h_2u\ne0.
$$
All four factors $g,u,v,b$ are pairwise coprime by squarefreeness. With a fixed smooth compactly supported majorant $w$ inside $(0,\infty)$ the completed sum over integers is
$$
 C(k)=\sum_{(q,m)=1}w(q/Q)e(nk\overline m/q).
$$
By conjugation take $k>0$. Put $T=nk/(mQ)$ and $J=nk/Q^2=mT/Q$. We have
$$
   T\gg P^{K-t-2d+s},\quad
   K-t-2d+s=(4K-t-5)/3+2s/3-2\delta\ge5/36,
   \qquad J\ll P^{j_0+O(\xi)}.
$$
The first two inequalities use the actual modulus bound $m\le R^2 S$ up to constants and $\delta\le1/24$. The last uses $k\ll HR$.

Completion by Poisson summation and the stationary phase transformation in §1 of the dispersion note give
$$
 C(k)=\frac Q{\sqrt{mT}}\sum_{j\asymp J} f(j) V(j/J)
                   e(2\sqrt{nkj}/m)+O(P^{-100}),\qquad
 f(j)=m^{-1/2}S(-nk,-j;m),                                      \tag{7}
$$
where $S(a,b;m)$ is the classical Kloosterman sum. For clarity the smooth factor is uniformly bounded in $C^1$ in the **frequency** direction as well. In the integral with phase $T(1/y+zy)$, $z=j/J$ in a compact positive interval, put $v=1/\sqrt y-\sqrt{zy}$. The phase becomes $T(v^2+2\sqrt z)$ and the transformed amplitude and its $z$ derivative have uniformly bounded smooth norms on fixed compact support. The second derivative bound in $v$ gives $O(T^{-1/2})$ for both integrals. A smooth cutoff in $z$ can be inserted since the other frequencies are nonstationary. If the sum is nonempty, $J\gg1$.

Split $m=UV$ with $U=gu b_1$, $V=v b_2$. By the Chinese remainder theorem and Weil–Estermann, $f(j)$ factors into functions of $j$ of periods $U,V$ whose suprema have product at most
$$
                   P^{o(1)}(nk,m)^{1/2}.                          \tag{8}
$$
This time the gcd is taken with $nk$. We account for it after applying the frequency estimate.

## 4. Choosing and averaging the shifts

Write $u_i=\log_P b_i$ and
$$
             w_* = \max(6x,j_0-t+8x).
$$
For each fixed $b$ choose two exponents $a_1,a_2$ satisfying
$$
 a_1\ge 2x,\quad a_2\ge4x,\quad a_1+a_2=w_*,\qquad
             a_i\le j_0-r_0-u_i .                                \tag{9}
$$
The separate minimum requirements follow from (5). Their total available capacity is at least $2j_0-2r_0-s$. Subtracting $j_0-t+8x$ leaves $K-1-24\delta\ge0$ by (4), proving existence. Also
$$
                       w_*\le3j_0-t-8x .                          \tag{10}
$$
Indeed $3j_0-t\ge14x$ and $j_0\ge8x$ by the first two entries of (4). These are the two comparisons needed for (10).

After removing (8), write the two bounded periodic factors as $\alpha(j)$ and $\lambda(j)$. Over any subinterval of $j\asymp J$ the sum of $\alpha(j)\lambda(j)e(F(j))$, $F(j)=2\sqrt{nkj}/m$, divided by $J$ is
$$
 \ll E_1^{1/2}+E_2^{1/4}
       +\left(\frac{Q P^{w_*}}{J^3}\right)^{1/8}
       +\left(\frac{J E_1 E_2}Q\right)^{1/8},
 \quad E_1=P^{-a_1}+U/J,\quad E_2=P^{-a_2}+V/J.                 \tag{11}
$$
To see this, choose shift counts $A=\lfloor\min(P^{a_1},J/U)\rfloor$ and $B=\lfloor\min(P^{a_2},J/V)\rfloor$. If either is zero, (11) is trivial. Average the translates by $aU$ for $1\le a\le A$ before Cauchy. The union of the supports has length $O(J)$ and $\alpha$ is invariant. Expand the resulting square before taking the absolute value of each correlation, retaining the sum over all $j$ within each such correlation, exactly as in §3 of the two-frequency proof. The diagonal costs $O(1/A)$ in the normalized square. For each nonzero difference the remaining product of $\lambda$ values is periodic modulo $V$. Repeat with $lV$ for $1\le l\le B$, then apply Cauchy over $a$. The normalized bound is
$$
 A^{-1/2}+B^{-1/4}+
 \left(\frac1{ABJ}\sum_{a\le A,\ l\le B}\left|
      \sum_{j\in I_{a,l}}e(\Delta_{aU}\Delta_{lV}F(j))\right|\right)^{1/4}
$$
up to an absolute factor. The intervals $I_{a,l}$ impose that all translates are in the original interval. Since $F^{(4)}$ has constant sign and magnitude comparable to $T/J^4$, the second derivative of the double difference has size comparable to $W/J^2$, with
$$
                  W=T al UV/J^2= Qal/J .
$$
The second derivative test bounds the inner sum by $O(\sqrt W+J/\sqrt W)$. Averaging the inverse term uses $\sum_{a\le A}a^{-1/2}\ll\sqrt A$ and the analogous bound for $l$. This gives (11), and partial summation reinstates the smooth weight of (7).

Multiplying (11) by $JQ/\sqrt{mT}=\sqrt{QJ}$, one obtains, uniformly even when $J$ is small,
$$
              |C(k)|\ll P^{O(\xi)+o(1)}(nk,m)^{1/2}
                            P^{(t+j_0)/2-x}+O(P^{-100}).           \tag{12}
$$
Indeed $U\ll P^{j_0-a_1}$ and $V\ll P^{j_0-a_2}$ by (9). For $J\le P^{j_0}$ replace $E_i$ by $O(P^{-a_i}P^{j_0}/J)$. After multiplication by $\sqrt J$ the four terms of (11) are nondecreasing in $J$ (the first can be constant). Thus evaluation at $P^{j_0}$ suffices, allowing $P^{O(\xi)}$ for the actual cutoff. The first two terms then use the lower bounds in (9), the third uses (10), and the fourth uses $w_*\ge j_0-t+8x$.

## 5. The gcd average and conclusion

The average cost of (8) is at most $P^{o(1)}$ by the following bound.
$$
 \sum_{b\asymp S}\sum_{r_1,r_2\asymp R}
  \ \sum_{0<|h_1|,|h_2|\ll H,\ k\ne0}
      (nk,m)^{1/2}\ll P^{o(1)} S R^2 H^2                         \tag{13}
$$
with the original squarefree restrictions. First, $k$ is independent of $b$. Thus for fixed $k\ne0$ the sum of $(nk,b)^{1/2}$ over $b$ costs $O(S\tau_0(nk))$, by expansion over divisors of $nk$ and counting multiples up to $2S$. Here $\tau_0$ denotes the divisor count. The remaining gcd factor is at most
$$
 g^{1/2}(n,u)^{1/2}(n,v)^{1/2}(h_1,u)^{1/2}(h_2,v)^{1/2},
$$
since $(k,u)=(h_1,u)$ and $(k,v)=(h_2,v)$. The same divisor expansion on the two **nonzero** $h_i$ costs $P^{o(1)}H^2$. For fixed $g$, summing over $u,v\ll R/g$ costs $P^{o(1)}(R/g)^2$ apart from $g^{1/2}$. Summing $g^{-3/2}$ proves (13). Relaxing any coefficient supports in this positive estimate is legitimate.

Finally the Cauchy square divided by $P^2$ has off-diagonal bound
$$
 \ll \frac{P^{O(\xi)+o(1)}}{R^2S Q}
          S R^2 H^2 P^{(t+j_0)/2-x}
 \ll P^{-2\eta+O(\xi)+o(1)}
$$
from (12)–(13), since $H\ll P^{h-\eta+O(\xi)}$ and $2h+(j_0-t)/2=x$. Taking $\xi$ sufficiently small proves the saving. The same estimate holds on all local blocks. Both the harmonic changes and the dyadic sums in the semiprime and marked analyses can therefore use the new levels on the stated compact sets.

For (2) one may even remove the squarefree restriction. Use §6 of the two-frequency proof with coprime periods $g_1u,g_2v$, each $\ll R$. Inequality (8) and the upper bound for its average still hold, using $(nk,guv)\le g(nk,u)(nk,v)$. No change to the split condition is needed at $s=0$.
