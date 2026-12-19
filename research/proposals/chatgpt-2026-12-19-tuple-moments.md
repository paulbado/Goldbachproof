# Triangles and longer repeated patterns in the short-gap window

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Pointwise necessary conditions proposed for review. No upper bound excluding them.
- **Dependencies** [Short gaps](chatgpt-2026-12-19-short-gaps.md), [progressions](chatgpt-2026-12-19-smooth-layer.md) for sections 4 and 5, [rational checker](../../scripts/tuple_moments_20261219.py).

## 1. The original window

Use the assumptions and notation of the short-gaps note, in particular $5/3\le K\le2$, restricted support, $M=P/L$, $\rho=\varphi(N)/N$, $\mathcal B=\{qr:\sqrt P<q<r\le P,\ q,r\text{ prime}\}$, the cofactor range $\mathcal D$ and the internally deficient set $C$. Put $H=8\rho L^2$.

For $k\ge2$ and a set $U$ of prime indices write
$$
 T_k(U)=\frac1M\sum_{d\in\mathcal D}
 \sum_{0=h_1<h_2<\dots<h_k<H\atop 2\mid h_j}
 \left(1-\frac{h_k}{H}\right)
 \#\{m:\ m+h_j\in\mathcal B,\ N-d(m+h_j)\in U\ \text{for all }j\}.
$$
In particular $T_2=A_4$. Every two different products in such a tuple are coprime because their gap is smaller than $\sqrt P$. Thus every pair of its indices has exact gcd $d$ on the two complementary rows. There are $2k$ distinct displayed prime factors within each tuple.

The first numerical column below is a lower bound on $T_k(C)$ and hence on $T_k(I)$. The second is a lower bound on the number of tuples from $C$ with **one common list** $(h_1,\ldots,h_k)$, in units of $P/L^{2k-1}$. All indices in this second assertion are disjoint across and within tuples. The last column gives a parameter used in the proof.

| $k$ | $T_k(C)$ exceeds | Disjoint tuples with a common list exceed | $\Gamma$ |
|---:|---:|---:|---:|
| 2 | 1.0448 | .087 | 45/4 |
| 3 | 1.411 | .100 | 25 |
| 4 | 1.043 | .117 | 30 |
| 5 | .416 | .113 | 165/8 |
| 6 | .0665 | .060 | 33/8 |

All moment inequalities hold simultaneously. In particular a pointwise upper bound $T_3(I)\le1.411+o(1)$ would suffice by the strict numerical margin. This calls for correlations of three products of primes with three prime indices.

## 2. An integer inequality for the sliding counts

For a progression version let $W=P^{o(1)}$ be coprime to $N$. Write
$$
 M_W=M/\varphi(W),\quad \sigma=\rho\varphi(W)/W,\quad H=c\sigma L^2
$$
for fixed $c>0$. Use the same tuple count on cofactors $W\mid d$ normalized by $M_W$, and denote it by $T_{k,W,c}(U)$. We will only need $W=1,c=8$ for section 1.

At each eligible $d$ let $B_d$ count the available products $m$ and $F_d(t)$ count those in $(t,t+H]$. We may use a subset of the available products on each cofactor. Suppose that for $R=K-a$, $\omega(v)=\max(v-a,R/3)$, $v_d=K-\log_P d$, one has
$$
          \frac1{M_W}\sum_d B_d\omega(v_d)\ge B(K)-o(1). \tag{1}
$$
In the applications below we have $a=.94$ and $B(K)=.20506+.97(K-5/3)$ by (3) of the short-gaps note at $W=1$ or (7) of the progression note.

For integers $n\ge0$ and real $z\ge0$ put
$$
 \Psi_k(z)=\sum_{j\ge0}\left(z-\binom{j}{k-1}\right)_+ .
$$
Then $\binom nk\ge zn-\Psi_k(z)$ because $zn-\binom nk$ is the sum of the first $n$ differences $z-\binom j{k-1}$. Apply this to $n=F_d(t)$ with $z=\Gamma\omega(v_d)$. The length of an interval of $t$ covering the support of $F_d$ is at most $P/d+H$. The integral of $F_d$ is $HB_d$ and a tuple contributes $(H-h_k)_+$ to the integral of $\binom{F_d}k$. Hence
$$
 T_{k,W,c}(U)\ge
 \Gamma B(K)-\frac1c\int_1^K\Psi_k(\Gamma\omega(v))\,dv-o(1). \tag{2}
$$
Indeed the unit losses cost $O_{k,\Gamma}(P^{.999998}/M_W)=o(1)$. For the terms with $P/d$ use $P/(HM_W)=W/(c\rho L)$, write $d=Wu$ and sum over $(u,N)=1$. The uniform coprime harmonic estimate in the short-gaps note and partial summation apply, since $d\le P^{K-1}$ on nonempty classes and the integrand is nonnegative with bounded variation. We may enlarge the integral to all $1\le v\le K$.

For $b_j=\binom j{k-1}$ the $j$-th integral in (2) is exactly
$$
 \left(\frac R3-(1-a)\right)\left(\frac{\Gamma R}3-b_j\right)_+
 +\frac{\Gamma}{2}\left[\left(R-\frac{b_j}{\Gamma}\right)_+^2
                 -\left(\frac R3-\frac{b_j}{\Gamma}\right)_+^2\right]. \tag{3}
$$
Its right derivative in $R$ equals
$$
 (\Gamma R-b_j)_++\frac\Gamma3\left(\frac R3-(1-a)\right)
                  \mathbf1_{\Gamma R/3\ge b_j},
$$
which is nondecreasing in our range. The bound in (2) before its error is therefore concave for affine $B(K)$. The checker evaluates only $K=5/3,2$ using rational arithmetic. The first table follows for the displayed parameters. This is an integer refinement of the short-gap estimate.

## 3. Congruences and common lists

For any fixed odd prime $p\le k$ the offsets cannot cover all residues modulo $p$, since every product is free of prime factors below $\sqrt P$. For indices greater than $k$ there is a second restriction. If $p\nmid Nd$, the products avoid both $0$ and $N/d$ modulo $p$, so the offsets miss at least two residues. If the only missing residues are $b,b'$, then
$$
                    N/d\equiv\pm(b-b')\pmod p. \tag{4}
$$
In fact the missing residues are $-m$ and $N/d-m$. In particular, for $3\nmid Nd$ every shift is divisible by 3. More generally any list occupying $p-1$ residues forces $p\mid Nd$. The same facts hold for any fixed larger prime $p$ after excluding indices at most $p$. Removing any fixed bounded set of indices costs $O_k((1+H)^{k-1})=o(M_W)$ tuple occurrences, because each index has at most three eligible cofactors.

For the numerical bounds it suffices to use the universal restriction from the products alone. Set
$$
 \beta_k=\prod_{3\le p\le k\atop p\ {\rm prime}}
 \left(1-\sum_{j=0}^{p-1}(-1)^j\binom{p-1}j(1-j/p)^{k-1}\right).
$$
The inner sum is the probability that $k-1$ uniform independent residues cover the $p-1$ nonzero residues. Since $h_1=0$, inclusion–exclusion and the Chinese remainder theorem give the density $\beta_k$ for avoiding full coverage at these primes. For fixed $k$, the total weight $1-h_k/H$ of the allowable lists is therefore at most
$$
            (\beta_k+o(1))\frac{(H/2)^{k-1}}{k!}. \tag{5}
$$
Indeed the even shifts are equidistributed modulo the fixed odd product. Summing over distinct unsorted shifts, then dividing by $(k-1)!$, gives the ordered simplex. The mean of one minus the largest coordinate on the unit cube in $k-1$ dimensions is $1/k$. Repeated coordinates contribute only $O_k(H^{k-2})$. Here $H\to\infty$ since $1/\sigma\ll1+\log L$ by Mertens.

Divide the lower bound for the weighted sum by (5). For any fixed list an index determines the entire tuple once its position and its cofactor are known. A row has at most three possible cofactors since it has at most three prime divisors above $\sqrt P$. Thus it appears in at most $3k$ tuples of that list. Greedy selection removes at most $3k^2$ tuples per step. Since $H/2\le2L^2$ in section 1, a strict lower bound $t$ from the exact endpoint computations gives the disjoint count
$$
       \left(\frac{t k!}{3k^2\beta_k 2^{k-1}}-o(1)\right)
                 \frac{P}{L^{2k-1}}.
$$
The checker uses the unrounded lower bounds. For the triple and longer lists the same differences among quotient products must thus recur on many disjoint sets of genuine prime indices.

## 4. Conditioning on prime-index progressions

Use the weighted first moment of the [progression note](chatgpt-2026-12-19-smooth-layer.md) whenever it provides (1) with $a=.94$ and $B(K)=.20506+.97(K-5/3)$. With $c=8$, the entire first table applies to $T_{k,W,8}(U)$. In the disjoint-count column the unit $P/L^{2k-1}$ is now replaced by
$$
               \frac{M_W}{(2\sigma L^2)^{k-1}}.
$$
This uses $H/2=4\sigma L^2$ in (5). All common shifts are below $8\sigma L^2$.

There is also a refinement at the original width when $3\nmid N$, using (1) for $W=3$. Take all eligible records on $I$ at the original cutoff, and still normalize by $M$. Write $S$ for the weighted first moment on all these records and $S_3$ for its restriction to $3\mid d$. We have
$$
 S\ge B(K)-o(1),\qquad S_3\ge\tfrac12 B(K)-o(1).
$$
The first follows from the smaller set $C$, the second from the progression $i\equiv N\pmod3$ since $M_3=M/2$ and products in $\mathcal B$ are coprime to 3. Thus at least half the reference first-moment lower bound is forced in a class of just one third of the harmonic mass.

Apply the integer inequality with $z=\Gamma_3\omega(v_d)$ for $3\mid d$ and $z=\Gamma_0\omega(v_d)$ otherwise, with $\Gamma_3\ge\Gamma_0\ge0$. The linear term is $\Gamma_0 S+(\Gamma_3-\Gamma_0)S_3$. The costs of the two classes have proportions $1/3$ and $2/3$ respectively, by writing $d=3u$ in the first and subtracting from the full harmonic sum for the second. This calculation uses the whole ranges of eligible coprime integers before restricting to nonempty classes. With $J_k(\Gamma)$ denoting the integral in (2), we get
$$
 T_k(I)\ge\frac{\Gamma_3+\Gamma_0}{2}B(K)
       -\frac{J_k(\Gamma_3)+2J_k(\Gamma_0)}{24}-o(1).
$$
As before the right side before its error is concave. For $\Gamma_0=0$ take $J_k(0)=0$. The following common-list bounds are again in units of $P/L^{2k-1}$. The last four lines already follow on the class $3\mid d$ alone.

| $k$ | $T_k(I)$ exceeds | Disjoint tuples with a common list exceed | $\Gamma_3$ | $\Gamma_0$ |
|---:|---:|---:|---:|---:|
| 2 | 1.203 | .100 | 69/4 | 33/4 |
| 3 | 2.280 | .162 | 129/2 | 99/8 |
| 4 | 3.036 | .341 | 142 | 59/8 |
| 5 | 2.869 | .779 | 747/4 | 15/8 |
| 6 | 1.853 | 1.68 | 1429/8 | 0 |
| 7 | .766 | 3.02 | 215/2 | 0 |
| 8 | .183 | 3.90 | 123/4 | 0 |
| 9 | .0194 | 2.695 | 31/8 | 0 |

This refinement uses genuine primes and comparability of the conditional first moment. It does not assert that the original family $C$ itself has the same conditional distribution. The pointwise upper estimates excluding such lists remain open.

## 5. Several small primes at once

Let $W$ be any squarefree product of odd primes not dividing $N$. In this section retain the original window $H=8\rho L^2$, the normalization $M$, and all records on $I$. Suppose the first moment (1) is available for each $e\mid W$, with the same $a=.94$ and $B(K)$ and with a uniform $o(1)$. All sums on $d$ may be restricted to $d\le P^{K-1}$, as is automatic on represented cofactors. This is the only progression input. We allow $W=P^{o(1)}$ when the input is available in that range.

For each $p\mid W$ put
$$
 f_p(d)=
 \begin{cases}p/(p-1),&p\mid d,\\
 p(p-2)/(p-1)^2,&p\nmid d,
 \end{cases}
 \qquad f(d)=\prod_{p\mid W} f_p(d).
$$
Let $\mathbb E$ mean expectation for independent divisibility events with probabilities $1/p$. Then $\mathbb E f=1$ and
$$
 \mathbb E(f\mathbf1_{e\mid d})=1/\varphi(e)\quad(e\mid W).
$$
Define $C_j=\mathbb E f^j$ for integers $j\ge1$. In particular
$$
 C_2=\prod_{p\mid W}\left(1+\frac1{(p-1)^3}\right).
$$
Every $C_j$ is bounded uniformly in $W$ for fixed $j$, by expansion of the local factors, which are $1+O_j(p^{-3})$. This weight reflects the two different densities of a divisibility condition. Among prime indices the class $i\equiv N\pmod p$ has reference density $1/(p-1)$, whereas the harmonic cofactor density is $1/p$.

Every product $f^j$ is a positive linear combination of $\mathbf1_{e\mid d}$ for $e\mid W$. For any such combination $U=\sum_{e\mid W}c_e\mathbf1_{e\mid d}$ with $c_e\ge0$ the first moment therefore gives
$$
 \frac1M\sum_d B_d\omega(v_d)U(d)\ge (B(K)-o(1))\mathbb E(fU). \tag{6}
$$
Here $B_d$ counts all eligible rows of $I$. Indeed each summand supported on $e\mid d$ has access to the lower bound on its own progression, and division by $M$ instead of $M_e$ gives the factor $1/\varphi(e)$. The subsets of records witnessing the different lower bounds need not coincide.

For every fixed nonnegative bounded weight $w$ of uniformly bounded variation in $v$, the corresponding harmonic upper bound is
$$
 \sum_d\frac{U(d)w(v_d)}{\rho dL}
 \le \mathbb E U\left(\int_1^K w(v)\,dv+o(1)\right).
$$
For each $e$, write $d=eu$. The coprime harmonic sum and partial summation give the estimate with factor $1/e$ and uniform error inside the parentheses. Now sum the nonnegative coefficients. Thus both estimates hold without a loss of the number of divisors of $W$.

### The pair score

Put $J=\int_1^K\omega(v)\,dv$ and $D=\int_1^K\omega(v)^2\,dv$ as in (4) of the short-gaps note. Apply the integer inequality with $z=\Gamma f(d)\omega(v_d)$. For $z\ge0$,
$$
 \Psi_2(z)=\frac{z^2+z+\{z\}(1-\{z\})}2\le\frac{z^2+z}2+\frac18 .
$$
Using (6) and the harmonic bounds, then optimizing over $\Gamma$, gives
$$
 \begin{aligned}
 A_4(I)&\ge \Gamma B(K)C_2-\frac{\Gamma^2DC_2+\Gamma J}{16}
                -\frac{K-1}{64}-o(1)\\
 &= \frac{4(B(K)C_2-J/16)^2}{DC_2}-\frac{K-1}{64}-o(1)
 \end{aligned}
$$
where the last line uses $\Gamma=8(B(K)C_2-J/16)/(DC_2)$. The optimizer stays positive and bounded. The unit losses from the ends of the sliding intervals are still $o(1)$ since $f(d)\le W/\varphi(W)=P^{o(1)}$. As a function of $C_2\ge1$, the derivative of the explicit optimized expression is at least $4(B(K)^2-J^2/256)/D>1.24$. The rational checker verifies this and a strict lower bound $1.041$ at $C_2=1$ on 3000 intervals of equal length. Consequently
$$
                  A_4(I)>1.041+1.24(C_2-1)
$$
for sufficiently large $P$. If the progression input holds for arbitrary fixed products, one may also take $W$ supported on $p\le Z$, $p\nmid 2N$, then send $Z$ to infinity. The tail of the product is uniformly $1+O(1/Z^2)$. In particular the full choice of $W$ in the progression note gives $C_2=C_N+o(1)$ for $C_N$ of the [four-form bound](chatgpt-2026-12-19-four-forms.md), since its omitted exceptional prime tends to infinity when present. The strict rational margin therefore gives $A_4(I)>1.041 C_N+.199(C_N-1)$ for sufficiently large $P$.

### General order

For any fixed $k\ge2$ take $z=\Gamma f(d)^{k-1}\omega(v_d)$. The bound $\binom nk\ge(n-k+1)_+^k/k!$ implies
$$
 \Psi_k(z)\le(k-1)z+\frac{k-1}{k}((k-1)!)^{1/(k-1)}z^{k/(k-1)} .
$$
Indeed $\Psi_k(z)$ is the maximum of $zn-\binom nk$ on integers $n\ge0$, by the ordered differences used above. Optimize over the real variable $(n-k+1)_+$ for an upper bound. Write $D_k=\int_1^K\omega(v)^{k/(k-1)}\,dv$. Substitution in the sliding-interval inequality and optimization over $\Gamma\ge0$ now yield
$$
 T_k(I)\ge \frac{8^{k-1}}{k!}\,
 \frac{\left(B(K)C_k-\frac{k-1}{8}J C_{k-1}\right)_+^k}
      {(D_k C_k)^{k-1}}-o(1).
$$
For fixed $W$ the exact piecewise formula can instead be used. Take any nonnegative linear combination $U$ as in (6) and $z=U(d)\omega(v_d)$. Inclusion–exclusion over this fixed finite set of primes gives the cost on each exact divisibility class and thus
$$
 T_k(I)\ge B(K)\mathbb E(fU)-\frac18\mathbb E J_k(U)-o(1).
$$
The two-threshold proof at 3 is a special case. This form keeps the discrete effect of the diagonal and avoids any smooth approximation to the binomial coefficient.
