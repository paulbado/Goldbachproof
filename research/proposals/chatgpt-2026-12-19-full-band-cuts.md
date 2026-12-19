# A cut obstruction with the original kernel throughout Wall II

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 3556311e089b91513e8c5d230e10130ec04ec310 on the review branch
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposed reduction for independent review. The pointwise arithmetic exclusion is open.
- **Checks** [Directed comparisons](../../scripts/full_band_cuts_20261219.py), [kernel](../../scripts/original_kernel_20261219.py) and [subset integrals](../../scripts/internal_cuts_20261219.py)

## 1. Statement and sufficient upper bound

Fix $0<\epsilon<1/3$. Let $N=P^K$ be even, $5/3\le K\le 2-\epsilon$, $M=P/\log P$. A prime row is an odd prime $\ell\le P$. Assume every $N-\ell$ is $P$-smooth. All conclusions refer to the same prescribed height for sufficiently large $P$ depending on $\epsilon$.

Use $a=2671/2000$, $t_p=\log_P p$ for primes and the original weights
$$
 w_K(t)=(1-a(K-t))_+,\qquad
 c_K(u,v)=\max(1/3,1-a(K-u-v)-w_K(u)-w_K(v)).
$$
Vertices are primes $\sqrt P<q<P$. As in [internal cuts](chatgpt-2026-12-19-internal-cuts.md), for distinct vertices put
$$
 C_{qr}=\mathbf1_{qr\le N}c_K(t_q,t_r),\qquad
 W_{qr}=C_{qr}\sum_\ell\mathbf1_{qr\mid N-\ell}.
$$
Set both diagonals to zero. Write $h(H)=\sum_{q\in H}1/q$, $T_H=\sum_{q<r\in H}W_{qr}$ and $J_H=\sum_{q<r\in H}C_{qr}/(qr)$. For disjoint $A,B$, the cross sums $T(A,B),J(A,B)$ count each unordered cross pair once.

The composite selector has a smaller roughness cutoff than in the ten-factor result. Set $m=1-a/2=.33225$, $v=2-K$, and
$$
 n=\min\{j\ge1:v\,j!>4(1+a/2)\cdot10^6\},\qquad
 x=\lceil2(n+1)/v\rceil.
$$
These are bounded for fixed $\epsilon$. In particular $x=72$ at $K=5/3$ and $x\le75$ through $K=1.68$. Use
$$
 \begin{aligned}
 X_i&=\sum_{p\le\sqrt P}v_p(N-i)t_p,\qquad
 F_i=\begin{cases}
 1-aX_i,&K\le 1+1/a,\\
 m(K-1-X_i)/(K-3/2),&K>1+1/a,
 \end{cases}\\
 \mathcal C&=\{1<i\le P:P^-(i)>P^{1/x},\ \Omega(i)\ge2\},\\
 Y_q^*&=\frac qM\sum_{\ell:\,q\mid N-\ell} F_\ell,\qquad
 Z_q^*=\frac qM\sum_{i\in\mathcal C}F_i
                 (1/q-\mathbf1_{q\mid N-i}).
 \end{aligned}
$$
Here $P^-$ denotes the least prime factor and $\Omega$ counts factors with multiplicity. In particular $Z_q^*$ is a signed discrepancy computed entirely on composite rows. Take $\lambda=.42001$ and
$$
          G=\{q:Y_q^*>\lambda,\ Z_q^*>\lambda-m=.08776\}.
$$

**Proposition.** For either choice
$$
            (\kappa,l)=(2.28,.00008)\quad\text{or}\quad(2.27,.0018),
$$
one has
$$
 \boxed{\quad T_G/M-\kappa J_G-l h(G)>.00007 .\quad}                \tag{1}
$$
This also holds with the selector $\{q:Z_q^*>.08776\}$ alone. Thus an upper bound $T_G/M\le 2.28 J_G+o(1)$ just for that composite-selected set would suffice to rule out the assumed support. The strict lower bound in (1) is conditional on the support. It is not a proof of any upper estimate for $T$.

There is a family of disjoint nonempty sets $H\subseteq G$ with total reciprocal mass above $.000005$. Each satisfies, with $\tau=\kappa+.00001$,
$$
 \begin{aligned}
       T_H/M&>l h(H)+\tau J_H,\\
       T(A,B)/M&\ge\tau J(A,B) &&(A\sqcup B=H),\\
       \frac qM\sum_{r\in H}W_{qr}
            &\ge l+\tau\sum_{r\in H}\frac{C_{qr}}r &&(q\in H).
 \end{aligned}                                                       \tag{2}
$$
Every member has more than $lP^{1-K/2}/\log P$ vertices. In the critical band $K\le1.68$ at least one has $h(H)>l/7.535$. Outside that band the total-mass and individual-cardinality assertions do not by themselves give a positive constant lower bound for the mass of a single member.

Consequently, a different sufficient estimate is to find in **each** eligible set a cut with $J(A,B)>0$ and $T(A,B)/M\le2.28 J(A,B)$. Pairs with $qr>N$ cannot help furnish this cut. In the high range the obstruction permits many separate components.

## 2. The two endpoint tests

Write $F_i=A_0-A_1 X_i$. In both branches $0<A_0\le1$, $0<A_1\le a$ and $A_0-A_1/2=m$. In the second branch these follow from $m/(1/a-1/2)=a$. The row argument of [deficit core](chatgpt-2026-12-19-deficit-core.md) §3 extends over the whole band with this choice. To see it, omit $o(M)$ rows with a repeated prime factor above $\sqrt P$ by [semiprime indices](chatgpt-2026-12-19-semiprime-indices.md) §2 and the possible endpoint $P$. For any set $U$ let $B_\ell$ be the large prime divisors of $N-\ell$ and $b_\ell=|B_\ell\setminus U|$. Then
$$
       F_\ell-\sum_{q\in B_\ell} w_K(t_q)
       \le b_\ell F_\ell+
                 \sum_{\{q,r\}\subseteq B_\ell\cap U}C_{qr}+o(1).   \tag{3}
$$
In the first branch, a singleton charge covers $F_\ell$ up to $o(1)$ since $\log_P(N-\ell)=K-o(1)$, and rows with no large factor have $F_\ell<0$. In the second branch $w_K=0$ and rows with at most one large factor have $F_\ell\le o(1)$. If the single factor is missing from $U$ its signed charge covers the row in either case.

With two or more factors $X_\ell<K-1$ and $F_\ell\ge0$, so one missing endpoint suffices. If all are present, three factors give weight at least one, while four are impossible. For two factors the first branch follows from the definition of $c_K$. In the second branch the line $F(X)$ agrees with $1-aX$ at $X=1/2$ and its slope is at least $-a$. Thus $F(X)\le1-aX$ through $X=1/2$ and $F(X)\le m<1/3$ thereafter. This gives (3), including the uniform row error.

Use the full rough set in (3)–(4) of [signed pair deficits](chatgpt-2026-12-19-signed-pair-deficits.md). The proofs there work for every fixed $x$ with $d_2 x>2$, $d_1=(3-K)/6$, $d_2=1-K/2$. The upper sieve on the single larger factor uses $d_1\ge 1/6$. In the lower hybrid argument the four squared exponents there still have fixed negative margins below $d_2$ after trimming, because $K/2-1\le-\epsilon/2$, and the free length has positive exponent since $K-3/2\ge1/6$. All classes of rough indices have at most $x$ prime factors, so the small-part proof uses only finitely many product lengths. The small sieve cutoffs in the terminal and variance steps can depend on $x$. This explains why the transfer previously applied through $1.87$ extends to $2-\epsilon$ here.

Use the normalized upper and lower sieve functions $C,E$ and the ordinary rough mass $R(x)$ of that note. For **any** subset $Q$,
$$
 \sum_{q\in Q}\frac{Y_q^*-m-Z_q^*}{q}
 \le h(Q)\left(A_0\left(\frac{C(d_1 x)}{d_1}-R(x)\right)
         +\frac{A_1}{2}\left(R(x)-\frac{E(d_2 x)}{d_2}\right)\right)+o(1)
 <10^{-6}+o(1).                                                    \tag{4}
$$
Indeed no multiplicity tail is removed. Each gap is at most $2\rho(dx-1)/d$ at its own level $d$, by the monotonicities of $C(s)/s,E(s)/s$ and the [linear sieve gap](chatgpt-2026-12-19-marked-indices.md) §3. Here $\rho$ is the Dickman function. Both levels are at least $v/2$, so $dx-1\ge n$. We have $\rho(n)\le1/n!$ by iterating $n\rho(n)=\int_{n-1}^n\rho(v)\,dv$ and monotonicity. Thus the cost is at most $4(1+a/2)/(v\,n!)<10^{-6}$. This gives (4). All errors are additive, independent of the selected subset.

Let $S(K)$ be the H++ singles budget of [original kernel](chatgpt-2026-12-19-original-kernel.md), with profile $12/(5-K-2t)$. By averaging (3), paying directly for $Y_q^*\le\lambda$ and applying (4) once to the rest of the excluded moduli, we get
$$
     T_G/M\ge1-S(K)-10^{-6}-\lambda(\log2-h(G))-o(1).              \tag{5}
$$
Indeed the prime-row mean is $m+o(1)$ by the small-factor estimate, and in the second branch the singles integral vanishes. With only the composite selector use (4) once on its whole complement.

## 3. The comparison on arbitrary induced sets

Fix one of the two pairs $\kappa,l$. Put $k=5/3$, $b=1+1/a$ and write $J_c(K)$ for the original kernel integral. First, with $B(K)=S(K)+\kappa J_c(K)$, the derivative calculation of the original kernel note gives on $[k,1.75]$
$$
 \begin{aligned}
 B(K)&\le .70779636+\kappa\cdot .1281034 - D(K),\\
 D(K)&=4.1\left((b-k)^2-(b-K)_+^2\right)
                    -.00231\left(\min(K,1.70)-k\right).           \tag{6}
 \end{aligned}
$$
For $K\ge1.75$ the same bound with $D(1.75)$ holds by monotonicity. To verify the coefficient in (6), use the decomposition $B=a/2+\kappa V+I$ there. On the active interval $u>.9$, $K<1.75$, the H++ profile is at least $12/(5-k-1.8)$ and its $K$ derivative at most $12/(3-1.75)^2$. With $w_K<.11$ and $\log(2(K-u))<.41$, the derivative in $K$ of the numerator of the integrand of $I$ is less than $-8.2$. The endpoint term vanishes and $1/u\ge1$, so $I'(K)\le-8.2(b-K)_+$. Use $V'<.001$ through $1.70$ and $V'\le0$ afterwards, as proved there. The endpoint constants are the separate bounds for $S(k)$ and $J_c(k)$.

For $h=h(G)\le.49$, the proof of the small-set estimate in [internal cuts](chatgpt-2026-12-19-internal-cuts.md) §2 is valid for every $K\ge k$. It uses only the split at $K/2$, the kernel upper bound on the lower half and $aK/2>1.11$. Thus $J_G\le.183 h+o(1)$. Since $l+.183\kappa<\lambda$ and $S$ is nonincreasing, (5) gives a surplus above $.001$ in (1).

If $h>.49$, put $z=\log2-h$, so $-o(1)\le z<.204$. We claim
$$
 J_G\le J_c(K)-z\,j(K)+o(1),\qquad
 j(K)=
 \begin{cases}
 .19137-a\log2\,(K-1.68)_+,&K\le1.75,\\
 .128,&K>1.75 .
 \end{cases}                                                       \tag{7}
$$
For the first range use the actual lower enclosure $.19137$ in the large-set computation of internal cuts. On increasing $K$ above $1.68$, every existing entry of the feasible kernel loses at most $a(K-1.68)$ and new entries are nonnegative. In the proof using the missing measure, lower bound the full degree pointwise from its value at $k$, then subtract $z^2/2$ for the missing internal pairs. This gives precisely the first line. The limiting-measure argument of that proof treats arbitrary observed subsets, including a subsequence approaching the breakpoint from either side.

For $K\ge1.75$, both single weights vanish and every full degree is at least $.23$. Indeed put $y=K-u\ge.75$. For $y\ge1$ the floor gives $(\log2)/3$. Otherwise integrate $1-a(y-v)$ over $1/2\le v\le y$ against $dv/v$. This gives
$$
               (1-ay)\log(2y)+a(y-1/2) .
$$
Its derivative $1/y-a\log(2y)$ is positive on $[.75,1]$ since $a\log2<1$. At $y=.75$ use $(1-.75a)\log2+a/4>.23$. Therefore the missing contribution is at least $.23z-z^2/2\ge .128z$ in the limit. This proves (7).

Combining (5)–(7), the surplus is at least
$$
  1-.70779636-\kappa\cdot .1281034-10^{-6}-l\log 2
    +D(\min(K,1.75))-.204(\lambda-l-\kappa j(K))_+-o(1).
$$
The first line of constants exceeds $.00007$ in either case. Up to $1.68$ the positive-part deduction is zero and $D\ge0$. On $[1.68,1.70]$ and $[1.70,1.75]$ the last two nonconstant terms together are concave. The checker verifies nonnegativity at all three endpoints and also at the separate constant value of $j$ for the upper range. This proves (1).

## 4. From the aggregate excess to cuts at one height

Apply the splitting and deletion algorithm of internal cuts with the potential
$$
              \Phi(U)=T_U/M-lh(U)-\tau J_U .
$$
Initially it exceeds $.00006$ since $J_G<1/4$ for all large $P$. In a current set $U$, split any cut paying less than $\tau$ times its prediction, or remove a vertex violating the last line of (2). Discard sets of nonpositive potential. Each operation preserves or increases the sum of the potentials over all current sets. The process is finite. The survivors satisfy (2) and their total potential exceeds $.00006$.

For their union $V$ the subset version of the H++ estimate gives
$$
      \sum_H \Phi(H)\le T_V/M
            \le M^{-1}\sum_{q\in V}\#\{\ell:q\mid N-\ell\}
            \le 12 h(V)+o(1).
$$
Indeed a row contributes at most one unit of edge weight, and the absolute sieve level $(5-K-2t)/6\ge1/6$ is available over $1/2<t<1$. Use the same arbitrary-subset and terminal argument as in [unweighted prime pairs](chatgpt-2026-12-19-unweighted-prime-pairs.md) §2, at constant level approaching $1/6$ from below. This proves the total-mass claim. In each surviving set there is a positive edge. Its smaller endpoint $q\le P^{K/2}$ must have at least $lM/q$ distinct neighbors by (2) and uniqueness of the prime row on each edge. For $K\le1.68$ grouping whole components into boundedly many bins as in internal cuts §4 gives one component of mass above $l/7.535$.

All inequalities in (2) concern the original prime-index incidences. The new cutoff in (1) is used only to select vertices. No transfer of a prime distribution theorem to the multiset of the differences $N-bqr$ is assumed. The outstanding step is to rule out the cut configuration arithmetically.
