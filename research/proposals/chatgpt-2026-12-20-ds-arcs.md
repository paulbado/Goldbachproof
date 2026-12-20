# A pointwise estimate by averaging the squared reciprocal sums over numerators

**Wall II · 20 December 2026 · proposed proof for review**

[Individual dilations](chatgpt-2026-12-20-ds-heights.md) · [Frequency intervals and short steps](chatgpt-2026-12-20-ds-short.md)

Write $e(t)=\exp(2\pi\mathrm i t)$, $I$ for the odd primes through $P$, $L=\log P$ and $S(\alpha)=\sum_{\ell\in I}e(-\ell\alpha)$. Take
$$
     \kappa=.082,\qquad R=P^\kappa,\qquad
     \mathfrak M=\{\alpha:\|d\alpha\|\le R/P
                         \text{ for some integer }1\le d\le R\}.
$$
For every interval $\mathcal Q\subset(\sqrt P,P]$, real $\xi$ and integer $P^{5/3}/2\le y\le2P^2$, we obtain uniformly
$$
 \left|\sum_{q\in\mathcal Q,\ q\ {\rm prime}}
    \frac{\log q}{Pq}e(\xi q)
    \sum_{\substack{1\le v<q\\v/q\in\mathfrak M}}
          S(v/q)e(yv/q)\right|
                  \ll P^{-.0005+o(1)}.                         \tag{1}
$$
One may instead use the smooth weight $\Omega$ of [the local note](chatgpt-2026-12-20-b-local.md) at this $R$. Outside the sharp arcs, the [Vaughan estimate](https://encyclopediaofmath.org/wiki/Vaughan_identity) and Dirichlet approximation as in §1 of that note give $|S(\alpha)|\ll P^{.959+o(1)}$.

## 1. The reciprocal sums

On a doubling block $Q<q\le2Q$ clipped to $\mathcal Q$, for frequencies on the specified arcs use the unique representation
$$
 v/q=a/d+u/(dq),\qquad
 0\le a\le d,\quad(a,d)=1,\quad d\le R,\quad
 aq+u\equiv0\bmod d,\quad 0<|u|\le4QR/P .
$$
Indeed the centers are separated by $\ge R^{-2}$ while the displacements are $\le2R/P$. The prime denominator $q>d$ precludes $u=0$. For a fixed sign of $u$ there is just one endpoint center, $0/1$ if positive or $1/1$ if negative. For interior centers the condition $0<v<q$ is automatic. Fix such a sign and a block $U_0\le |u|<2U_0$. Put
$$
 Q=P^\nu,\quad U_0=P^\sigma,\quad d=P^\mu,\quad
 0\le\mu\le\kappa,\quad
 0\le\sigma\le\nu-1+\kappa+o(1)\le\kappa+o(1).
$$
Use $W=\mathbf1_{[-1,1]}$ or the local note's smooth bump. For every integer $|\ell|\le2P$ define
$$
 V_{a,d}(\ell)=\sum_{u}\sum_{\substack{q\sim Q,\ q\ {\rm prime}\\aq+u\equiv0\bmod d}}
 \frac{\log q}{q}e\left(\xi q+\frac{(y-\ell)u}{dq}\right)
 W\left(\frac{Pu}{Rq}\right).
$$
We prove
$$
          \sum_{a\bmod d}^{*}|V_{a,d}(\ell)|^2
                 \ll d^{-1}P^{-.001+o(1)}.                        \tag{2}
$$
Here the star denotes units, using the endpoint convention for $d=1$. Put $Z=(y-\ell)/d$ and $F=|Z|U_0/Q$, so
$$
           P^{5/3-\nu+\sigma-\mu}\ll F\ll P^{2-\nu+\sigma-\mu}.
$$

We can insert the condition $(q,d)=1$ before passing from primes to the von Mangoldt function. Higher prime powers cost $O(U_0 Q^{-1/2}L^2)$ per center, negligible even after multiplication by $d$. With $U=P^{.166}$ use Vaughan's identity
$$
 \Lambda=\Lambda_{\le U}+\mu_{\le U}*\log
          -\mu_{\le U}*\Lambda_{\le U}*1
          +(\mu_{>U}*1)*\Lambda_{>U}.
$$
The first term is absent. The next two terms have a short factor $m\le U^2$. At fixed $m,u$ the long factor $n\asymp Q/m$ lies in one progression modulo $d$ because $m$ is coprime to $d$. The second derivative in progression coordinates of $Zu/(mn)+\xi mn$ has size $\asymp F/(Q/(md))^2$. The second derivative estimate on partial intervals and partial summation for the weights bound these type I terms for each $a$ by
$$
        P^{o(1)}\,\frac{U_0}{d}
             \left(\frac{dU^2\sqrt F}Q+\frac1{\sqrt F}\right)
                  \ll d^{-1}P^{-.004+o(1)} .
$$
Indeed the first exponent after multiplying by $d$ is at most $1+.332+\mu/2+3\sigma/2-3\nu/2\le-.168+2\kappa+o(1)$. The second is at most $\kappa-1/3+o(1)$. This suffices for (2).

## 2. A determinant divisible by the denominator

In the last convolution take doubling blocks $m\asymp M,n\asymp B$ with $M\ge B\gg U$ after interchange, $MB\asymp Q$ and coefficients $a_m,b_n\ll P^{o(1)}$. Put
$$
     D=P^{\sigma+\mu+.001},\qquad 1<D<B ,
$$
where the last inequality holds since $2\kappa+.001=.165<.166$. Before the division by $Q$ each resulting piece is
$$
 \mathcal T_a=\sum_m a_m
      \sum_{\substack{n,u\\amn+u\equiv0\bmod d\\(mnu,d)=1}}
        b_n w_{n,u}(m)e\left(\frac{Zu}{mn}+\xi mn\right).
$$
The weight $w_{n,u}(m)$ includes $Q/(mn)$, the interval restriction on $mn$ and $W(Pu/(Rmn))$. Its supremum and total variation in $m$ are bounded, also for products of two weights. Coprimality with $d$ is kept separate.

Partition $(n,u)$ according to $n/u$ in intervals of length $D/U_0$. There are $O(B/D)$ bins. Apply Cauchy in the joint variable $(m,\text{bin})$ for each $a$, then **sum over $a$ before taking absolute values in the correlations**. For units $m,n,u,n',u'$ there is exactly one such $a$ if
$$
                    k=un'-u'n\equiv0\bmod d
$$
and none otherwise. In particular $m$ is now unrestricted apart from $(m,d)=1$. Also $|k|\ll DU_0$ inside a bin. We have
$$
 \frac{\sum_a^*|\mathcal T_a|^2}{(MBU_0)^2}
 \ll\frac{P^{o(1)}}{BDU_0^2}
 \sum_{\substack{(n,u),(n',u')\ {\rm in\ same\ bin}\\d\mid k}}
 \frac1M\left|\sum_{m,\,(m,d)=1}w_{n,u}(m)\overline{w_{n',u'}(m)}
             e\left(\frac{Zk}{mnn'}+\xi m(n-n')\right)\right|.
$$
The outer coprimality restrictions may be dropped at this point. For fixed $k$ there are $O(BU_0 L)$ pairs. Indeed fixing $u,u'$ leaves at most $O(1+B\gcd(u,u')/U_0)$ possibilities by the spacing along the integer line. Sum over both using $U_0\ll B$ and
$$
     \sum_{|u|,|u'|\asymp U_0}\gcd(u,u')
                   \ll\sum_{j\le2U_0}j(U_0/j)^2\ll U_0^2 L.
$$

For $k=0$ the normalized inner sum costs $O(1)$. For $k\ne0$ set $G=F|k|/(BU_0)$. Remove $(m,d)=1$ by Möbius inversion over $f\mid d$. Along the multiples of $f$ the phase has second derivative of magnitude $\asymp G/(M/f)^2$. The second derivative estimate and partial summation therefore cost $O(\sqrt G+M/(f\sqrt G))$ before normalization. The total normalized bound is $P^{o(1)}(\sqrt G/M+1/\sqrt G)$. Summing over nonzero **multiples of $d$** up to $O(DU_0)$, using $\sum_{1\le j\le H}j^{-1/2}\ll\sqrt H$ and $B\ll\sqrt Q$, gives
$$
       \frac{\sum_a^*|\mathcal T_a|^2}{Q^2}
       \ll \frac{P^{o(1)}U_0^2}{d}
          \left(\frac d{DU_0}
               +\frac{\sqrt{FD}}{Q^{3/4}}
               +\frac{Q^{1/4}}{\sqrt{FD}}\right).
$$
After multiplying by $d$ the exponents of the three contributions are bounded respectively by
$$
  -.001,\qquad
  1+3\sigma+.0005-5\nu/4\le -.25+3\kappa+.0005+o(1),
  \qquad
  \sigma+3\nu/4-5/6-.0005\le \kappa-1/12-.0005+o(1).
$$
All are at most $-.001+o(1)$. This proves (2) after summing logarithmically many blocks.

## 3. Passing from (2) to a single height

In this section first fix the block $Q,U_0$ and the sign of $u$. Choose a smooth function $\psi$ supported on $[-2,2]$ and equal to one on $[0,1]$. For each center define on integer $\ell$
$$
              v_{a,d}(\ell)=\psi(\ell/P)e(-a\ell/d)V_{a,d}(\ell).
$$
The squared norm of $\sum_{a,d}e(ya/d)v_{a,d}$ is $O(P^{1-.001+o(1)})$. The diagonal is bounded by (2) summed over $d$ and $\ell$. To handle different centers, expand their reciprocal sums. Individual frequencies in $\ell$ are separated across centers by $\gg R^{-2}$ modulo one. Poisson summation against $|\psi(\ell/P)|^2$ gives $O_A(P^{-A})$ for each cross term for every $A>0$. The total absolute coefficients are polynomially bounded. Cauchy with the indicator of $I$ and division by $P$ now prove (1) for the fixed blocks. Only logarithmically many blocks remain. In particular no averaging in $y$ is needed.

## 4. The diagonal at the larger cutoff

Use the sharp arcs in this section and put
$$
 Y_q(y)=\frac{\log q}{Pq}\sum_{1\le v<q,\ v/q\in\mathfrak M}
                              S(v/q)e(yv/q).
$$
We claim uniformly at the same heights
$$
                 \sum_{\sqrt P<q\le P,\ q\ {\rm prime}}|Y_q(y)|^2
                                      \ll P^{-1+o(1)} .             \tag{3}
$$
In each block $Q<q\le2Q$ bound the squared prefactor by $L^2/(P^2Q^2)$. Then extend the nonnegative sum of squares to all integers $q$ in the block. Use the representation of §1 with pairs $d,u$ such that $1\le d\le R$, $0<|u|\le qR/P$, $(u,d)=(q,d)=1$, and $a\equiv-u\bar q\bmod d$. It agrees with the original on primes. Write $T=2QR/P\ge1$.

After expansion the diagonal in $d,u$ costs $O(Q^2 P L)$ before the prefactor. In fact for fixed $u$ the points $a/d+u/(dq)$ as $d,q$ vary are separated by $\gg |u|/Q^2$. Distinct centers have much larger separation. At the same center the admissible $q$ lie in one progression modulo $d$ so their displacements differ by at least $|u|/(4Q^2)$. The additive large sieve now gives $\ll(P+Q^2/|u|)|I|$ at fixed $u$. Sum over $1\le|u|\le T$.

For distinct pairs write $\Delta=|u/d-u'/d'|\ge R^{-2}$. Expand the product of prime sums in $\ell,\ell'\in I$. Along each allowed class of $q$ modulo $b=[d,d']$ the phase is constant plus $Z/q$, where
$$
   Z=y(u/d-u'/d')-\ell u/d+\ell' u'/d'.
$$
Here $|Z|\asymp y\Delta$ since $y/R^2\gg P R$ with a power saving. The conditions on $u,u'$ clip the interval. The second derivative estimate in progression coordinates, summed over classes, costs
$$
          O\left(R^2\sqrt{y\Delta/Q}+Q\sqrt{Q/(y\Delta)}\right).
$$
For the sum over the two pairs use
$$
      \sum\sqrt\Delta\ll R^{3/2}T^{5/2},
      \qquad \sum\Delta^{-1/2}\ll R^{5/2}T^{3/2}.
$$
The first follows by summing $\sqrt{|u|/d}+\sqrt{|u'|/d'}$. For the second, the $O(RT)$ reduced ratios are $R^{-2}$ separated. At a fixed ratio the inverse square roots of the distances to the others sum to $O(R\sqrt{RT})$. Thus the total off-diagonal before the prefactor, divided by $P Q^2$ and using $|I|\le P$, is
$$
   \ll \frac{P}{Q^2}
       \left(R^2\frac P{\sqrt Q} R^{3/2}T^{5/2}
          +\frac{Q^{3/2}}{P^{5/6}}R^{5/2}T^{3/2}\right)
   \ll R^6/P^{1/2}+R^4/P^{1/3}=o(1).
$$
Restoring the prefactor and summing blocks proves (3).

## 5. The prescribed dilated test

Use $E,t(N),R'_N,H_N^*$ and the pair restrictions of the [dilated test](chatgpt-2026-12-20-b-dilated.md). Keep only frequencies outside $\mathfrak M$ in both slots, giving $\mathcal D_{s,\mathrm{min}}$. Define
$$
 C_{\rm min}=\sum_{N\in E}\left|\sum_{q\in R'_N}(x_q(N)-Y_q(N))\right|^2.
$$
For each prescribed crossing, (1) with $\xi=0$ bounds the major contribution over $t(N)<q\le P$ by $P^{-.0005+o(1)}$. The list $R'_N$ omits at most $O(1+t(N)^2L^2/P)$ columns in that range by the crossing estimate, since each nonzero difference loses at most three primes exceeding $\sqrt P$. Their cost by (3) and Cauchy is $\ll P^{-.004+o(1)}$. Consequently a single failure still gives $C_{\rm min}\ge4/9-o(1)$, using the prescribed-height argument at that height only.

Moreover $\mathbb E_s|\mathcal D_{s,\mathrm{min}}-C_{\rm min}|\ll L^{-6}$ with exactly the same set of steps. The central equal-modulus diagonal is negligible by the original estimate and (3) summed over $|E|\ll P^{.992}L^2$. The step-averaged large sieve for nonzero shifts and the absolute bounds on removed pairs for distinct moduli hold unchanged on the smaller frequency set. For columns with $q\mid a$ at a nonzero shift index $a$, use $|Y_q(N)|\ll L R^2/q\ll L R^3/P\ll L/\sqrt P$, by counting the pairs $d,u$ and using $q\ge P/R$ when the column contributes. The total frozen contribution of such columns is thus $\ll\log(2|a|)/\sqrt P$ as required. No constant upper bound for the surviving signed sum is proved.

In fact the comparison applies with absolute values **inside** the sum over heights, as in §1 of the individual dilation note. Since the omitted major contribution at every crossing is $O(P^{-.0005+o(1)})$ and $T_N=O(1)$ uniformly, the two comparisons imply
$$
 \max_{N\in E}|D_{s,N}-D_{s,N,\mathrm{min}}|
           \ll L^{-3}+P^{-.0005+o(1)}
$$
outside a proportion $O(L^{-3})$ of the steps. Here $D_{s,N,\mathrm{min}}$ is the contribution of this height in the restricted test. This transfers the normalized **maximum** criterion even when the height is chosen after seeing the step. It does not imply an $o(1)$ bound for the difference of the two total sums.
