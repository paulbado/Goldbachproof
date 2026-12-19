# A hybrid large-value estimate for the lower pair triangle

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 3556311e089b91513e8c5d230e10130ec04ec310 on the review branch
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Analytic proposal for independent review. No pointwise exclusion is claimed.
- **Inputs** [Pair values](chatgpt-2026-12-19-pair-values.md) §§1–3, [Chen, Gupta and Li, Theorem 1.1, arXiv:2507.08296v2](https://arxiv.org/pdf/2507.08296#page=1).
- **Checks** [Exact exponent comparisons](../../scripts/hybrid_values_20261219.py).

## 1. Result

Let $N=P^K$ be even, $5/3\le K<35/19$. Keep the notation and both arbitrary prime coefficient sequences of [pair values](chatgpt-2026-12-19-pair-values.md) §1 on
$$
        1/2\le u\le v\le K-1,\qquad w=K-u-v.
$$
The distribution estimate (1) there holds with power saving at every level below
$$
                    \boxed{\lambda=1-19K/35.}                       \tag{1}
$$
As usual use fixed positive slack. No zero-free hypothesis is assumed. The limiting levels at $5/3$ and $1.68$ are $2/21$ and $.088$, respectively. The upper sieve multiplier at $5/3$ is now $21$ on the entire lower triangle. This is still substantially larger than $2.27$. The partner-set conclusions of §§6–7 of pair values apply at (1) because the coefficients are separately arbitrary and the error retains a power saving.

For comparison, the time exponent $16/35$ also occurs in [Matomäki, Pandey, Pliego, Teräväinen and Wang, Lemma 4.1](https://arxiv.org/pdf/2610.09567#page=14), where the character on the special polynomial has polylogarithmic modulus. Here the conductor varies over powers of $P$ and the proof uses the character estimate of Chen, Gupta and Li.

## 2. Cofactor cancellation and large values

Use $T=K-1$, $H=P^s$ the conductor scale, $V=T+2s$, and put $D=T+s$. In particular $D\le16K/35$ and $s\le T/5$. On each block take the polynomials $F_u,F_v,G$, normalized and with the continuous principal term subtracted as in §2 of pair values. We need a power saving in
$$
                        P^{-s}\int_* |F_u F_v G| ,
$$
with $|t|\le P^{T+\xi}$ for sufficiently small $\xi>0$. The range $|t|\le P^{.01}$ contributes at most $P^{2s+.02-w+o(1)}$, saving a power by $w\ge2-K$.

In the other range the continuous principal term is negligible. Here the bound $G\ll P^{-c_0}$ for some absolute $c_0>0$ holds at **every** conductor considered. Indeed use the same proof as for (3) of pair values, removing divisors $l>P^{.005}$ trivially and then splitting into residue classes modulo the conductor $h\asymp H$. The remaining length is
$$
                 Z=P^w/(lh)\gg P^{w-s-.005},\qquad
                 w-s\ge1-16K/35\ge 3/19 .
$$
Thus $Z\ge P^{.15}$ for large $P$. Take $\xi$ small so that $|t|\le P^{.85}$. The sixth derivative estimate there, with the same three terms $(|t|Z^{-6})^{1/30}$, $Z^{-1/30}$ and $|t|^{-1/90}$, still gives a power saving. The cost of summing the residue classes is already accounted for by $hZ=P^w/l$.

Write $P^{-a_u},P^{-a_v},P^{-c}$ for the dyadic sizes of these three polynomials on a block of measure $P^{V-x}$ as in §3 of pair values. Throughout we allow $O(\xi)+o(1)$ errors in exponents, which can be made arbitrarily small compared to the level slack and the preceding fixed saving. Blocks of measure at most one are negligible by the cofactor saving. For a polynomial with length exponent $z$ and value exponent $a_z$ set
$$
              J_z=a_z-(z-x)/2,\qquad \mathcal L=w/2-c.
$$
Use this notation for each prime polynomial and, when indicated, for the cofactor square $z=2w$, $a_z=2c$. Equal lengths do not identify different polynomials. The exponent of the normalized integral on this block is
$$
              s+K/2-1+\mathcal L-J_u-J_v .                         \tag{2}
$$
From the hybrid mean square and Huxley estimates in (4)–(6) of pair values, $J_u,J_v\ge0$, $\mathcal L\le x/4$, and for $z\le V$
$$
       J_z\ge\min\left((V-z)/2,\ (2x-z)_+/6\right).                 \tag{3}
$$

For $17D/25\le z\le T$ we use in addition
$$
 J_z\ge \frac14\min\left(2(D-z),\ (x-\theta_z)_+\right),\qquad
           \theta_z=\max(z-D/2,2z/5).                              \tag{4}
$$
Indeed apply Chen–Gupta–Li separately for each conductor, **jointly over its primitive characters**, then sum over $O(H)$ conductors. At a fixed conductor the coefficients are independent of the character, as the extra coprimality conditions belong to the fixed complementary factor and $N$. The squared cofactor polynomial has divisor-bounded coefficients by convolution. Normalize coefficients to modulus at most one at cost $P^{o(1)}$, and split a fixed-factor support interval into finitely many dyadic intervals. If the full polynomial is large, one of the pieces is large with a constant loss. Well-spaced selections for each character bound the measure as in §3 of pair values. The lower length condition holds with fixed slack since $17/25>2/3$.

The all-moduli bound in Theorem 1.1, at unnormalized threshold $P^{z-a_z}$, gives
$$
 V-x\le s+\max\left(2a_z,\ D/2-z+4a_z,\ 4s/3+T-2z+4a_z,\
                              D-8z/5+4a_z\right).
$$
If $a_z\ge z/2$, (4) holds trivially. Otherwise subtract $V$, insert $a_z=(z-x)/2+J_z$ and use $J_z\ge0$. This gives (4) since $s/3\le2z/5$. In particular this bound does not treat $H^2P^T$ as a single character conductor.

## 3. Maximization

Set $z_0=2K/5$, $\theta_0=z_0-D/2\ge6K/35>2z_0/5$. We prove that unless the block already saves a power, the correction in (2) is at most $\theta_0/4$.

If $u<17D/25$, apply (3). For $x\ge3V/2-u$ the first entry is attained for both prime polynomials, in the sense that both $J_z$ are at least $(V-z)/2$. The block exponent is at most $-s-c$, strictly negative by the cofactor estimate. Otherwise
$$
      \mathcal L-J_u-J_v\le x/4-(2x-u)_+/6\le u/8<\theta_0/4 .
$$

Now let $u\ge17D/25$. In (4) the cap is reached when $x\ge\theta_u+2(D-u)$. Since $\theta_z+2(D-z)$ decreases with $z$, both prime estimates then give $a_z\ge(D-x)/2$. The normalized exponent is at most $-c$, again strictly negative. Below this cap, if $u\le z_0$ we have
$$
         \mathcal L-J_u-J_v\le x/4-(x-\theta_u)_+/4
                 \le\theta_u/4\le\theta_0/4 .
$$

It remains to consider $u>z_0$ below the cap. Now $\theta_u=u-D/2$ and $z=2w\le2K-4u<z_0\le T$. For the cofactor square one has the identity $\mathcal L=x/4-J_z/2$. Put $y=\min(x,\theta_u)$. All lower bounds for $J_z$ in (3) and (4) are nondecreasing in $x$, so the correction is at most $y/4$ minus half the applicable lower bound evaluated at $y$.

If $z\ge17D/25$, the cap in (4) does not interfere at $y$, since $z\le u$ and $y\le\theta_u$. Consequently
$$
  \mathcal L-J_u-J_v\le y/4-(y-\theta_z)_+/8
                   \le(\theta_u+\theta_z)/8\le\theta_0/4 .
$$
For the last inequality use $z\le2K-4u$. Both $u-D/2+2K-4u-D/2$ and $u-D/2+2(2K-4u)/5$ decrease with $u$ and are at most $2\theta_0$ at $u=z_0$.

Finally, if $z<17D/25$, then $3V/2-z>T/2\ge y$, and (3) yields
$$
 \mathcal L-J_u-J_v\le y/4-(2y-z)_+/12
                     \le (\theta_u+z)/12 .
$$
As $u\le K/2-z/4$, we have $\theta_u+z\le K/2+D/100<3\theta_0$. This settles every case.

Substitution in (2) now gives the upper exponent
$$
        s+K/2-1+\theta_0/4
            =\frac78\left(s-1+\frac{19K}{35}\right)<0
$$
with the required fixed margin. This proves (1) by the character and Mellin reduction in pair values.

## 4. Effect on the deficit core

For $5/3\le K\le1.68$, the quadratic coefficient in §3 of [the partner condition](chatgpt-2026-12-19-deficit-core.md) can be replaced by
$$
       \max(.57264/.088,\ 1/.16)<6.508.
$$
Thus in the first line of its (1) one may replace $h_0=.111$ by $.122$, and in the second replace $h_0=.056$ by $.065$. Use unchanged lower excesses $.05567,.00022$, respectively, and convexity. These are still necessary conditions, and do not exclude a high-degree set.
