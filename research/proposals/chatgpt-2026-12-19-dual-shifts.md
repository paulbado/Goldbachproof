# Differencing the two frequencies before summing over determinants

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Checks** [Affine inequalities and shift identities](../../scripts/dual_shifts_20261219.py)
- **Task ID** Issue #1, Wall II
- **Status** Proposed distribution estimate. It does not give pointwise exclusion.
- **Inputs** [Semiprime indices](chatgpt-2026-12-19-semiprime-indices.md) §3 up to completion in the prime modulus, [stationary phase and periodization](chatgpt-2026-12-19-dispersion.md) §§1–2, Poisson summation, Weil–Estermann and the second derivative test.

## 1. A level for arbitrary squarefree coefficients

Let $N=P^K$ be even, $5/3\le K\le2$, and $Q=P^t$ with $K/2<t<1$. All estimates are uniform on compact subsets of these inequalities. Put
$$
 d_0=\frac{5-K-2t}{6},\quad \delta=\frac{2t-K}{18},\quad
 d_1=d_0+\delta=\frac{15-4K-4t}{18}.
$$
For every sufficiently small fixed $\eta>0$, some $c>0$ and arbitrary divisor-bounded coefficients $\beta_q$ on primes $Q<q\le 2Q$,
$$
 \boxed{
 \sum_{a\le P^{d_1-\eta}}\mu^2(a)
 \left|\sum_{Q<q\le2Q}\beta_q
  \left(\#\{i\le P:a\mid i,\ q\mid N-i\}-\frac P{aq}\right)\right|
      \ll P^{1-c}.}                                                \tag{1}
$$
Divisor-bounded weights in the outer sum are harmless. The proof permits the odd-index variant in the semiprime note with main term $P/(2aq)$ and odd $a$.

More generally, for $0\le s\le 1-t$ use a bilinear coefficient on $a=rb$ with
$$
 d=d_1+s/6,\qquad b\le P^{s'},\quad r\le P^{d-\eta-s'},
 \qquad s'=\max(0,s-\eta).
$$
Specifically the coefficient is $\alpha_r\gamma_b$ restricted to squarefree $rb$, and the factors are divisor-bounded. This estimate bounds the signed remainder summed with that coefficient. For $s>0$ assume all prime factors of $b$ are at most $P^{.1}$. At $s=1-t$ this gives the full level $(6-K-3t)/6+\delta$ for Iwaniec's bilinear sieve with sifted primes at most $P^{.1}$. At $s=0$ take $b=1$ and use an arbitrary phase on $r$ to get (1).

The gain in (1) uses cancellation **before** periodizing the equation for the determinant. Periodizing first enlarges a box of $H^2$ frequency pairs to a range of length $HR$, costly when $H\ll R$.

## 2. Completion

Use the proof of §3 of the semiprime note with $S$ denoting the local size of $b$ and $R$ that of $r$. In the unrestricted case use $n=N$ and no parity sign. In the odd case use $n=N/2$ and the parity sign. First use a smooth weight with support of length $O(1)$ in $i/P$. Smooth approximation of the sharp endpoints with scaled derivatives $O_j(P^{j\xi})$ is permissible for sufficiently small $\xi$ after all other parameters, [as in the marked calculation](chatgpt-2026-12-19-marked-indices.md) §3. Allow a loss $P^{O(\xi)+o(1)}$ throughout.

Poisson summation and Cauchy in $(q,b)$ give the same diagonal bound $O(P^{O(\xi)+o(1)}\sqrt{PQS})$ as there, where $H=P^{O(\xi)}RSQ/P$ is the Fourier cutoff. Ignore blocks with $H<1$. For fixed $r_1=gu$, $r_2=gv$ with $(u,v)=1$, write
$$
   m=guvb,\qquad k=h_1v-h_2u,\qquad T_0=HR.
$$
The squarefree restrictions on $r_i b$ imply that $g,u,v,b$ are pairwise coprime. The off-diagonal term after Cauchy is summed over $O(R^2S)$ triples $(r_1,r_2,b)$ with prefactor $P^2/(R^2 S Q)$ in the square. For each triple one must bound the signed sum on $h_1,h_2$ with $k\ne0$ of
$$
 C(k)=\sum_{(q,m)=1} w(q/Q)e(nk\bar m/q)
$$
times separated smooth factors in $h_i/H$ and possibly parity signs. The sum defining $C(k)$ is over integers. The separated factors may be taken to be fixed smooth cutoffs times linear twists. Polynomial losses in the twist frequencies are absorbed by integrating with sufficiently many derivatives in Fourier inversion. The determinant is supported on $|k|\ll T_0/g$. The pointwise bound $C(k)\ll P^{o(1)}\sqrt{n|k|/Q}$ from the semiprime note allows inclusion of pairs with a zero frequency at cost $O(P^{o(1)}H\sqrt{nT_0/Q})$. The completion condition $n/(mQ)\gg P^c$ holds since
$$
 K-t-2d+s\ge (13K-5t-15)/9\ge 5/27
$$
at the global exponents before losses. The expression $2\log_P R+\log_P S$ is increasing in both local lengths.

Use a smooth dyadic partition $k\asymp T$ for $k>0$, with the other sign obtained by conjugation. Writing $Y=nT/(mQ)$ and $J=nT/Q^2$, the completion in §1 of the dispersion note gives
$$
 C(k)=\frac{Q}{\sqrt{mY}}\sum_{j\asymp J}
  f_j(k)W_j(k/T)e(F(k))+O(P^{-100}),\qquad
 F(k)=2\sqrt{njk}/m .
$$
Here $W_j$ has uniformly bounded first derivative and value, and the normalized Kloosterman sum $f_j$ splits into factors periodic modulo any two coprime factors of $m$. Their suprema have product $\ll P^{o(1)}(j,m)^{1/2}$. After normalizing them to at most one, summing the removed bounds and the prefactor over $j$ costs $\ll P^{o(1)}\sqrt{nT/Q}$. If this sum is nonempty, $J\gg1$. The formula follows by the same change of variable in the stationary phase integral as in the dispersion note. We include the dyadic cutoff in $W_j$.

## 3. Two shifts in the original box

For a factorization $b=b_1 b_2$ to be chosen later, take periods $gu b_1$ and $v b_2$. The corresponding factors are denoted by $\alpha(k)$ and $\lambda(k)$, each bounded by one. Write $Z$ for the sum in $h_1,h_2$ with these factors, the smooth factors, $W_j(k/T)$ and the phase $e(F(k))$. Choose shift limits $1\le A\le H/(g b_1)$, $1\le B\le H/b_2$, up to integer rounding. Then
$$
 \frac{|Z|}{H^2}\ll A^{-1/2}+B^{-1/4}+
  \left(\frac1{AB H^2}\sum_{1\le a\le A,\ 1\le l\le B}
                                      |Z_{a,l}|\right)^{1/4}.       \tag{2}
$$
For precision, take $f$ to be the summand without $\alpha$. With $\sigma=(0,g b_1)$ the exact translated expression for $Z$ is
$$
 \sum_{\mathbf h\in\mathbb Z^2}\alpha(k(\mathbf h))
                 A^{-1}\sum_{a=1}^A f(\mathbf h+a\sigma).
$$
The union of shifted supports has $O(H^2)$ pairs. Cauchy and expansion give
$$
 |Z|^2\ll H^4/A+\frac{H^2}A\sum_{1\le a<A}
  \left|\sum_{\mathbf h} f(\mathbf h+a\sigma)\overline{f(\mathbf h)}\right|.
$$
In particular each correlation is kept signed across the entire box before taking its absolute value. At fixed $a$ the product of the two $\lambda$ factors is invariant under translation by $(b_2,0)$. Repeat this step with that shift and length $B$, then use Cauchy on the average over $a$. This gives (2), including both diagonals. The sum $Z_{a,l}$ has no periodic factors. Its phase is
$$
          G(k)=\Delta_{-ag u b_1}\Delta_{l v b_2}F(k).
$$
The amplitude is a product of four translates of $W_j$ in the scaled determinant and separated translated smooth factors in each $h_i/H$. Parity and linear twists disappear after the two differences. On the common support all four arguments of $F$ are comparable to $T$ and so are the interpolating arguments between them. Integrating $F^{(4)}$ of fixed sign twice gives
$$
          |G''(k)|\asymp W/T^2,\qquad W=\frac{nal}{QT},             \tag{3}
$$
since the magnitudes of the shifts multiply to $al m$.

Only now periodize over the solutions of $h_1v-h_2u=k$. Writing $h_1=u(d+y)$, $h_2=v(d+y)-k/u$ with $y=\{\bar v k/u\}$ (zero if $u=1$), their separated weight sum is a sum over integers $f$ of
$$
 e(f\bar v k/u)\Phi_f(k/(Hu)),\qquad
 \Phi_f(x)=\frac Hu\int c_1(z)c_2(vz/u-x)e(-fHz/u)\,dz .
$$
The $c_i$ are uniformly smooth with fixed compact support. Differentiating in $x$ at most once and integrating by parts twice gives total $C^1$ norm $O(1+H/u)$ summed over $f$. As $T\ll Hu$, the total variation in $k$ of this amplitude times the four translated factors of $W_j$ has the same bound. The linear twists do not affect (3). Partial summation and the second derivative test therefore give
$$
           |Z_{a,l}|\ll (1+H/u)(\sqrt W+T/\sqrt W).
$$
At the limiting exponents $H/R\ll1$, and throughout $1+H/u\ll P^{O(\xi)}g$. Averaging in (2) uses $\sum_{a\le A}a^{-1/2}\ll\sqrt A$ and the analogous estimate for $l$.

## 4. Uniform choices of shifts

Put $x=3\delta$, $A_0=P^{2x}$, $B_0=P^{4x}$. Use $A=\min(A_0,H/(gb_1))$ and $B=\min(B_0,H/b_2)$ with integer parts. If one of the available lengths is less than one use the trivial estimate. For fixed global upper bounds $b_i\le S_i$ set
$$
             E=A_0^{-1}+S_1/H,\qquad D=B_0^{-1}+S_2/H .
$$
Then $1/A\ll gE$, $1/B\ll D$ in the nontrivial case. Summing over $j$ and $T$ in §2 and including the error for zero frequencies yields an upper bound for the signed off-diagonal sum per triple of
$$
 P^{O(\xi)+o(1)} g^{1/2} H^2\sqrt{nT_0/Q}
 \left[
 H^{-1}+E^{1/2}+D^{1/4}
 +\left(\frac{nA_0 B_0}{Q T_0 H^4}\right)^{1/8}
 +\left(\frac{Q T_0^3 E D}{n H^4}\right)^{1/8}
 \right].                                                       \tag{4}
$$
Indeed the products of $T^{1/2}$ with the two derivative terms are increasing in $T$, so it suffices to take $T=T_0$. The losses from $g^{1/4}$ in periodization and $g^{1/8}$ from the available shifts are both absorbed by the indicated $g^{1/2}$. The same bound applies when a shift is unavailable by using the terms involving $E$ or $D$ alone. Since $\sum_{r_1,r_2\asymp R}(r_1,r_2)^{1/2}\ll R^2$, this factor incurs no further loss.

To choose $S_i$, first use the limiting exponents
$$
 h=d+t-1,\qquad r=d-s,\qquad \tau=h+r .
$$
We require $S_1\le P^{h-2x}$ and $S_2\le P^{h-4x}$. Both exponents are positive since $h-4x=(8K-10t-3+3s)/18\ge1/54$. Also
$$
              2h-6x-s=(10K-8t-6-12s)/18\ge1/9.
$$
Thus any $b\le P^s$ composed of primes at most $P^{.1}$ can be split into two such factors, by multiplying primes into the first factor until the remaining product fits in the second. If $b=1$ the assertion is automatic. This split is performed separately for every expanded term after the outer Cauchy step, without imposing any factorization on its coefficients.

After summing (4) and dividing the Cauchy square by $P^2$ the prefactor is $H^2\sqrt{nT_0/Q}/Q$ up to the allowed losses. Each term of the product of this prefactor and the bracket in (4) is increasing in $R,S$ with $H$ proportional to $RS$, so use the global lengths. At the limiting exponents the prefactor has exponent $3d+t+(K-5)/2-s/2=x$. The first three terms in brackets are $O(P^{-x})$. For the last two, the required inequalities are
$$
          4h+\tau+t-K\ge14x,\qquad K-t-\tau-2(r-h)\ge 2x .
$$
The first is equality since $4h+\tau+t-K=4t-2K+6\delta$. The second has slack $(16K-2t-24)/9+8s/3\ge2/27$.

Finally decrease $d$ by $\eta$ and replace $s$ by $s'$. The global $h$ drops by $\eta$, and $r$ drops by a number between zero and $\eta$. The prefactor exponent drops by at least $5\eta/2$. With unchanged $S_i$, the exponents of $E$ and $D$ increase by at most $\eta$. The exponent of each bracket term increases by at most $\eta$. This leaves a power saving in the square for $\xi$ sufficiently small, and the diagonal also saves since $t+s'\le1-\min(1-t,\eta)$. This proves the claimed levels.

## 5. Use with the marked indices

In the [mark identity](chatgpt-2026-12-19-marked-indices.md) §3 both the initial sieve and the lower sieve on $i/p$ use only squarefree divisors. In the latter sieve the divisor used on $i$ is $pe$ with every prime factor of $e$ below $p$, hence squarefree again. Thus (1) applies without the bilinear splitting, increasing the available $d$ from $d_0$ to $d_1$ on every compact interval of $K/2<t<1$. One can retain the original marks and increase just the level in the sieve gaps, or change $d$ consistently throughout the construction, with the numerical integrals then recomputed.

## 6. General divisors for the absolute estimate

One can delete $\mu^2(a)$ in (1). With $b=1$, allow arbitrary $r_1=gu,r_2=gv$. The completion still has $m=guv$. Write $g=g_1g_2$ where $g_2$ is the full part of $g$ supported on primes dividing $v$. The coprime periods are $g_1u$ and $g_2v$, since $(u,v)=1$. Use the shifts $(0,g_1)$ and $(g_2,0)$ in §3. The two determinant shifts still have product of absolute value $al m$. Set the caps on $A,B$ to $H/g_1,H/g_2$. The two inverse lengths are now $O(g_1 E)$ and $O(g_2 D)$. The factors lost in periodization and in the product of the inverse lengths are at most $g^{1/4}(g_1g_2)^{1/8}\le g^{1/2}$, as required in (4). The zero determinant argument and the gcd average are unchanged. This extension only concerns the absolute estimate.
