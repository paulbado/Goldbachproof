# One matching simultaneously filling many cofactor and shift pairs

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposed necessary conditions for independent review. Pointwise exclusion remains open.
- **Inputs** [Short gaps](chatgpt-2026-12-19-short-gaps.md), [small cofactors](chatgpt-2026-12-19-cofactor-cdf.md), [fixed cofactor sieve](chatgpt-2026-12-19-shift-anticoncentration.md) §2.
- **Checks** [Rational inequalities](../../scripts/shift_anticoncentration_20261219.py)

Assume restricted support at $P^{5/3}\le N\le P^2$ as in the short-gaps note. Use its notation $L=\log P$, $M=P/L$, $\rho=\varphi(N)/N$, and $C$ for the subfamily of deficient rows. Write $Z=\rho L^2$ and $\mathcal B=\{qr:\sqrt P<q<r\le P,\ q,r\text{ prime}\}$. This proof uses the short matching, the small-part distribution bound, Brun–Titchmarsh and the elementary four-form calculation in §2 of the anti-concentration note. It requires no estimate for a joint exponential sum in two variables.

## Statement

For all sufficiently large $P$, a **single matching** of distinct indices in $C$ must have the following property. There are sets $\mathcal H$ of positive even shifts and $\mathcal D'$ of odd cofactors with
$$
 \begin{aligned}
 &h\le1.5Z\quad(h\in\mathcal H),\qquad
 |\mathcal H|\ge\lfloor0.00002 L\rfloor,\\
 &P^{0.004}\le d\le P^{0.99},\quad (d,N)=1\quad(d\in\mathcal D'),\qquad
 |\mathcal D'|>P^{0.003},
 \end{aligned}
$$
such that for **every** $(d,h)\in\mathcal D'\times\mathcal H$ the matching contains at least
$$
                   \frac{0.002P}{\rho^2 d L^4}>P^{0.009}
                   \tag{1}
$$
pairs of rows $N-i=dm$, $N-j=d(m+h)$ with $m,m+h\in\mathcal B$. All prime indices used in all these pairs are distinct, including across different choices of $d,h$. For each pair $d=\gcd(N-i,N-j)$ and the two quotients use four distinct primes. These quotient primes need not be distinct across pairs.

## 1. Trimming cofactors at both ends

The construction of the matching in the short-gaps note gives more than $0.0131M$ edges. It still gives more than $0.0131M$ after imposing $d\le P^{0.99}$. For $K=\log_P N\le1.99$ this is automatic since $m>P$. If $1.99<K\le2$, the same proof gives before trimming at least
$$
 M\left(\frac{B(1.99)-J(2)/1.5}{2T(2)}-o(1)\right)>0.0347M,
$$
using $B,J,T$ of that note. A removed pair requires both large primes on **each** of its two rows to lie in $(\sqrt P,P^{0.51}]$. Since the pairs are disjoint, there are at most
$$
 M\left(\frac14\int_{1/2}^{0.51}\frac{2\,dt}{t(1-t)}+o(1)\right)
 = M\left(\frac12\log(51/49)+o(1)\right)<0.0201M
$$
such edges by Brun–Titchmarsh and Mertens. As usual a prime dividing $N$ accounts for at most one index.

Now discard edges with $d<P^{0.004}$. Such $d$ is the entire part of each row supported on primes at most $\sqrt P$. By (1) of the small-parts note and disjointness, this costs at most $(-\log(1-0.008)+o(1))M<0.0081M$. Thus we retain more than $0.005M$ edges, all in a single matching.

## 2. Fourth moment over the cells

Let $e_{dh}$ denote how many edges in that matching use cofactor $d$ and shift $h$. In the following sums $d$ ranges over the full trimmed interval coprime to $N$, and $h$ over all positive even integers $\le1.5Z$. Use the measures and normalized occupancies
$$
 \nu_d=\frac1{\rho d L},\qquad \omega_h=\frac1Z,\qquad
 y_{dh}=\frac{\rho^2 d L^4}{P}e_{dh}.
$$
Then $\sum\nu_d\le1$ for large $P$ by the coprime harmonic estimate, $\sum\omega_h\le0.75$, and $\nu_d\omega_h y_{dh}=e_{dh}/M$.

For clarity define
$$
 G(h)=\prod_{p\mid h,\ p>2}(1-1/p)^{-2},\quad
 B_0(m)=\prod_{p\mid m,\ p\nmid N}(1-1/p)^{-1},\quad
 B(m)=\prod_{p\mid m,\ p\nmid Nh}(1-1/p)^{-1}.
$$
The four-form sieve in §2 of the anti-concentration note, before summation over $d$, gives
$$
 y_{dh}\le 8\cdot10^{10}\,G(h)\,\Psi(d,h),\qquad
 \Psi(d,h)=B_0(d)^2 B(N-dh)B(N+dh).                     \tag{2}
$$
Indeed the length $Y=P/d$ is now at least $P^{0.01}$. Use $m,m+h,N-dm,N-d(m+h)$ exactly as in that calculation. Its main term is $(384+o(1))S(d,h)Y/\log^4Y$ with $S(d,h)\le2G(h)\Psi(d,h)/\rho^2$. This gives $768(0.01)^{-4}$ in (2) before rounding up. The remainders $O(Y^{1-2\eta}(1+L)^{11}+Y^{1/2})$ are uniformly $o(Y/L^4)$ for fixed $\eta>0$, including the case of a vanishing local factor. The constant in (2) has enough slack to fix $\eta$ sufficiently small and the small-prime cutoff of the sieve sufficiently large before taking $P$ to infinity.

Write
$$
 C_j=\prod_{p>2}\left(1+\frac{(1-1/p)^{-j}-1}{p}\right).
$$
We use $C_8<36$ and $C_{16}<11000$ from the rational checker. The same divisor expansion as in the anti-concentration proof, now with exponent 16, gives for each fixed $h$
$$
 \sum_d\nu_d B_0(d)^{16}\le C_{16}+o(1),\quad
 \sum_d\nu_d B(N\pm dh)^{16}\le C_{16}+o(1).
$$
The errors are uniform in $h$. Indeed allowed squarefree divisors $v$ impose one class modulo $v$ and are coprime to $N$. The discrepancy of counting that class on an interval with $(d,N)=1$ is $O(\tau(N))$ by inclusion–exclusion. After expansion the summed error is $P^{o(1)}$ before partial summation, and the lower cutoff $P^{0.004}$ saves a fixed power in the harmonic sum. Hölder with exponents $2,4,4$ gives $\sum_d\nu_d\Psi(d,h)^4\le C_{16}+o(1)$. Finally $\sum_h\omega_h G(h)^4\le0.75 C_8$ by summing on odd divisors of the even shifts. Thus
$$
             \sum_{d,h}\nu_d\omega_h y_{dh}^4
             \le (8\cdot10^{10})^4\cdot36\cdot11000 .     \tag{3}
$$

Let $\Gamma=\{(d,h):y_{dh}\ge0.002\}$. The normalized mass $\sum_{\Gamma}\nu_d\omega_h y_{dh}$ exceeds $0.005-0.002\cdot0.75=0.0035$. Hölder and (3) imply
$$
                 \sum_{\Gamma}\nu_d\omega_h>10^{-20}=:\delta .    \tag{4}
$$
This is a density statement on the two coordinates simultaneously, before extracting the rectangle.

## 3. Many common neighbors

Write $n=\lfloor0.75Z\rfloor$, $r=\lfloor0.00002L\rfloor$, and $n_d=\#\{h:(d,h)\in\Gamma\}$. Since $\sum\nu_d\le1$ and $\sum\nu_d n_d>\delta Z$, the $d$ with $n_d\ge\delta Z/2$ have total $\nu$-measure at least $\delta/2$. For sufficiently large $P$ we have $r\le\delta Z/4$ by $1/\rho\ll 1+\log L$. Choose an $r$-element subset of the $n$ shifts uniformly. At such a $d$ the probability of containing only neighbors is
$$
            \binom{n_d}{r}/\binom{n}{r}\ge(\delta/4)^r .
$$
Hence some set $\mathcal H$ has a common neighborhood $\mathcal D'$ of measure at least
$$
       \frac\delta2(\delta/4)^r>
       \frac\delta2 P^{-0.00096}>P^{-0.001}
$$
for sufficiently large $P$, since $\log(4/\delta)<48$. Each individual cofactor has mass at most $P^{-0.004}/(\rho L)$. Consequently $|\mathcal D'|>P^{0.003}$ as $\rho L\to\infty$. Membership in $\Gamma$ is exactly (1) with the non-strict lower threshold. This proves the assertion.

The proof enforces a common family of shifts on many cofactors, all at the same height. It does not supply an upper bound excluding that arithmetic configuration.
