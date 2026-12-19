# A pointwise exclusion from exponent $249/25$ upward in fixed polynomial ranges

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main, following d7df21376215d072e78fa9d95576378764c96e74 on the review branch
- **Task ID** Issue #1, Wall II
- **Status** Analytic proposal for independent review.
- **Assumptions** [Heath-Brown, Theorem 3 and (5)–(6)](https://arxiv.org/pdf/1601.04493), Iwaniec’s upper linear sieve (Acta Arith. 37, 1980, Theorem 1), Iwaniec’s Brun–Titchmarsh bound (J. Math. Soc. Japan 34, 1982, Theorem 6), and the inputs of the earlier height proof.
- **Dependencies** [Rational endpoint checker](../../scripts/high_dispersion_20261219.py). The optional last implication uses the repository’s Theorem W.

## Statement

For every fixed real $A\ge16$ and all sufficiently large $P$ depending on $A$, every even height $P^{249/25}\le N\le P^A$ has at least
$$
  \frac{0.002}{A}\frac P{\log P}
$$
odd prime indices $\ell\le P$ for which $N-\ell$ has a prime divisor greater than $P$. In particular, there is no bad family in this range. The estimate is pointwise and does not assume previous-rank conditions.

Put $L=\log P$, $K=\log N/L$, and write $n_N(q)$ for the number of odd prime indices $\ell\le P$ such that $q\mid N-\ell$. Use the notation of [the earlier height proof](chatgpt-2026-12-19-height.md), abbreviated H. Let $249/25\le K\le31/2$. All constants below are uniform over this range, except for the indicated restrictions on $t$. This note uses H §§1, 3–6, and the sieve input and elementary Fourier separation of [the dispersion note](chatgpt-2026-12-19-dispersion.md) §§0 and 2. No bound on the Kloosterman sums is needed.

Put
$$
 p=1/650,\quad r=31/1430,\quad a=p+r=83/3575,\quad m=a/(1+a)=83/3658,
 \quad b=b(K)=\frac{a-p(K-1)}{2(1+a)}.
$$
These are the exponents of Heath-Brown's Theorem 3 at order 11. For $t=\log Q/\log P$ put $d_*(t,K)=b-m(1-t)$. On any compact subset with $d_*>0$ and $t<1$, let $0<d<d_*$, with both $d$ and $d_*-d$ bounded below by positive constants. The block estimate is
$$
 \sum_{Q<q\le 2Q,\ q\text{ prime}}(\log q) n_N(q)
 \le\left(\frac{2}{1-t+d}+o(1)\right)\frac{P\log2}{\log P}. \tag{1}
$$
Indeed $13/664\le b/m\le843/4150$, so $t>0.796$, and $0<d<0.005$.

## Proof of (1)

Write $n=N/2$. Use the dimension-one upper sieve described in the dispersion note with
$$
 D=P^{1-t+d}=R_* S_*,\qquad R_*=P^{d+\eta},\qquad S_*=P^{1-t-\eta}.
$$
Here $\eta>0$ is sufficiently small depending on the compact set and the gap in $d$. In particular $S_*>1$ and $D<Q$. For fixed smooth majorant and fixed sieve tolerance, the remainders reduce by Poisson summation and Fourier inversion to local dyadic sums at $R\le R_*, S\le S_*$ with $H=P^\xi R S Q/P\ge1$. The small positive $\xi$ can be chosen arbitrarily after $\eta$. For detail, the nonzero modes for $d'=rs$ have coefficients
$(-1)^h P\widehat W(hP/(2rsq))/(2rsq)$ for the smooth weight $W(\ell/P)$. This follows from the single congruence class modulo $2rsq$ for odd $\ell\equiv N\pmod q$ with $rs\mid\ell$. Rapid decay allows truncation at $2H$ up to absolute constants, with negligible error. To separate the variables, cut off $y\mapsto\widehat W(\pm e^y)$ on a slightly enlarged interval of length $O(L)$ containing the required $y=\log(|h|P/(2rsq))$. Two integrations by parts give Fourier $L^1$ norm $O(L)$ and inversion supplies independent multiplicative twists of $h,r,s,q$. Up to a total factor $P^{O(\xi)+o(1)}$, one needs to bound
$$
 \frac{P}{R S Q}
 \sum_{q\sim Q,\ s\sim S\atop(q,s)=1}\beta_q\delta_s
 \sum_{r\sim R\atop(r,qs)=1}\gamma_r
 \sum_{0<|h|\le 2H}\nu_h\, e(hn\overline{rs}/q)
$$
with coefficients bounded by $P^{o(1)}$. The restrictions to squarefree products $rs$ of the sieving primes are imposed separately on $r$ and $s$ and by $(r,s)=1$. The initial $q$-weight includes primality and $\log q$.

Cauchy–Schwarz on $(q,s)$ costs $QS P^{o(1)}$ in the square and allows extension to all integers $Q<q\le 2Q$ with $(q,s)=1$ in the other factor, before expanding that factor. Put
$$
 r_1=gu,\qquad r_2=gv,\qquad g=(r_1,r_2),\qquad
 M=guvs,\qquad k=h_1v-h_2u.
$$
The coprimalities in the expanded sum are $(q,M)=1$ and $(s,r_i)=1$. Its phase is $e(nk\bar M/q)$. There are $O(RH\log(2R))$ quadruples with $k=0$, since for each $r_1,r_2$ the positive and negative multiples $(h_1,h_2)=j(u,v)$ give $O(Hg/R)$ possibilities. Their contribution after the square root and normalization is
$$
 \ll P^{O(\xi)+o(1)}\sqrt{PQS}\le P^{1-\eta/2+O(\xi)+o(1)}.
$$

Suppose $k\ne0$. We apply reciprocity, then split the entire $q$-sum modulo $M$. In the class $q=Mx+\rho$, $0\le\rho<M$, $(\rho,M)=1$, the term is
$$
 e(-nk\bar\rho/M) e\left(\frac{nk/M^2}{x+\rho/M}\right).
$$
For $M=1$ the constant phase is interpreted as one. The relevant length and height for H §1 are
$$
 Z=Q/M\gg P^{2t-1-2d-\eta},\qquad
 T=\frac{n|k|}{M Q},\qquad
 P^{K-1-2d-\eta}\ll T\ll P^{K-1+\xi}.
$$
Indeed $M\asymp R^2 S/g$, $R^2 S\le P^{1-t+2d+\eta}$, and $|k|\ll HR/g$. In particular $T\ge Z$ and $Z\gg P^{0.57}$ for small $\eta$. Moving at most one integer per class at the lower endpoint puts the interval in $(Z,2Z]$. The derivative test there gives $\ll Z^{1+\epsilon}(T^p/Z^a)$, uniformly also when $k<0$. Summation over the residue classes uses $MZ=Q$. The total $O(M)$ endpoint error is absorbed since $a<1$ and $T\ge1$. Thus
$$
 \left|\sum_{Q<q\le2Q\atop(q,M)=1} e(nk\bar M/q)\right|
 \ll_\epsilon Q P^{-G+\epsilon+p\xi},
 \qquad G=a(2t-1-2d-\eta)-p(K-1).
$$

There are $O(SR^2 H^2)$ off-diagonal terms. Inserting the last bound and taking the square root gives, with all normalization factors,
$$
 \ll P^{1+O(\xi)+\epsilon+o(1)} H P^{-G/2}
 \le P^{1+d-G/2+O(\xi)+\epsilon+o(1)}.
$$
Since $G-2d=2(1+a)(d_*-d)-a\eta$, first choose $\eta$ small and then $\xi,\epsilon$ sufficiently small to obtain a uniform power saving in both contributions. The sieve main term, with the fixed tolerances and the smooth excess sent to zero after the limit in $P$, proves (1).

## Final budget

The contribution from $1-\tau\le t\le1$ costs $O(\tau P)+o(P)$ for all sufficiently small fixed $\tau>0$ with implied constant independent of $\tau$. Indeed the first paragraph of the proof of (4) in H §6 works on the entire range $P^{0.995}\le X\le P$ here. In Type II, $Z\gg P^{0.995/2-0.001}\gg P^{0.49}$, $T\gg P^{K-1.501}$ and $T\ll P^{K-0.994}$. The corresponding Type I bounds are stronger. Hence every block has cost $O(P/\log P)$ down to $P^{0.995}$. The number of distinct bases in H §6 is still $o(P/\log P)$.

For $t\le 2/3$ use H §§4 and 5, for $2/3<t<1-b/m$ use Montgomery–Vaughan, and for $1-b/m<t<1$ use (1). To justify endpoints one can pass to a subsequence $K\to\kappa\in[249/25,31/2]$, trim the last interval by $\tau$ at both ends, and take $d=d_*(t,\kappa)-\nu$ there with fixed $0<\nu<m\tau/2$. The lower trimmed segment is covered by Montgomery–Vaughan. Sum the dyadic estimates as Riemann sums, send $P$ to infinity, then take $\nu\to0$ and $\tau\to0$. The upper bound for the logarithm of all parts supported on primes $\le P$, divided by $P$, is at most
$$
 C(\kappa)=\frac12+\frac87\log(15/8)+2\log\frac{m}{3b}
           +\frac{2}{1-m}\log\frac1m
 =\frac12+\frac87\log(15/8)+2\log\frac1{3b}+2a\log\frac1m,
 \qquad b=b(\kappa).
$$
The last integral is $2\int_0^{b/m} dx/(b+(1-m)x)$. The function $C(K)-K$ is convex on this interval. Rational logarithm bounds yield
$$
 C(249/25)<9.9565,\qquad C(31/2)<14.636.
$$
Hence the gap is greater than $0.003$ throughout. As the product of the rows has logarithm $(K+o(1))P$, restricted support is impossible, and the same proof gives at least $(0.002/A)P/\log P$ rows with a factor exceeding $P$ for any fixed $A\ge16$ on the full range $249/25\le K\le A$ by H §7.

## Dependencies and remaining case

The polynomial-range assertion is independent of Theorem W. If [the repository derivation of Theorem W](../../docs/hypothesis-T.md) and its [reconstructed prerequisites](../../docs/theorem-W-dependencies.md) are accepted, one may take $A=959$ and rule out all heights $N\ge P^{249/25}$ for sufficiently large ranks. The threshold in $P$ is uncomputed. No implication for $K$ near $5/3$ follows from this argument.
