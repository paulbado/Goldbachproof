# Short quotient gaps after imposing a smooth progression on the prime indices

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposed necessary conditions for independent review. Pointwise exclusion remains open.
- **Inputs** [Banks, Freiberg and Maynard, Theorem 4.2 and (4.8)–(4.10)](https://arxiv.org/pdf/1404.5094#page=8), Mertens, Brun–Titchmarsh, the [collision calculation](chatgpt-2026-12-19-collisions.md) §3, [four-form sieve](chatgpt-2026-12-19-four-forms.md), [cofactor bound](chatgpt-2026-12-19-cofactor-moments.md) §2 and [short gaps](chatgpt-2026-12-19-short-gaps.md).
- **Checks** [Local factors and margins](../../scripts/smooth_layer_20261219.py), [short-gap coefficients](../../scripts/short_gaps_20261219.py).

## What the restriction buys

Let $P^{5/3}\le N=P^K\le P^2$ with $N$ even, $L=\log P$, $M=P/L$, $\rho=\varphi(N)/N$. Assume all prime factors of $N-i$ are at most $P$ for every odd prime $i\le P$. This is the only counterexample hypothesis needed here.

Fix $\delta=10^{-8}$, $C=7$ and a sufficiently small fixed $\epsilon_0>0$ as in the cited Theorem 4.2 with the paper's size parameter equal to $P$. Let $Z_*$ be its $Z_{P^{2\epsilon_0}}$, either one or a single prime, and set
$$
 z_0=L/\log L,\qquad
 W=\prod_{\substack{p\le z_0\\p\nmid NZ_*}}p .
$$
For **every** $w\mid W$, including $1$ and $W$, write
$$
 I_w=\{i\le P:i\text{ odd prime},\ i\equiv N\bmod w,\ i\nmid N\},
 \qquad M_w=M/\varphi(w),\quad \rho_w=\rho\,\varphi(w)/w,\quad Z_w=\rho_w L^2 .
$$
Let $\mathcal B$ consist of $qr$ with $\sqrt P<q<r\le P$ prime. Let $\mathcal D_w$ consist of multiples of $w$ coprime to $N$ in $[P^{.00001},P^{.999998}]$. All implicit asymptotics below are uniform in these divisors $w$.

For all sufficiently large $P$, there is a set $C_w\subset I_w$ such that every prime power of every row $N-i$, $i\in C_w$, divides at least $P^{.000001}$ rows of $C_w$. In this same set we obtain the following.

1. There are more than $.0131 M_w$ disjoint pairs of indices with
$$
    N-i=dm,\qquad N-j=d(m+h),\qquad d\in\mathcal D_w,\quad
    m,m+h\in\mathcal B,\quad 0<h\le1.5 Z_w . \tag{1}
$$
Here $h$ is even and $d$ is the exact gcd of the two rows. Each pair uses four distinct quotient primes. Disjointness refers to indices.
2. Define $\mathcal A_{c,w}(U)$ by counting all such pairs from $U$ with $0<h<2cZ_w$ instead, giving each weight $(1-h/(2cZ_w))/M_w$. Then
$$
 \mathcal A_{1,w}(C_w)>.095,\qquad
 \mathcal A_{2,w}(C_w)>.411,\qquad
 \mathcal A_{4,w}(C_w)>1.041. \tag{2}
$$
3. A submatching of (1) with more than $.010 M_w$ pairs uses more than $2.7\cdot10^{-8} Z_w$ distinct shifts, each occurring on at least $.004M_w/Z_w$ pairs in that submatching.

In particular, with $w=W$ the horizon in (1) is
$$
     (1.5e^{-\gamma}+o(1))\,\frac{(\log P)^2}{\log\log P},
     \qquad 1.5e^{-\gamma}=0.84218\ldots . \tag{3}
$$
Here $\gamma$ is Euler's constant. The cost is the factor $1/\varphi(W)$ in the size of the matching. This factor can tend to zero. If $N$ already has many small prime factors, the original horizon $1.5\rho L^2$ can be as small as (3). The sets for different $w$ need not be disjoint or nested.

## 1. Initial mass in the progression

We have $\log W=O(z_0)=o(L)$, and all divisors $w$ satisfy the size and largest-prime-factor restrictions of Theorem 4.2. Also $Z_*/\varphi(Z_*)=1+o(1)$ by (4.9) of that paper. For any integer $1\le n\le P^{O(1)}$, the sum of $1/p$ over $p\mid n$, $p>z_0$, is $o(1)$ uniformly. Indeed for $z_0<p\le L$ use Mertens and $\log z_0\sim\log L$, and above $L$ there are $O(L/\log L)$ such factors. Mertens' product theorem now gives $\rho_W\sim e^{-\gamma}/\log L$, proving the scale in (3).

Writing $\psi$ for the von Mangoldt sum, the distribution input is
$$
 \sum_{\substack{m<P^{1/2-\delta}\\ w\mid m,\ (m,Z_*)=1}}
 \max_{(a,m)=1}\left|\psi(P;m,a)-\frac{\psi(P)}{\varphi(m)}\right|
 \ll \frac P{\varphi(w)L^7}. \tag{4}
$$
The term $m=w$ yields $|I_w|=(1+o(1))M_w$. Prime powers in this term cost $O(\sqrt P L^2)$, primes dividing $N$ cost $O(L)$ in number, and indices below $P/L^3$ cost at most $1+P/(wL^3)=o(M_w)$. On the remaining interval $\log i=(1+o(1))L$.

Put $n_w(q)=\#\{i\in I_w:q\mid N-i\}$. The sum of $\log q$ over first powers with $q\le\sqrt P$, counted with these multiplicities and divided by $M_w L$, is at most
$$
                       \tfrac12+6\delta+o(1). \tag{5}
$$
Indeed $q\mid N$ is excluded, $q\mid w$ costs at most $\log w/L=o(1)$ per row, and a prime $q=Z_*$ outside $Nw$ costs $O(\log q/((q-1)L))$ by Brun–Titchmarsh modulo $wq$. For $q\nmid NwZ_*$ up to $P^{1/2-2\delta}$, use (4) with $m=wq$, majorizing the count above $P/L^3$ by $\psi(P;wq,N)/(L-3\log L)$. The total error after weighting is negligible, and the main term costs at most $1/2-2\delta+o(1)$ by $\sum_{q\le x}\log q/(q-1)=\log x+O(1)$. The remaining interval costs at most $(4+o(1))2\delta$ by Brun–Titchmarsh. The discarded small indices have at most $2L$ log mass each.

Higher powers together cost $o(M_w L)$. For $j\ge2$ and $q^j\le P^{.6}$ use Brun–Titchmarsh modulo $[w,q^j]$. The ratio $\varphi(w)/\varphi([w,q^j])$ is $1/\varphi(q^j)$ if $q\nmid w$ and $q^{1-j}$ otherwise. After summing with $\log q$, these bounds cost $O(1+\log L)$ per row on average, using $q\le z_0$ in the second case. For each $q\le\sqrt P$ its least power above $P^{.6}$ meets at most $1+P^{.4}$ indices, so these rows number $O(P^{.9})$. For $\sqrt P<q\le P^{2/3}$ the square meets at most one index per base. For $q>P^{2/3}$, write $N-i=u q^2$ with $u\le P^{2/3}$. Spacing at fixed $u$ bounds the number by $1+P^{1/3}/u$. Thus even at $K=2$ all the last exceptions together are $o(M_w)$.

## 2. Controlling factors close to the cutoff

For every fixed nonnegative piecewise continuous function $f$ on $[.94,1]$ we use
$$
 \frac1{M_w L}\sum_{P^{.94}<q\le P}(\log q)n_w(q) f(\log_P q)
 \le\int_{.94}^1 f(t)\frac{16\,dt}{5-K-2t}+o(1). \tag{6}
$$
Here and below $q$ in a prime sum denotes a prime. The following details justify the change of modulus and the terminal estimate.

### Blocks below the terminal interval

Let $Q=P^t$, $.94\le t\le1-\tau$, with $\tau>0$ fixed. Apply the odd Selberg square of [the collision proof](chatgpt-2026-12-19-collisions.md) §3 with sieve divisors coprime to $2w$, below $P^{\lambda/2}$, where $\lambda=(5-K-2t)/8-\eta$ for small fixed $\eta>0$. Its denominator is at least
$$
 \sum_{\substack{j<P^{\lambda/2}\\(j,2w)=1}}\frac1j
 \ge \frac{\varphi(w)}{2w}\frac{\lambda L}{2}
$$
by grouping by radical and extracting the part on $2w$. Prime indices below the sieve limit cost $O(P^{\lambda/2}L)$. Put $n=N/2$. In an expanded divisor $a$, the odd multiples of $a$ congruent to $N\bmod wq$ are a single class modulo $2awq$. With a smooth majorant $V$ of $[0,1]$, Poisson gives
$$
 \frac{P}{2awq}\sum_{h\in\mathbb Z}(-1)^h
 \widehat V\left(\frac{hP}{2awq}\right)e\left(\frac{hn\bar a}{wq}\right),
 \qquad a\bar a\equiv1\bmod wq .
$$
The zero mode thus gives at most $(2/\lambda+o(1))M_w\log 2\int V$ for the weighted block. The term modulo $w$ in the phase must be retained.

For clarity, on a block $a\asymp A\le P^\lambda$ truncate at $H=10wAQP^{-1+\xi}$, $0<\xi<\tau$ small, with negligible tail. Apply Cauchy in $q$ and extend the nonnegative square to integers, keeping the inverse conditions on each summand. Write $a_1=gu$, $a_2=gv$, $(u,v)=1$, $m_0=guv$, $k=h_1v-h_2u$. Reciprocity gives the phase
$$
 e\left(\frac{nk}{w m_0 q}\right)
 e\left(-\frac{nk\overline{wq}}{m_0}\right).
$$
The second factor is constant in a class modulo $m_0$. For $k\ne0$ the second derivative test in that class, followed by partial summation for the smooth factors, costs relative to $Q$ at most a constant times
$$
 \frac{\sqrt T}{Q/m_0}+\frac1{\sqrt T},
 \qquad T=\frac{n|k|}{w m_0 Q}\ll P^{K-1+\xi}.
$$
For $k=0$ there are $O(Hg/A)$ choices of frequencies per divisor pair, hence $O(AH\log(2A))$ in total. This part of the squared error divided by $P^2$ is $\ll P^{o(1)}H/A$. For $k\ne0$ use $\sum |k|^{-1/2}\ll H(1+\sqrt{H/u})$ over the two frequencies as in the collision proof, whose parenthesis averages to $O(1)$ over divisor pairs. The squared error divided by $P^2$ is then
$$
 \ll P^{o(1)}\left(H^2 P^{(K-1+\xi)/2+2\lambda-t}
                  +H A\sqrt{wQ/N}\right).
$$
With $w=P^{o(1)}$ the exponents before $O(\xi)$ are at most $-4\eta$ and $(1+4t-3K)/4-2\eta\le-2\eta$. Fix $\xi$ small enough. All errors save a power even relative to $M_w$. Letting the excess of $V$ and then $\eta$ go to zero gives the coefficient $16/(5-K-2t)$ per block in units $M_w\log2$.

### A terminal estimate with two variables

For $P^{.995}\le Q\le P$, write $N-i=wqb'$. We show
$$
 \sum_{Q<q\le2Q} (\log q)n_w(q)\ll M_w .
$$
Prime indices $i\le\sqrt P$ together cost $O(\sqrt P L)$ by the product bound on each $N-i$. For the rest use a smooth majorant $V_1(q/Q)V_2((N-wqb')/P)$ as in [four forms](chatgpt-2026-12-19-four-forms.md) §3 and sieve the polynomial $q(N-wqb')$ in $(q,b')$ with $z^2=P^{.05}$. The total continuous mass is $O(P/w)$. The local proportion of good pairs is $(1-1/p)^2$ for $p\nmid w$ and $1-1/p$ at $p\mid w$, since a nonzero $q$ eliminates precisely one class of $b'$ in the first case. The dimension two version of (3)–(4) there gives a main term $O(P/(\varphi(w)L^2))$. Explicitly the ordinary local $1/(1-g(p))$ is $(1-1/p)^{-2}$, so the same radical argument with $\tau_2$ and two harmonic sums gives $G(z)\ge(1-o(1))\varphi(w)(\log z)^2/(2w)$.

Here are the changes in the Fourier error bound. For squarefree $r\le P^{.05}$ the finite transform in $q,b'$ has squared sum over $j\bmod r$ at fixed $k$ bounded by $r^{2+o(1)}(r,k)$ as in (8) there. At a prime there is a full fiber at $q=0$, and otherwise at most one root in $b'$. The continuous transform is
$$
 \frac P w\int \frac{V_1(u)}u
 \widehat V_2\left(-\frac{kP}{rwQu}\right)
 e\left(-\frac{jQu}r-\frac{kN}{rwQu}\right)du .
$$
Terms $k=0$, $j\ne0$ save arbitrary powers by $Q/r\gg P^{.945}$. For $k\ne0$ truncate at $H_r=P^{.01}rwQ/P$, and put $T=N|k|/(rwQ)\gg P^{.60}$, $J=Tr/Q$. Only $|j|\asymp J$ need be retained by nonstationary phase. The same second derivative bound and Cauchy in $j$ give, after the factor $1/r^2$, a cost per $k$ of
$$
 \ll P^{o(1)}\frac{P(r,k)^{1/2}}{w\sqrt{rQ}}\sqrt{1+T/Q}.
$$
Now $T/Q\le P^{.01}N/(PQ)\le P^{.015}$, and $\sum_{1\le k\le H_r}(r,k)^{1/2}\le H_r\tau(r)$. Thus each remainder is $O(P^{.55})$ for large $P$, and their sum with $3^{\omega(r)}$ weights is $O(P^{.61})$. This proves the stated block estimate upon restoring $\log q$.

The terminal interval of exponent width $\tau<.004$ therefore costs $O(\tau M_w L)+O(M_w)$. Summing the other blocks with upper step functions, then sending $\tau$ to zero, proves (6). All cutoffs can be moved by a bounded number of blocks at negligible normalized cost.

## 3. The first moment on internally deficient rows

Put $a=.94$, $R=K-a$, $b=.999998$, $u_0=.00001$, $v_d=K-\log_P d$ and $\omega(v)=\max(v-a,R/3)$. From the total mass $\log_P(N-i)=K+o(1)$ per index, (5) and the higher-power estimate, the mean sum of the exponents $t_q=\log_P q$ of the distinct large factors exceeds $K-1/2-6\delta-o(1)$. On each row that sum is bounded by
$$
 a+\sum_{q>\sqrt P,\ q\mid N-i}(t_q-a)_+
       +\sum_{q<r,\ q,r>\sqrt P,\ qr\mid N-i}\omega(v_{(N-i)/(qr)}).
$$
For zero or one factor this is immediate. With two, $v_{(N-i)/(qr)}\ge t_q+t_r$. With three, the last sum pays at least $R$. There are no four. The same inequality holds if the last sum is replaced by its minimum with $R$, since the left side is at most $K$. Every cofactor here is divisible by $w$ since all primes of $w$ are below $\sqrt P$, and all are coprime to $N$ by the definition of $I_w$.

Apply (6) to $1-a/t$. As in [paired rows](chatgpt-2026-12-19-paired-rows.md) §2, use
$16/(5-K-2t)\le12-16(1-t)+16(K-5/3)$ and $1-a/t\ge t-a$. The mean of the pair sum, even clipped on each row at $R$, in units $M_w$ is at least $T(K)-6\delta-o(1)$, where
$$
 T(K)=K-\tfrac12-a-[12+16(K-5/3)](1-a-a\log(1/a))+16(1-a)^3/6 .
$$
Here $T(5/3)>.2051972206$ and $T'>.97$.

We record three losses, all in units $M_w$.

- Delete all rows with a prime factor above $P^b$. By (6) their number is at most $16(1-b)/b+o(1)$. Charge at most $R$ per row by the clipping just proved. This costs at most $1.06\cdot16(1-b)/b+o(1)<.000035$. Higher powers above $P^b$ with exponent at least two meet $o(M_w)$ rows by the same count as in §1 and may also be discarded. Now remove the clipping, which can only increase the remaining sum.
- Disregard individual pair records with $d>P^b$. Both primes then lie in $(P^{1/2},P^{.500002}]$. The number of these pairs on a row is bounded by the number of its primes in that interval, since there are at most three. Their weight is $R/3$. Brun–Titchmarsh for $wq$ and Mertens give cost at most $(1.06/3)\int_{.5}^{.500002}2\,dt/(t(1-t))+o(1)<.000007$.
- Disregard individual pair records with $d<P^{u_0}$. Their cost is at most $1.06\cdot8u_0/(1-u_0)^2+o(1)<.000085$, as shown below.

For the third loss use the dimension two sieve [at fixed cofactor](chatgpt-2026-12-19-cofactor-moments.md) (3). At each $d$ the number is at most
$$
     (8+o(1))\,\frac{P\mathfrak S(Nd)}{d L^2(1-u_0)^2},
\qquad
 \mathfrak S(n)=\prod_{p\mid n}(1-1/p)^{-1}
                \prod_{p\nmid n}(1-(p-1)^{-2})
$$
for even $n$. To average over $d=ws$, expand
$$
 \mathfrak S(Nws)=\mathfrak S(Nw)
 \sum_{v\mid s,\ (v,Nw)=1}\mu^2(v)\prod_{p\mid v}(p-2)^{-1}.
$$
The harmonic sum over $s$ with $(s,N)=1$, $v\mid s$, $s\le P^{u_0}/w$ is at most
$(\rho u_0 L+O((1+\log L)^2))/v$ by the [coprime harmonic estimate](chatgpt-2026-12-19-cofactor-cdf.md) in the proof of (4). Extending the positive $v$-sum to infinity gives a product cancelling the second product in $\mathfrak S(Nw)$. Hence
$$
 \sum_{\substack{d\le P^{u_0},\ w\mid d\\(d,N)=1}}
 \frac{\mathfrak S(Nd)}d
 \le (u_0+o(1))\frac{L}{\varphi(w)}.
$$
This proves the claimed cost.

Finally on the rows still present repeatedly delete all rows containing any prime power with positive current multiplicity below $P^{.000001}$. This costs at most $P^{b+.000001}=o(M_w)$ rows in total since each such power can trigger deletion only once. Denote the final set by $C_w$. Write $B_{d,w}$ for the number of these rows with $(N-i)/d\in\mathcal B$. We have proved
$$
 \boxed{\quad
 \frac1{M_w}\sum_{d\in\mathcal D_w} B_{d,w}\omega(v_d)
 \ \ge\ B(K)-o(1),\qquad B(K)=.20506+.97(K-5/3).
 \quad} \tag{7}
$$
Nonnegativity extends (7) to the full prime set, in which case it holds simultaneously on every indicated progression without selecting compatible cores.

## 4. Consecutive gaps, the triangle and the distribution of shifts

In the [short-gap proof](chatgpt-2026-12-19-short-gaps.md) §§1–3 use the measure and occupancy
$$
 \mu_d=\frac1{\rho sL},\qquad x_d=\frac{\rho_w d L^2}{P}B_{d,w},
 \qquad d=ws .
$$
Then $\mu_d x_d=B_{d,w}/M_w$. Restrict to $d\le P^{K-1}$ and use the same harmonic estimate in $s$ as in §3. The shift of $\log_P w=o(1)$ in the exponent changes the integral bounds by $o(1)$. The respective bounds on the sums of $1,\omega,\omega^2$ against $\mu$ are $K-1,J,D$ up to $o(1)$, with
$$
 J=5R^2/9-.02R,\qquad D=29R^3/81-.06R^2/9.
$$
The normalizations satisfy $P/(dZ_w M_w)=\mu_d$. Thus counting consecutive gaps at most $1.5Z_w$ gives total edge weight at least $(B(K)-J/1.5-o(1))M_w$. Each index has incoming and outgoing weight at most $\max(R,3R-1.5)$ in each direction, using that for triples all cofactors exceed $\sqrt P$. The bipartite matching and path selection of the short-gap proof give (1). The discarded unit errors in counting lists are $O(P^b)=o(M_w)$. The sliding interval proof with diagonal removed gives
$$
 \mathcal A_{c,w}(C_w)\ \ge\
 \frac{c}{D}\left(B(K)-\frac J{4c}\right)_+^2
                  -\frac{K-1}{16c}-o(1).
$$
Its denominator replacement costs $o(1)$ uniformly since $dZ_w/P\ll P^{b-1}L^2$ and $\sum_d B_{d,w}\le3|I_w|$. The rational checks in the short-gap proof apply unchanged, giving (2).

For the distribution of shifts, use the final section of [four forms](chatgpt-2026-12-19-four-forms.md) with $W_0=w$. Its triangle uses $M$ throughout, so its upper bound must be multiplied by $\varphi(w)$ here. In particular
$$
 \mathcal A_{4,w}(I_w)\le1536 C_{Nw}J_K[.00001,.999998]+o(1).
$$
Its bound at a fixed shift gives at most $31000\,G(h)M_w/Z_w$ pairs, where $G(h)=\prod_{p\mid h,\ p>2}(1-1/p)^{-2}$. Indeed $\rho(\varphi(w)/w)^2U_0(N,h)\le2G(h)$ by the local factors. At $p\mid w$ the normalized factor is $(1-s_p/p)/(1-1/p)^2$ with $s_p=1+\mathbf1_{p\nmid h}$, as at $p\mid N$. The integral is bounded by $107/3$. The deletion argument of [shift anti-concentration](chatgpt-2026-12-19-shift-anticoncentration.md) §3 now proves assertion 3, with $M_w,Z_w$ replacing $M,Z$.

In particular $C_{NW}=1+o(1)$, since the omitted exceptional prime, if present, tends to infinity. The gain in shift length is real, but the normalized sieve upper bound does not tend to zero as $W$ increases. This leaves a gap between the two estimates at a single height. The argument does not provide the multiplier $2.27$ for the original prime-pair sum.
