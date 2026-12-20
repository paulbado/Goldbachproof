# The global quartic diverges, and how to localize the test

**Wall II · 20 December 2026 · correction and bounds for review**

[Original definition, §6](chatgpt-2026-12-20-unmasked-quartic.md) · [Finite checks](../../scripts/quartic_boundary.py)

For fixed $0<\varepsilon<1/3$, let $L=\log P$. For the **original**, unnormalized harmonic sum of §6 we obtain
$$
 \boxed{\quad \frac{P}{L^{57}}\ll \mathcal U_4(P)
       \ll_\varepsilon\frac{P}{L^{28}}.\quad}               \tag{A}
$$
In particular $\mathcal U_4(P)=P^{1+o(1)}$. The previous sufficient bound $.197+o(1)$ is false. Even the elementary argument in §1 below proves divergence, independently of the sharper estimates. The lower bounds come entirely from even integers at most $P$. They say nothing adverse about witnesses at prescribed heights $P^{5/3}\le N\le P^{2-\varepsilon}$.

## 1. A short disproof by two adjacent intervals

Write $I$ for the odd primes through $P$, $m=|I|$. Split $(\sqrt P L^{10},P/L^{14}]$ into consecutive doubling blocks, clipping only the last if necessary. For such a block with left endpoint $Q$, let
$$
 A_Q(N)=\frac1P\sum_{\substack{q\sim Q\\ q\nmid N}}\log q
 \left(n_q(N)-\frac{m-1}{q-1}\right),\qquad
 n_q(N)=\#\{\ell\in I:\ell\equiv N\bmod q\}.
$$
Here and below the moduli $q$ are prime. The number of blocks satisfies $J\sim L/(2\log 2)$. Set $w(t)=(\sin(\pi t)/(\pi t))^2$ with $w(0)=1$, $H=P^{2-\varepsilon/2}$ and
$$
 V=J^3\sum_Q\sum_{n\in\mathbb Z}w(2n/H)A_Q(2n)^4,\qquad
 \mathcal U_4(P)=J^3\sum_Q U_Q(0).
$$
The latter sum is the distinct-modulus CRT sum (1) of the original note with $K_0=P^{\varepsilon/3}$. By §§3–4 and §6 of that note,
$$
          |\mathcal U_4(P)-V|\ll L^{-9}\sqrt V+L^{-12}.             \tag{B}
$$
In particular, if $V\to\infty$, then $\mathcal U_4(P)\sim V$. No upper bound on $V$ is needed for (B).

Take the last full block, so $P/(4L^{14})\le Q\le P/(2L^{14})$. Let $M=\lfloor Q/8\rfloor$. For $0<N\le4M$ even, $N<q$. Thus the reference counts are constant, and all the solutions are $\ell=N+bq$ with $b$ positive and odd. Consequently
$$
 \begin{split}
 \Delta&=\sum_{n=1}^M \big(A_Q(2n)-A_Q(2n+2M)\big)\\
 &=\frac1P\sum_{Q<q\le2Q}\log q
 \sum_{\substack{1\le b\le P/Q\\ b\ {\rm odd}}}
 \big(\#(I\cap(bq,bq+2M])-\#(I\cap(bq+2M,bq+4M])\big).
 \end{split}
$$
The quantitative prime number theorem for $\pi$ and $\vartheta$ with errors $O(P/L^{50})$ on $[Q,P]$ suffices. Replace the counts by integrals with density $\mathbf1_{t\le P}/\log t$. The total error in $\Delta$ is $O(P/L^{50})$ since $\sum_{q\sim Q}\log q\ll Q$. Each integral difference is nonnegative by monotonicity.

Retain just the odd $b$ with $3P/(5Q)\le b\le4P/(5Q)$ and primes with
$$
            (P-2M)/b<q\le(P-M)/b.
$$
These intervals are inside the block for large $P$. The first integral has length at least $M$ before the cutoff, the second vanishes. The sum of $\log q$ on each interval is $M/b+O(P/L^{50})\ge M/(2b)$ since $M/b\asymp P/L^{28}$. The retained reciprocals $1/b$ sum to $\frac12\log(4/3)+o(1)$. Hence
$$
 \Delta\gg\frac{M^2}{PL},\qquad
 \sum_{n=1}^{2M}|A_Q(2n)|^4\ge\frac{\Delta^4}{(2M)^3}
                     \gg\frac{Q^5}{P^4L^4}.
$$
The weight is $1-o(1)$ there. Multiplication by $J^3$ and (B) give
$$
                      \mathcal U_4(P)\gg P/L^{71}\to\infty .
$$
This disproof also applies to the two choices of window in §1 of the previous note at center zero. Taking a maximum that includes this center cannot fix the problem. The extra near-diagonal deletions in its §5 change the comparison by $O(L^{-3}\sqrt V)+o(1)$, which also preserves divergence.

## 2. A Ramanujan sum detecting small heights

For the lower bound fix the last **full** block and set $X=P/Q$. Then $2L^{14}\le X\le4L^{14}$. Redefine $M$ in this section. Write $\mathbb E$ for the uniform average over the $M=\lfloor P/2\rfloor$ positive even $N\le P$. Let
$$
 \mathcal D=\{X<d\le2X:\ d\text{ squarefree},\ p\mid d\Rightarrow p>50\},
 \qquad
 c_d(n)=\sum_{a\bmod d}^{*}e(an/d)
       =\sum_{e\mid(d,n)} e\,\mu(d/e)
$$
where the star denotes units and $e(x)=\exp(2\pi\mathrm i x)$. There are $\gg X$ such moduli. For example, with $R_0=\prod_{p\le50}p$, insert $\mu^2(d)=\sum_{a^2\mid d}\mu(a)$ and count the remaining integers coprime to $R_0$. This gives
$$
 |\mathcal D|=X\frac{\varphi(R_0)}{R_0}\prod_{p>50}(1-p^{-2})
                       +O_{R_0}(\sqrt X).
$$
Put $F(N)=\sum_{d\in\mathcal D}\mu(d)c_d(N)$. Orthogonality gives
$$
 \mathbb E c_d(N)=O(X^2/P),\qquad
 \mathbb E[c_d(N)c_f(N)]=\mathbf1_{d=f}\varphi(d)+O(X^4/P),
 \qquad \mathbb E F^2\ll X^2 .                                    \tag{3}
$$
Indeed the moduli are odd, so even integers run through a complete set of residues in each full period of length $[d,f]$ in the half-height variable. The reduced frequencies match up to sign only for equal denominators. The errors follow by bounding the incomplete period by its length times the supremum.

For $q\sim Q$ put $Y=P/q\in[X/2,X)$. The signed triangular sum
$$
      W_d(Y)=\sum_{k\in\mathbb Z,\ k\ {\rm odd}} c_d(k)
                        (1-|k|/Y)_+
$$
satisfies the uniform estimate
$$
                      W_d(Y)\le -0.34\,Y .                         \tag{4}
$$
To see this, for each $e\mid d$ the odd multiples of $e$ are $e$ times the odd integers. Summing the arithmetic progression and denoting by $\|x\|$ distance to the nearest integer gives
$$
 e\sum_{k\ {\rm odd},\, e\mid k}(1-|k|/Y)_+
        =2ej-2e^2j^2/Y
        = Y/2-(2e^2/Y)\|Y/(2e)\|^2 ,
$$
where $j$ is a nearest integer to $Y/(2e)$. A tied endpoint has zero weight. Multiply by $\mu(d/e)$ and sum. The terms $Y/2$ cancel. For $e=d>Y$ the correction is $-Y/2$. All proper divisors have total correction in absolute value at most
$$
 \frac{Y}{2}\left(\frac{d}{Y}\right)^2
                \sum_{j>50}\frac1{j^2}
 \ \le\ \frac{Y}{2}\frac{16}{50}.
$$
This proves (4).

## 3. Correlation with the actual prime rows

For fixed $q,d$ as above, every incidence has $\ell=N+kq$ for an odd integer $k$, since $q,\ell$ are odd and $N$ even. The range is $|k|<Y$. Conversely every odd prime in
$$
              \mathcal I_k=(0,P]\cap(kq,P+kq]
$$
gives one valid $N=\ell-kq$. In particular the interval has length $P(1-|k|/Y)$.

Use the [Siegel–Walfisz theorem](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf#page=29) for $d\le 2X\le L^{15}$. For every fixed $A>0$, the number of primes in a reduced class in any subinterval of $(0,P]$ is its logarithmic integral, starting at 2, divided by $\varphi(d)$, with error $O_A(P/L^A)$. This follows by subtraction at the endpoints, using the trivial bound below $\sqrt P$ and the theorem with exponent 16 above it. The logarithmic integral on an interval of length $D$ differs from $D/L$ by $O(P/L^2)$, uniformly by the usual estimate for $\operatorname{li}(P)$ and positivity of $1/\log t-1/L$ for $2\le t\le P$.

We have $q>d$, and the exact residue sum is
$$
 \sum_{a\bmod d}^{*}c_d(a-kq)=\mu(d)c_d(kq)=\mu(d)c_d(k).
$$
The first equality follows by expanding $c_d$ into primitive frequencies. The odd primes dividing $d$, and the omission of 2, cost $O(d(1+\omega(d)))$ per interval. Thus for every fixed $A>0$, by taking the initial error exponent sufficiently large to absorb the polynomial factors in $L$,
$$
 \sum_{\ell\in I\cap\mathcal I_k}\mu(d)c_d(\ell-kq)
 =\frac{c_d(k)}{\varphi(d)}
      \left(\frac P L(1-|k|/Y)+O(P/L^2)\right)+O_A(P/L^A).
$$
Here the $O(P/L^2)$ arises only after summing the main logarithmic integral over the residues. Moreover
$$
 \sum_{0<|k|<Y}|c_d(k)|\le
       \sum_{e\mid d} e\,\#\{0<|k|<Y:e\mid k\}
       \le 2Y\tau(d).
$$
Consequently
$$
 \mathbb E[\mu(d)c_d(N)n_q(N)]
   =\frac{P}{M L\varphi(d)}
         \left(W_d(Y)+O(Y\tau(d)/L)\right)+O_A(Y/L^A)
   \ \le\ -c\,\frac{Y}{L\varphi(d)}                               \tag{5}
$$
for an absolute $c>0$ and all large $P$, since $\tau(d)=L^{o(1)}$ for $d\le L^{15}$ and (4) has a fixed margin.

For $0<N\le P$ at most one $q\sim Q$ divides $N$, in which case $n_q(N)=1$. Thus
$$
 A_Q(N)=\frac1P\sum_{q\sim Q}(\log q)n_q(N)-C_Q+O(1/Q),
 \qquad C_Q=\frac1P\sum_{q\sim Q}(\log q)\frac{m-1}{q-1}\ll1/L .
$$
In fact the exceptional contribution is $O(L/P+1/Q)=O(1/Q)$. With (3), the constant and the perturbation cost $O(X^2/(PL)+X/Q)$ when paired with one $\mu(d)c_d(N)$. This is $o(1/(L\varphi(d)))$. By (5) and the prime number theorem on this full block, $\sum_{q\sim Q}(\log q)/q\to\log 2$, whence
$$
 \mathbb E[\mu(d)c_d(N)A_Q(N)]\le-\frac{c'}{L\varphi(d)},
 \qquad
 \mathbb E[F A_Q]\le-\frac{c''}{L}.
$$
Cauchy–Schwarz and (3) prove
$$
 \mathbb E |A_Q|^4
       \ge (\mathbb E |A_Q|^2)^2
       \ge \frac{|\mathbb E[F A_Q]|^4}{(\mathbb E F^2)^2}
       \gg \frac1{X^4L^4}.
$$
The weight $w(N/H)=1-o(1)$ uniformly here. Using only this block and these heights,
$$
           V\gg J^3\frac{P}{X^4L^4}\gg \frac{P}{L^{57}}.           \tag{6}
$$
The use of Siegel–Walfisz makes the threshold in this proof ineffective.

## 4. The second moment in the largest blocks

Let $L=\log P$, $H=P^{2-\varepsilon/2}$ for fixed $0<\varepsilon<1/3$, and $P/L^{20}\le Q\le P/L^{14}$. A clipped block is allowed. In the notation of the fourth-moment test,
$$
       \boxed{\sum_{n\in\mathbb Z}w(2n/H)|A_Q(2n)|^2
                            \ll Q^2/(P L).}                          \tag{7}
$$
The implied constant may depend on $\varepsilon$.

### Two scales of local density

Let $\mathcal F=\{h/q:q\sim Q,\ 1\le h<q\}$, with all $q$ prime. Here $X$ is a scale parameter independent of §2. For $X=P,H$ take $\alpha=h_0/q_0\in\mathcal F$. Choose coprime $a,d$ by Dirichlet approximation with $1\le d\le\sqrt X$ and $\delta=|d\alpha-a|\le 2/\sqrt X$. In both cases $\sqrt X=o(Q)$, so $d<q_0$. Put
$$
                        R=Q(d/X+\delta).
$$
For every $h/q$ at circle distance at most $2/X$ from $\alpha$, lift $h/q$ to the nearest representative. Then $s=dh-aq$ is a nonzero integer, $(s,d)=1$, and $|s|\le4R$. For an individual $s$, $q$ belongs to a single reduced class modulo $d$. Furthermore $|s-q(d\alpha-a)|\le4dQ/X$, so the length of the possible $q$-interval is $O(Qd/(d+X\delta))$. These estimates include $d=1$. Since $Q/(d+X\delta)\gg Q/\sqrt X\gg P^{\varepsilon/5}$ for large $P$, Brun–Titchmarsh on an enlarged interval of the indicated length yields
$$
 \#\{\beta\in\mathcal F:\|\beta-\alpha\|\le 2/X\}
 \ll \frac{Q^2}{X L}\frac d{\varphi(d)}
       \frac{\#\{1\le s\le 4R:(s,d)=1\}}{R}.                          \tag{8}
$$
In particular the bound $O(Q^2\log L/(XL))$ always holds.

If $R\ge L^4$, the factor following $Q^2/(XL)$ is bounded absolutely. Indeed for $T=4R$ one has
$$
 \sum_{\substack{s\le T\$s,d)=1}}\log s
   \le\sum_{\substack{k\le T\$k,d)=1}}\sum_{p^j\le T/k}\log p
   \ll T\prod_{\substack{p\le T\\p\nmid d}}(1-1/p)^{-1}
   \ll T\log T\,\frac{\varphi(d)}d.
$$
The last inequality uses Mertens and $\sum_{p\mid d,\ p>T}p^{-1}\ll L/T$. Split off $s\le\sqrt T$, using $d/\varphi(d)\ll\log L$ to absorb this error.

Call $\alpha$ exceptional if either scale has $R<L^4$ in the chosen approximation. Every exceptional point satisfies
$$
   1\le d\le H L^4/Q,\qquad 1\le |dh-aq|\le 2L^4,\qquad (a,d)=1.    \tag{9}
$$
On all other points (8) gives $O(Q^2/(XL))$ at both scales.

### Small Fourier mass of the exceptional set

With $S(t)=\sum_{\ell\in I}e(-\ell t)$, we claim
$$
 \sum_{\alpha\ \mathrm{exceptional}} |S(\alpha)|^2
       \ll \frac{P Q^2(\log L)^3}{L^3}.                            \tag{10}
$$
For (9) with $d\le L^{40}$ write $s=dh-aq$. Then $\alpha=a/d+s/(dq)$, and $P|s|/(dq)\ll L^{24}$. The Siegel–Walfisz theorem followed by partial summation gives
$$
 |S(\alpha)|\ll\frac{d}{\varphi(d)L}
                    \min\left(\frac P d,\frac Q{|s|}\right)+P L^{-120}.
$$
Indeed the main term is $\mu(d)/\varphi(d)$ times the integral of $e(-sx/(dq))/\log x$ from $2$ to $P$, with primes dividing $d$ absorbed in the error. Integrate by parts from $\sqrt P$ onward and estimate the initial piece trivially. Arbitrarily high logarithmic accuracy is available uniformly after all fixed logarithmic losses. For fixed $q,d,s$ there is at most one $h$, because $dh\equiv s\bmod q$. Finally
$$
 \sum_{1\le |s|\le 2L^4}\sum_{d\le L^{40}}
                    \min(P/d,Q/|s|)^2\ll P Q\log L
$$
by splitting at $d=P|s|/Q$. This proves (10) in the small-denominator case using $\#\{q\}\ll Q/L$ and $d/\varphi(d)\ll\log L$.

For $L^{40}<d\le H L^4/Q$ partition into doubling intervals $d\asymp D$. On any arc of length $1/P$, the corresponding $a/d$ are in an arc of length $O(1/P)$, since $L^4/(DQ)\ll1/P$. By Farey separation there are $O(1+D^2/P)$ choices. Once $a/d$ and $s$ are fixed, $q$ is in a single residue class modulo $d$, giving $O(Q/D)$ choices since $D\ll H L^4/Q=o(Q)$. Thus after summing these intervals the number of such exceptional points on any $1/P$-arc is
$$
        \ll L^4\left(Q/L^{40}+H L^4/P\right)
        \ll Q^2/(P L^{10}).
$$
The additive large sieve with local multiplicity now gives $O(Q^2m/L^{10})$ for the sum of squares in this case. This proves (10).

### Applying the large sieve twice

On the ordinary set use (8) at $X=P$, so
$$
        \sum_{\alpha\ \mathrm{ordinary}} |S(\alpha)|^2
             \ll (Q^2/L)m\ll P Q^2/L^2.
$$
The local multiplicity form here and above follows by partitioning the circle into intervals of length comparable to $1/X$ and separating points into $O(M)$ classes with spacing $\gg1/X$, where $M$ is the maximal count in a $1/X$-arc. The same argument applies to the dual large sieve, or one can use Poisson directly below. Replacing $S(h/q)$ by $B_q(h)$ in these bounds and in (10) is harmless because the total squared correction is $O(Q^2(1+m/Q)^2)\ll P^2$.

Let $a_\alpha=(\log q)B_q(h)/(Pq)$. The ordinary and exceptional coefficient sums of squares are respectively
$$
                \ll1/P,\qquad \ll(\log L)^3/(P L).
$$
For each subset $\mathcal G$ the weighted second moment of $\sum_{\alpha\in\mathcal G}a_\alpha e(2n\alpha)$ is at most
$$
 \frac H2
    \sum_{\substack{\alpha,\beta\in\mathcal G\\
                     \|2(\alpha-\beta)\|\le 2/H}}
                             |a_\alpha a_\beta|
 \ll H M_H(\mathcal G)\sum_{\alpha\in\mathcal G}|a_\alpha|^2,
$$
where $M_H$ is the largest count of $\mathcal G$ in any arc of length $2/H$. This follows by Poisson for the triangular transform and $2|uv|\le |u|^2+|v|^2$. There are at most two relevant arcs for each $\alpha$. An occupied arc can be centered at one of its points by doubling its radius. Thus (8) at $X=H$ gives $M_H\ll Q^2/(HL)$ on the ordinary set and $M_H\ll Q^2\log L/(HL)$ on the exceptional set. Adding the two moment bounds with Cauchy gives (7), since $(\log L)^4/L=o(1)$.

## 5. From the second moment to the upper bound

For any block and any integer $N$ we have $|A_Q(N)|\ll1$ by counting integers in progressions and using $\sum_{q\sim Q}\log q\ll Q$. By (5) of the original note and the dual large sieve at the fractions $2h/q$, on every interval of length $H$ in the half-height variable,
$$
       \sum_n |A_Q(2n)|^2 \ll (H+Q^2)L/P .
$$
The same bound holds for the full weighted sum by quadratic decay. The blocks $Q<P/L^{20}$ therefore contribute at most
$$
      O\big(J^3(JH+P^2/L^{40})L/P\big)=o(P/L^{28})
$$
to $V$. In larger blocks we can discard $|2n|>P^{2-\varepsilon/4}$ for this upper bound at a cost of $o(P/L^{28})$, since summing the suprema of $w$ over those intervals gives the extra factor $O(P^{-\varepsilon/4})$.

For the remaining even heights and $Q\ge P/L^{20}$ we claim
$$
                         |A_Q(N)|\ll_\varepsilon 1/L.               \tag{11}
$$
The reference term satisfies this bound by the prime number theorem. At $N=0$ the block vanishes. Otherwise put $B=(P+|N|)/Q$. Then $L^{14}\le B\le P^{1-\varepsilon/8}$ eventually. Write $\ell=N-bq$, where $b$ is odd and $0<|b|\le B$. Put $z=P^{\varepsilon/64}$. The rows with $\ell\le z$ or $\ell\mid N$ cost $O((z+L)L/P)$ since the distinct prime divisors of $|N-\ell|$ have logarithms summing to $O(L)$. Now $(b,N)=1$ since any common prime divides $\ell$.

For each such $b$ the possible $q$ lie in an interval of length at most $6P/B$. Use the block length if $|N|\le2P$ and otherwise use $|b|\ge B/6$. The number of prime pairs $q,N-bq>z$ there is
$$
 \ll_\varepsilon \frac{P}{BL^2}\frac{|Nb|}{\varphi(|Nb|)}
                       +O(z^{2+o(1)}).                             \tag{12}
$$
Here are details. The number of roots of $u(N-bu)$ modulo $p$ is $\rho(p)=1$ for $p\mid Nb$ and 2 otherwise, with $2\mid N$. For squarefree $d$ the count of integers in the root classes is the interval length times $\rho(d)/d$ plus $O(\rho(d))$, where $\rho$ is extended multiplicatively. Apply the [Selberg square from §2](chatgpt-2026-12-20-prescribed-crt.md) with $g(p)=\rho(p)/p$ and $h(p)=g(p)/(1-g(p))$. Its error is $O(\sum_{d\le z^2}^{\rm sf}3^{\omega(d)}\rho(d))=O(z^{2+o(1)})$. Its denominator satisfies
$$
 \sum_{d\le z}^{\rm sf}h(d)\gg\prod_{p\le z^{1/8}}(1-g(p))^{-1}
                    \gg (\log z)^2\,\varphi(|Nb|)/|Nb|.
$$
In the product expansion with weights normalized to sum to one, the expected $\log d$ is at most $2\sum_{p\le z^{1/8}}\log p/p\le(\log z)/4+O(1)$. Hence a fixed proportion remains at $d\le z$. The second inequality follows by comparison with Mertens' product prime by prime. This proves (12).

Finally
$$
  \sum_{\substack{b\le B\\b>0,\ (b,N)=1}}\frac{b}{\varphi(b)}
                       \ll B\frac{\varphi(|N|)}{|N|}.
$$
Expand $b/\varphi(b)=\sum_{d\mid b}\mu^2(d)/\varphi(d)$. For $d\le L^2$ apply the coprime counting argument of §4 with $T=B/d\ge L^{12}$ and modulus $|N|$, for which $\log |N|\le2L$. Sum using $\sum 1/(d\varphi(d))<\infty$. Larger divisors cost $\ll B\sum_{d>L^2}1/(d\varphi(d))\ll B/L$ by $\varphi(d)\gg\sqrt d$. This is admissible by $|N|/\varphi(|N|)\ll\log L$. Both signs of $b$ are covered. The errors in (12) sum to $O(Bz^{2+o(1)})=o(P/L^2)$. Multiplying the prime-pair count by $L/P$ now proves (11).

Combining (7) and (11) and summing geometrically gives the upper bound
$$
 V\ll_\varepsilon J^3\sum_{Q\ge P/L^{20}}\frac{Q^2}{PL^3}
                   +o(P/L^{28})\ll_\varepsilon P/L^{28}.
$$
This proves (A) by (B) and (6).

## 6. A localized replacement with no low heights

Define $a=\lceil P^{5/3}/2\rceil$, $b=\lfloor P^{2-\varepsilon}/2\rfloor$. The exact positive test is
$$
         V_{\rm band}=J^3\sum_Q \sum_{a\le n\le b} A_Q(2n)^4 .
$$
One can use it as stated. To get a short Fourier expression, take $s=\lceil10L\rceil$, $r=\lfloor a/(4s)\rfloor$, $R=2r+1$ and use the discrete convolution
$$
 g=\mathbf1_{[a-sr,b+sr]}*
           \left(R^{-1}\mathbf1_{[-r,r]}\right)^{*s}.
$$
All interval indicators here are on the integers. Then $0\le g\le1$, $g=1$ on $[a,b]$ and the support lies in $[a-2sr,b+2sr]\subset[a/2,b+a/2]$. Thus there is a short transition on each side of the band, and every height $2n\le P$ gets weight exactly zero for large $P$. Set
$$
 V_g=J^3\sum_Q\sum_n g(n)A_Q(2n)^4,\qquad
 G(t)=\left(\sum_{n=a-sr}^{b+sr}e(nt)\right)
       \left(\frac1R\sum_{j=-r}^r e(jt)\right)^s .
$$
With $D,h_v,B_q$ as in the [original formula (1)](chatgpt-2026-12-20-unmasked-quartic.md), define a **different** signed sum
$$
 \mathcal U_{4,g}=J^3\sum_Q
 \sum_{q_1,q_2,q_3,q_4\sim Q}^{\rm distinct}
 \frac{\prod_v\log q_v}{P^4 D}
 \sum_{\substack{P^{\varepsilon/3}<|k|\le D/R\\(k,D)=1}}
     G(k/D)\prod_v B_{q_v}(h_v).
$$
There is no external $H/2$ factor. In the full transform one takes the representatives $|k|<D/2$. For $D/R<|k|<D/2$, the normalized second factor before raising to $s$ has modulus at most $1/(2R\|k/D\|)\le1/2$. The fixed-numerator estimate in §4 of the original note bounds each contribution before $G$ by $O(L^2/P^2)$ per block. Hence the total tail costs
$$
    \ll J^3\sum_Q Q^4 b\,2^{-s} L^2/P^2=o(1)
$$
since $10\log 2>4$. The low modes cost $O(J^4 P^{\varepsilon/3} b L^2/P^2)=o(1)$. Both errors decay faster than any fixed inverse power of $L$. The diagonal proof applies since the support has length $O(b)\ll H$ and every weight is at most one. This gives
$$
            |\mathcal U_{4,g}-V_g|\ll L^{-9}\sqrt{V_g}+L^{-12}.
$$

For an even height in the band, the logarithm identity (3) of the original note is
$$
 \sum_Q A_Q(N)=\log_P N-1-W_1(N,P)+o(1),\qquad
 W_1(N,P)=\frac1P\sum_{\ell\in I}\sum_{\substack{q>P\\q\mid N-\ell}}\log q .
$$
Thus a single failure $W_1=0$ forces $V_g\ge V_{\rm band}\ge16/81-o(1)$ by Hölder. The same lower bound transfers to $\mathcal U_{4,g}$ by absorption. On the support of $g$, $w(2n/H)=1-o(1)$ uniformly, so the upper bound in (A) also bounds $V_g$ up to a constant. The desired $\mathcal U_{4,g}\le .197+o(1)$ remains **open**. Removing the small heights fixes the specific defect proved above. It does not control a single large value of $A_Q$.

### Optional power saving for a shortened modulus range

For an alternative sufficient test keep only moduli up to $P^{1-\delta}$ with $\delta=10^{-6}$, clipping the last block and recomputing $J$. The [terminal sieve, §2](chatgpt-2026-12-20-prescribed-crt.md) applies unchanged from this endpoint to $P$, with total logarithmic length $\delta L$ in place of $.004L$. Its cost is at most $2\delta/(.11)^2+o(1)$. The subtracted reference terms can only reduce the removed excess, and the change of centering costs $o(1)$. One failure would still give
$$
 \mathcal U_{4,g}^{(\delta)}
   \ge (2/3-2\delta/(.11)^2)^4-o(1)
   =(12097/18150)^4-o(1)>.1973-o(1).
$$
This version has the unconditional bound
$$
 V_g^{(\delta)}\ll_\varepsilon
          P^{1-\varepsilon}L^3+P^{1-2\delta}L^2.
$$
Indeed $|A_Q|\ll_\delta1/L$ by Brun–Titchmarsh and $\sum_{q\sim Q}(\log q)/q\ll1$. For the second moment use the dual large sieve on the distinct fractions $2h/q$ and (5) of the original note, giving $O((b+Q^2)L/P)$ per block. Multiply by the squared supremum, sum the geometric $Q^2$ terms and multiply by $J^3$. This power saving still falls short of a constant. A witness for this step means a prime divisor larger than $P$ in some complement. This does not by itself prove Goldbach.

## Checks and sources

Run `python3 scripts/quartic_boundary.py` and `python3 scripts/unmasked_quartic.py` from the repository root. The small parameter examples check finite identities only. They do not realize the asymptotic block cutoffs. Neither the asymptotic result nor the proposed localized bound is certified in Lean.

Classical inputs include Montgomery and Vaughan, [*The large sieve*, Theorems 1–2](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf), and [*Multiplicative Number Theory I*, Corollary 11.21](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf#page=29). The quantitative prime number theorem already suffices for §1. All uses of arithmetic progressions in the lower bound have polylogarithmic moduli.
