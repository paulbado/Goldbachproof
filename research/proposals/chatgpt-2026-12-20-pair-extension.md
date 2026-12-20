# A fourth-moment extension of the first hybrid region

**Scope.** Analytic proposal for review. Uses Poisson summation, oscillatory integral bounds, the Weil–Estermann bound and the lower distribution level in [hybrid pairs](chatgpt-2026-12-19-hybrid-pairs.md), first region. Alternatively that lower level may be taken from the [Dirichlet GRH calculation](chatgpt-2026-12-20-grh-full-pairs.md), §§2–3. The bound falls short of the requested pair constant.

Fix $5/3\le K<2$, $N=P^{K+o(1)}$ even. Write
$$
 h=2-K,\qquad\lambda_0=h/2,\qquad
 \Lambda=\frac{7-3K}{12}=\frac{1+3h}{12}.
$$
For nonnegative continuous $c(u,v)$ supported on a compact subset of
$$
             1/2<u<v<1,\qquad u+v<K,\qquad v>K-1
$$
the proposed estimate is
$$
 \limsup\frac{\log P}P
 \sum_{\substack{p\le P\\p\ {\rm prime}}}
 \sum_{\substack{r<q\ {\rm primes}\\rq\mid N-p}}
 c(\log_P r,\log_P q)
 \ \le\ \frac{24}{7-3K}\iint c(u,v)\frac{du\,dv}{uv}.
 \tag{1}
$$
At $K=5/3$ this gives the previous multiplier $12$. For $K>5/3$ it improves $2/\lambda_0$. For instance at $K=1.9$ the multiplier decreases from $40$ to $240/13$ on this region. A separate full-region bound can handle $v\le K-1$ and the trimming of the boundary.

## 1. The remainder estimate

For $K>5/3$ fix $\lambda_0<\lambda<\Lambda$. Take $X=P^{v+o(1)}$, $Y=N/X$, $T=N/P$ and
$$
 L=X/T=P^{x+o(1)},\qquad M=Y/T=P^{y+o(1)},
 \qquad x=v-K+1,\quad y=1-v.
$$
Both $x,y$ are positive and $x+y=h$. Choose $\rho>0$ sufficiently small in terms of the fixed margins in $x,y,h,\Lambda-\lambda$ and fix $0<\epsilon<\rho$ arbitrarily small. For squarefree $d$ put $d_s=\prod_{p\mid d,\,p\le P^\epsilon}p$.

Let $A,C$ be dyadic parameters with $A\le P^\rho$ and $P^{\lambda_0-\rho}/4\le AC\le P^\lambda$. Take $a\asymp A$ squarefree with all factors at most $P^\epsilon$, $c\asymp C$ squarefree with all factors above $P^\epsilon$ and $(ac,N)=1$. Coefficients $u_q,v_m,z_{a,c}$ are arbitrary of size $P^{o(1)}$. In particular $z_{a,c}$ need not factor. For a fixed smooth compactly supported function $W$, some $\kappa>0$ gives
$$
 S=\sum_{q\asymp X,m\asymp Y}u_q v_m W((qm-N)/P)
    \sum_a\mathbf1_{a\mid qm-N}\sum_c z_{a,c}
            (\mathbf1_{c\mid qm-N}-1/c)
       \ll P^{1-\kappa}.
 \tag{2}
$$
Dyadic supports may be enlarged by fixed factors. For $\gamma=\log_P C$,
$$
                 h/2-2\rho-o(1)\le\gamma\le\lambda.
 \tag{3}
$$

### Reduction to rectangles

Set $Z_a(I)=\sum_c z_{a,c}(\mathbf1_{c\mid I}-1/c)$. For $0<|I|\ll P$ this is $P^{o(1)}$ by the divisor bound. Temporarily put $Z_a(0)=0$ at cost $O(AC P^{o(1)})$ in (2). Insert
$$
 1=\int_{\mathbb R} U(T\log(q/X)-s)V(T\log(m/Y)+s)\,ds
$$
on the window, with $U,V$ smooth and compactly supported, $\int U=1$, $V=1$ on $-\mathrm{supp}(U)+[-C_W,C_W]$ and $C_W$ bounding $|T\log(qm/N)|$ there. Include smooth dyadic cutoffs equal to one on the supports. At fixed $s$ form a matrix $J_s$ with rows $(q,a)$ and columns $m$, entries the smooth factors including $W$ times $\mathbf1_{a\mid qm-N}Z_a(qm-N)$. The supported vector norms squared are $O(LA P^{o(1)})$ and $O(MP^{o(1)})$. The $s$ range has length $O(T)$. Hölder and the fourth Schatten norm give, for the modified sum,
$$
 |S|^4\ll P^{o(1)}T^3(LAM)^2\mathcal T,\qquad
 \mathcal T=\int\mathrm{tr}((J_sJ_s^*)^2)\,ds .
$$
As $TLM=P$ it suffices to save a power on $\mathcal T_0=P LM/A^2$.

Expand using $q_i=q+i\eta$, $m_j=m+j\nu$, $I_{ij}=q_i m_j-N$, $i,j\in\{0,1\}$ and row variables $a_i$. Each edge carries $Z_{a_i}(I_{ij})$ or its conjugate and requires $a_i\mid I_{ij}$. The shifts have sizes $O(L),O(M)$. Integrating the cutoffs in $s$ gives a smooth function
$$
 \Psi(q/X,(qm-N)/P,\eta/L,\nu/M)
$$
with fixed compact support, first coordinate bounded away from zero and fixed derivatives bounded uniformly. Indeed shift the integration variable by $T\log(q/X)$ and use $m/Y=(1+(qm-N)/(PT))/(q/X)$.

There are $O(P)$ base points by the window lengths. If either shift vanishes the nonzero edges bound the choices of $a_i$ by $P^{o(1)}$, so these terms cost $P^{1+o(1)}(L+M)$, negligible for $2\rho<\min(x,y)$. For nonzero shifts restore the actual $Z_a(0)$. Rectangles with any $I_{ij}=0$ have $O(P^{o(1)}LM)$ possible positions by the divisor bound on $N$. Even with all absolute coefficient sums, their ratio to $\mathcal T_0$ is $\ll P^{-1+o(1)}A^4 C^4\ll P^{-1+4\lambda+o(1)}$. This also permits deleting or restoring these rectangles in subsums below.

Put $g=(a_0,a_1)$, $H_0=a_0a_1/g$. Invertibility of the products modulo $a_i$ forces $g\mid\eta$, $H_0\mid\nu$. Conversely, with these restrictions one needs $qm\equiv N\bmod a_0$ and $(q+\eta)m\equiv N\bmod a_1/g$. The shift lengths in multiples of their steps are
$$
                Y_1=L/g,\qquad Y_2=M/H_0 .
$$
For fixed $g$ the number of ordered pairs $a_0,a_1$ is $O(A^2/g^2)$. Thus an estimate $O(PY_1Y_2/H_0)$ per pair sums to $O(\mathcal T_0\log(2P))$. It suffices to save a power relative to this estimate.

### Completion at fixed shifts

Extend $H_0$ to a squarefree modulus $H$ by adding primes coprime to $NH_0$, each imposing one translated hyperbola $(q+i\eta)(m+j\nu)\equiv N$. The CRT chooses $I,J\bmod H$ from the local choices of $i,j$. Two-dimensional Poisson summation gives at frequency $(k,l)$ the finite transform, up to signs,
$$
 H^{-2} S(k,lN;H)e((k\eta I+l\nu J)/H),
 \tag{4}
$$
where $S$ is the Kloosterman sum and $e(z)=\exp(2\pi\mathrm i z)$. Its absolute value is $\ll P^{o(1)}H^{-3/2}(k,l,H)^{1/2}$ by Weil–Estermann. The zero mode has density $\varphi(H)/H^2$. In the real integral write $z=q/X,\ w=(qm-N)/P$, giving amplitude $P\Psi(z,w,\eta/L,\nu/M)/z$ and phase
$$
                 -kXz/H-lY(1+w/T)/(Hz).
$$
Here $H\ll A^2 C^4\ll P^{4\lambda}$ and $4\lambda<2/3\le K-1<\min(v,K-v)$. Frequencies with just one nonzero coordinate or $|k|X,|l|Y$ not comparable up to a sufficiently large constant give arbitrary savings by integration by parts in $z$. Integration by parts in $w$ permits truncation at $|l|\le P^\xi H/M$ for any sufficiently small fixed $\xi>0$. Group the remaining frequencies dyadically by
$$
 |k|\asymp r K_1,\quad |l|\asymp r K_2,\qquad
 K_1=H/L,\quad K_2=H/M,\quad r\ll P^\xi .
$$
Each nonempty dyad has $rK_j\gg1$. The integral and its fixed derivatives in the scaled shifts cost $O(P/\sqrt{rT})$ by the second derivative test in $z$. For each dyad the sum of $(k,l,H)^{1/2}$ is $\ll P^{o(1)}r^2K_1K_2$, by summing over common divisors. For fixed shifts the nonzero modes in the dyad therefore cost at most
$$
 \frac PH P^{o(1)} r^{3/2}\frac{H^{3/2}T^{3/2}}N .
 \tag{5}
$$
Since $T^{3/2}/N=P^{-(1+h)/2+o(1)}$, this saves a power for $H\ll H_0 C^2$, as $3\Lambda-(1+h)/2=(h-1)/4<0$. Throughout, $\rho,\xi$ are small enough that the losses $P^{O(\rho+\xi)}$ on these strict exponent inequalities are harmless.

### Repeated primes among the four marks

Expand the four sums over $c_{ij}$. Terms having a prime $f>P^\epsilon$ common to two marks save a power using absolute values. At nonzero $I$ the sum over $c$ of $\mathbf1_{c\mid I}+1/c$ is $P^{o(1)}$. If one of the two conditions is a centering term, the sum of $1/c$ over $f\mid c$ costs $O(1/f)$ for each prime divisor of the other nonzero edge. With two centering terms use $\sum_{f>P^\epsilon}f^{-2}$. Count unmarked points using (5) at $H_0$, including the zero mode. For upper counts one may replace the smooth weight by a fixed positive smooth majorant.

For two actual divisibilities, adjacent edges force $f$ to divide a shift. If $f$ divides either shift, its coprimality to both shift steps gives a factor $O(1/f)$ in the count of nonzero shifts. Retain one condition at $f$ and use (5) at $H_0 f$, costing $O(P/(H_0f))$ per shift. In the remaining case the edges are opposite and the shifts are units at $f$. The two translated hyperbolas meet in at most two points modulo $f$ by eliminating one variable using their difference. The finite transform is now bounded by
$$
 2P^{o(1)} H_0^{-3/2} f^{-2}(k,l,H_0)^{1/2}.
$$
The zero mode costs $O(P/(H_0 f^2))$ and the nonzero modes cost at most that order times $P^{O(\xi)+o(1)}H_0^{3/2} f^2 T^{3/2}/N$, saving a power since $2\Lambda<(1+h)/2$. Summing $f^{-2}$ concludes this case. All power savings coming only from $P^{-\epsilon}$ here and in the zero modes below use the exact shift and outer counts, with no $P^{O(\rho)}$ loss.

### Disjoint marks and summation over shifts

For pairwise coprime $c_{ij}$ expand the four centered factors, denoting the set of retained congruences by $E$. Use $H=H_0\prod_{ij\in E}c_{ij}$. The zero modes combine into the integral times
$$
    \frac{\varphi(H_0)}{H_0^2}
    \prod_{ij}\left(\frac{\varphi(c_{ij})}{c_{ij}^2}-\frac1{c_{ij}}\right).
$$
Every bracket is $O_\epsilon(P^{-\epsilon}/c_{ij})$, since $C$ tends to infinity as a power. Reciprocal sums over each dyad cost $O(1)$. The same summation applies to errors relative to $PY_1Y_2/H$, including reciprocal weights for omitted marks. The case $|E|\le2$ follows from (5).

For the other cases, (4) has additive characters in the two shift parameters $\eta/g,\nu/H_0$. Their reduced denominators before multiplication by $k,l$ are
$$
 R_1=(a_1/g)\prod_{(1,j)\in E}c_{1j},\qquad
 R_2=\prod_{(i,1)\in E}c_{i1}.
$$
Indeed the CRT entries equal one on the indicated factors and zero elsewhere after cancellation by the shift steps. Partial summation against the integral, using its uniform scaled derivative bounds and splitting at zero, replaces the trivial counts $Y_j$ by a constant times
$$
 B_j(w)=\min(Y_j,1/\|w\theta_j/R_j\|), \qquad(\theta_j,R_j)=1,
$$
on either or both sides, with $w=k,l$ respectively. For either side, complete periods give
$$
 \sum_{|w|\asymp Z} B_j(w)
      \ll P^{o(1)} (Z+ZY_j/R_j+R_j).
 \tag{6}
$$
For the final incomplete period enlarge positive and negative frequency ranges to start at one in absolute value, so there is no zero residue in the incomplete part.

Order the sides so that their exponents are $x_1=\max(x,y), x_2=\min(x,y)$, permuting all associated lengths, steps and frequencies. Thus $Y_j=P^{x_j+O(\rho)+o(1)}$, $K_j=H P^{-x_j+o(1)}$. Put the entire common-divisor weight on side two by $(k,l,H)^{1/2}\le(w_2,H)^{1/2}$, where $w_2$ is its frequency.

If $|E|=3$, sum over the longer side only. Then $R_1=P^{e\gamma+O(\rho)+o(1)}$ with $e=1$ or $2$ and $H=P^{3\gamma+O(\rho)+o(1)}$. Divide (6) by $ZY_1$ for $Z\asymp r K_1$. As $x_1\ge h/2$ and $\gamma\ge h/2-2\rho-o(1)$, the ratio is
$$
   \ll P^{-h/2+O(\rho)+o(1)}(1+r^{-1}).
$$
The average of $(w_2,H)^{1/2}$ is $P^{o(1)}$ by divisor summation. The $r^{-1}$ costs no power by the factor $r^{3/2}$ in (5). The resulting exponent is at most
$$
       \frac92\Lambda-(1+h)/2-h/2+O(\rho+\xi)+o(1)
           =(h-1)/8+O(\rho+\xi)+o(1)<0.
$$

If $|E|=4$, then $R_j=P^{2\gamma+O(\rho)+o(1)}$ and $H=P^{4\gamma+O(\rho)+o(1)}$. On side one, (6) costs $P^{O(\rho+\xi)+o(1)} K_1$ since $x_1\le h\le2\gamma+4\rho+o(1)$. On side two set $Z\asymp rK_2$. We claim
$$
 \sum_{|w|\asymp Z}(w,H)^{1/2} B_2(w)
 \ll P^{O(\rho)+o(1)}
       \left(Z+(R_2 Z Y_2)^{1/2}\right)
 \ll P^{O(\rho+\xi)+o(1)}r^{1/2}K_2.
 \tag{7}
$$
For the first inequality majorize the gcd weight by the sum of $d^{1/2}$ over divisors $d\mid H$ dividing $w$. On multiples of $d$ the period is $R'=R_2/(R_2,d)$. Full periods cost, after multiplying by $d^{1/2}$,
$$
 \ll Z\log(2R_2)+ZY_2(R_2,d)/(R_2\sqrt d)
 \ll ZP^{O(\rho)+o(1)},
$$
because $(R_2,d)\le\sqrt{R_2 d}$ and $x_2\le h/2\le\gamma+2\rho+o(1)$. The incomplete period costs
$$
 \ll \sqrt d\min(R_2\log(2R_2),ZY_2/d)
 \ll P^{o(1)}(R_2 Z Y_2)^{1/2}.
$$
This proves the first inequality of (7). The second uses $R_2Y_2/K_2\le P^{O(\rho)+o(1)}$ by the same inequality on $x_2$.

The factor $r^{1/2}$ in (7) cancels the stationary-phase cost $r^{-1/2}$. Relative to $P Y_1Y_2/H$ the error for these four congruences is
$$
 \ll P^{O(\rho+\xi)+o(1)}
           \frac{H^{3/2}T^{3/2}}{N Y_1Y_2}
 \le P^{6\lambda-(1+h)/2-h+O(\rho+\xi)+o(1)}.
$$
This saves a power by $6\Lambda=(1+3h)/2$ and the strict level loss. Choose $\rho,\xi$ sufficiently small first. Summing the reciprocal costs and the outer counts proves the trace saving, hence (2).

## 2. From the remainder to a prime upper bound

Use a fixed rectangular box of the stated interior region. Here $W$ is a nonnegative smooth majorant of $\mathbf1_{[-1,0]}$ with integral arbitrarily close to one, as the argument of $W$ in (2) is $(qm-N)/P$. Write $\mathcal A_d$ for the count of the products $bqr$ in the smooth window, with $(bqr,N)=1$ and $bqr\equiv N\bmod d$. The same argument allows the auxiliary prime mark of [hybrid pairs](chatgpt-2026-12-19-hybrid-pairs.md), counting products $bfqr$ instead. We need the lower-level estimate, for each fixed $D>0$,
$$
 \sum_{d\le P^{\lambda_0-\rho},(d,N)=1}
       |\mathcal A_d-\mathscr X/d|\ll_D P(\log P)^{-D}.
 \tag{8}
$$
Here $\mathscr X=P(\int W)(\varphi(N)/N)\sum_{(j,N)=1}a_j/j$ with $a_j$ counting the marked or unmarked labels $j=fqr$ or $j=qr$ in a dyadic block. Use (8) from the first region of the hybrid note with an auxiliary mark, or under GRH directly without the mark. In the second version take $\mathscr X$ to be the continuous main numerator in §3 of the GRH calculation. All cofactors are above a fixed power of $P$ on these boxes. The continuous version gives the same final integral bound. All dyadic block decompositions cost only logarithmic factors.

With $m=br$ or $m=bfr$ the coefficients of $m$ are divisor-bounded and the coprimality with $N$ splits between $q,m$. Any auxiliary smooth cutoff in $b$ equal to one on the window can be left out. Thus (2), choosing $z_{a,c}$ to be the phase giving an absolute value and zero on unwanted pairs, implies
$$
 \sum_{\substack{P^{\lambda_0-\rho}<d\le P^\lambda\\
       \mu^2(d)=1,\ (d,N)=1,\ d_s\le P^\rho}}
 \left|\mathcal A_d-\frac{\mathcal A_{d_s}}{d/d_s}\right|
       \ll P^{1-\kappa/2}.
$$
The lower-level part is within (8) since $\rho<\lambda_0/2$. Summing $1/c$ costs at most $O(\log P)$, so (8) holds through $P^\lambda$ on these restricted squarefree moduli.

For clarity put $z=P^{\lambda/2}$. In the upper Selberg square of the hybrid note keep
$$
 \mathcal H=\{j\le z:\ \mu^2(j)=1,\ (j,N)=1,\ j_s\le P^{\rho/2}\},
 \qquad G_*=\sum_{j\in\mathcal H}1/\varphi(j).
$$
The square
$$
 \left(\frac1{G_*}\sum_{j\in\mathcal H}
       \frac{\prod_{p\mid j}(1-p\mathbf1_{p\mid N-bqr})}{\varphi(j)}
       \right)^2
$$
equals one on prime differences above $z$. Insert $f$ into the product $bqr$ in the marked version. Its model expectation at independent local densities $1/p$ is $1/G_*$ by orthogonality. Every modulus after expansion satisfies $d_s\le P^\rho$. The coefficient bounds of the hybrid note apply unchanged by absolute majorization. Explicitly the absolute coefficient of $\mathbf1_{d\mid N-bqr}$ before squaring is at most $d/\varphi(d)$, by factoring out $d$ and using that $\mathcal H$ is closed under taking divisors. After squaring use $O(3^{\omega(d)}\log^2 P)$. Cauchy–Schwarz as in the hybrid note absorbs these factors by (8) and $|\mathcal A_d-\mathscr X/d|\ll P/d$.

For the full sum $G$ without the smooth-part restriction,
$$
 \frac{G-G_*}{G}
 \le \frac{2}{\rho\log P}
       \sum_{p\le P^\epsilon}\frac{\log p}{p-1}
 \le \frac{2\epsilon}{\rho}+o(1).
$$
Indeed charge the missing terms by $2\log(j_s)/(\rho\log P)$ and use the full sum to bound the contribution after removing $p$. Also $G\ge(\varphi(N)/N)\log z$ by grouping the harmonic sum according to the squarefree radical. Consequently the prime multiplier is at most $2/(\lambda(1-2\epsilon/\rho))$ in the limit. Small prime differences cost $O(z)$ on the box by bounded multiplicities. Apply the same box summation and, if used, auxiliary-mark removal as in the hybrid note. Send $P\to\infty$ first, then $\epsilon\downarrow0$ at fixed $\rho$, and finally $\lambda\uparrow\Lambda$. This proves (1) with the stated analytic inputs. At the endpoint $K=5/3$ the lower-level argument alone suffices.

## 3. A strict local gain even at the critical endpoint

This optional refinement uses the same proof. For numerical constants at the endpoint see also the [specialized computation](chatgpt-2026-12-20-pair-selberg.md). For a compact prime box write $x=\max(v-K+1,1-v)$, $y=\min(v-K+1,1-v)$ and take fixed
$$
 0<s_0<s_1<y/2,\qquad
 \Lambda<\lambda'<\Lambda+s_0/6.
$$
Take the constants with strict margins on the entire box. In this section the higher level concerns squarefree moduli with a prime divisor in $(P^{s_0},P^{s_1}]$, which will be called a mark. The previous level remains available on all the permitted moduli without a mark. Use the previous level at $\Lambda-\delta$ with a fixed sufficiently small loss $\delta>0$. At $K=5/3$ take (8) alone with a loss smaller than $\delta$. Choose $\rho$ sufficiently small after $\delta$ and $\epsilon$ sufficiently small after $\rho$.

For $P^{\Lambda-\delta}<d\le P^{\lambda'}$, $d_s\le P^\rho$ and a mark $p$ of $d$, write $a=p d_s$, $c=d/a$, choosing for instance the largest mark. Then $c$ has all factors above $P^\epsilon$. For a dyad set $\alpha=\log_P A$, $\gamma=\log_P C$, $\beta=\alpha+\gamma$. Up to $o(1)$,
$$
 s_0\le\alpha\le s_1+\rho<y/2,\qquad
 \Lambda-\delta\le\beta\le\lambda'.
$$
Since $a$ and $c$ can have prime factors in common across different terms, color each prime independently in two colors. Require the factors of $a$ and $c$ to have their respective colors and compensate by $2^{\omega(ac)}=P^{o(1)}$. Taking expectations restores exactly the original sum because each $d$ is squarefree. The choice of the mark and the absolute-value phases may be encoded in $z_{a,c}$.

Place $a$ on the side with exponent $x$ by transposing $q,m$ if necessary. The following checks show (2) on these dyads. Rectangles with a vanishing shift cost $O(P^{1+o(1)}(L+M))$, negligible since $2\alpha<y$. After restoration of zero products their relative cost is $P^{4\beta-1+o(1)}=o(1)$ with power saving. The largest completion modulus has exponent $4\beta-2\alpha\le4\Lambda-4s_0/3<2/3$. For two or fewer retained marks the relative exponent in (5) is at most $3\lambda'-(1+h)/2<0$. For opposite coincident primes the extra test is $3\alpha+2\gamma=2\beta+\alpha<(1+h)/2$, since $\alpha<h/4$, $h\le1/3$ and $\lambda'<\Lambda+h/24$. The other shared-prime cases are unchanged.

Write $b=\log_P g\in[0,\alpha]+o(1)$. The two shift exponents are $x-b$ and $y-2\alpha+b$. For three retained marks the first CRT denominator has exponent $\alpha-b+e\gamma$, where $e=1$ or $2$. The exponent of $K_1Y_1/R_1$ is $\alpha-b+(3-e)\gamma$. Thus the geometric saving on the first side in (6) is at least $h/2-\alpha-\delta+o(1)$ up to the factor $1+r^{-1}$. The resulting exponent, ignoring arbitrarily small losses, is at most
$$
 (9/2)\lambda'-(1+h)/2-h/2-\alpha/2
 \le (h-1)/8+\alpha/4<0.
$$

For four retained marks, the two CRT exponents are $\alpha-b+2\gamma,2\gamma$. The long-side inequalities $Y_1\ll R_1$, $R_1\ll K_1$ follow from $x\le2\beta-\alpha$ with slack because $y>2\alpha$ and $2\beta\ge h-2\delta$. The short-side comparisons $Y_2\le R_2^{1/2}P^{O(\delta)+o(1)}$, $R_2Y_2\le K_2 P^{O(\delta)+o(1)}$ follow from $y\le\beta+\delta$ and $b\le\alpha+o(1)$. Thus (7) still holds with losses $P^{O(\delta+\xi)+o(1)}$. Relative to $P Y_1Y_2/H$ the final exponent is at most
$$
 6\lambda'-\alpha-(1+3h)/2+O(\delta+\xi)+o(1)<0
$$
for sufficiently small $\delta,\xi$. This proves (2) with a power saving and gives the corresponding absolute remainder by the same phase choice as before. The lower-level moduli $a$ have exponent below $y/2\le h/4$, so (8) applies there.

For the upper square keep all previous terms up to exponent $Z_0=(\Lambda-\delta)/2$. Add terms up to $Z_1=\lambda'/2$ carrying at least one mark. Require the same smooth-part restriction $j_s\le P^{\rho/2}$ throughout. Any divisor $d$ above $P^{2Z_0}$ arising from the square must contain a mark, since at least one of $j,j'$ exceeds $P^{Z_0}$ and omitting its mark would give $d\le P^{2Z_1-s_0}<P^{2Z_0}$. The remainders are thus controlled. This support need not be closed under divisors. Bound coefficients by the unrestricted harmonic sum divided by the retained sum, a bounded factor, and use the same Cauchy–Schwarz argument.

For completeness the full harmonic mass through $P^w$ is $(w+o(1))D_N$ uniformly on $0\le w\le1$, with $D_N=(\varphi(N)/N)\log P$. The lower bound follows by grouping radicals. For the upper bound multiply by $\sum_{j\mid\operatorname{rad}N,\,j\le P^\eta}1/\varphi(j)$ and compare to the unrestricted mass through $P^{w+\eta}$. This factor is $(1-o(1))N/\varphi(N)$ because the expected $\log j$ in the full divisor sum is $\sum_{p\mid N}(\log p)/p=O(\log\log P)$. The unrestricted mass is $\log(P^{w+\eta})+O(1)$ by convolving $1/n$ with the coefficients of $\prod_p(1+(p^{-s}-p^{-2s})/(p(p-1)))$. Let $\eta$ tend to zero.

We have $s_1<y/2\le h/4\le\Lambda/2$, so $s_1<Z_0$ for sufficiently small $\delta$. In the extra slice the harmonic mass counted with multiplicity of marks is
$$
 ((Z_1-Z_0)\log(s_1/s_0)+o(1))D_N.
$$
Indeed remove each prime, apply the uniform estimate over the translated exponent interval, and sum its weight $1/(p-1)$ by Mertens. Excluding repeated factors or primes dividing $N$ costs $o(D_N)$, since marks exceed $P^{s_0}$. The multiplicity is at most $Z_1/s_0$, while the smooth-part loss on the whole support is $O((\epsilon/\rho)D_N)$ as before. Sending $P$ to infinity and then $\epsilon$ to zero, the multiplier is at most
$$
 \left(Z_0+(Z_1-Z_0)\frac{s_0}{Z_1}\log(s_1/s_0)\right)^{-1}.
$$
For fixed $s_0,s_1,\lambda'$ and sufficiently small $\delta$ this is strictly less than $2/\Lambda$. The gain can shrink as the box approaches the boundary.
