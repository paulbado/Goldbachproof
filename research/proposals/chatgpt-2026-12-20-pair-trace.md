# A fourth-moment estimate on a short product window

Analytic proposal for audit, 20 December 2026. This is a remainder estimate for a restricted class of sieve weights. Its [Selberg application](chatgpt-2026-12-20-pair-selberg.md) gives local constants at the critical height. A [separate extension](chatgpt-2026-12-20-pair-extension.md) concerns other heights.

## Statement

Let $N\asymp P^{5/3}$ be an integer, $T=N/P$, $X=P^v$, $Y=N/X$, $L=X/T$, $M=Y/T$. Write $\ell=v-2/3$, $n=1-v$, so $L\asymp P^\ell$, $M=P^n$, $LM\asymp P^{1/3}$. Suppose $2/3<v<1$. Let $A=P^\alpha,B=P^\beta,C=P^\gamma$, with each exponent positive, and put $\sigma=\alpha+\beta$, $\lambda=\sigma+\gamma$. Assume
$$
 \begin{aligned}
 \alpha+2\beta&<\ell, & 2\alpha+\beta&<n,\\
 4(\ell-\beta)&<3(\alpha+2\gamma),&
 4(n-\alpha)&<3(\beta+2\gamma),\\
 3\lambda-\sigma&<4/9,&6\lambda-\sigma&<1 .
 \end{aligned}                                                     \tag{1}
$$
These hold for $|v-5/6|\le.01$, $\alpha=\beta=.05$, $\gamma=.074$. The total exponent $.174$ exceeds $1/6$. Also at $v=5/6$, $\alpha=\beta=.055$, $\gamma=.074$ give exponent $.184$.

Let $a,b,c$ vary in dyads $A,B,C$, restricted to $\mu^2(abc)=1$ and $(abc,N)=1$. Assume $P^-(c)>P^\epsilon$ for fixed $\epsilon>0$. All five weights below are arbitrary complex coefficients of size $P^{o(1)}$. Let $W$ be smooth with fixed compact support on the real line. With fixed positive slack in (1), there is $\kappa>0$ such that
$$
 \sum_{q\asymp X,m\asymp Y}u_q v_m W((qm-N)/P)
 \sum_{a,b,c} x_a y_b z_c
 \mathbf1_{qm\equiv N\pmod{ab}}
 \left(\mathbf1_{qm\equiv N\pmod c}-\frac1c\right)
       \ll P^{1-\kappa}.                                            \tag{2}
$$
No primality is needed for $q,m$. The formula is unchanged if $W$ has a fixed multiplicative smooth cutoff on $q/X$ or $m/Y$. When the lower-level remainder on $ab$ is available, this replaces a level $ab$ by $abc$ for the displayed product weights.

## 1. Localization and the fourth moment

We can delete $qm=N$ at negligible cost by the divisor bound and $ABC\ll P^{.19}$. To separate the coprimality conditions color each prime independently in three colors with equal probabilities. Require the primes in $a,b,c$ to have their respective colors, restrict to squarefree variables prime to $N$ and multiply each weight by $3^{\omega(\cdot)}=P^{o(1)}$. Taking expectations gives the original sum, so work with disjoint prime supports for the three variables. Write
$$
 Z(i)=\sum_c z_c(\mathbf1_{c\mid i}-1/c).
$$
For $i\ne0$ in the range at hand $|Z(i)|\le P^{o(1)}$. Temporarily set $Z(0)=0$.

Take a real smooth compactly supported function $U$ of integral one, and $V$ smooth and compactly supported, equal to one whenever $x$ belongs to $-\operatorname{supp}(U)+[-C_W,C_W]$, where $C_W$ bounds $|T\log(qm/N)|$ on the window. Insert
$$
 1=\int_{\mathbb R} U(T\log(q/X)-s)V(T\log(m/Y)+s)\,ds
$$
on the support. Include fixed smooth dyadic cutoffs on both variables, equal to one on the coefficient supports. For each $s$ consider a matrix $J_s$ with rows $(q,a)$, columns $(m,b)$ and entries the smooth cutoffs times
$$
 W((qm-N)/P)\,\mathbf1_{ab\mid qm-N} Z(qm-N).
$$
The integer rows and columns run over the expanded supports, with the two dyadic coefficients extended by zero as needed. The row and column vectors have squared norms $\ll LA P^{o(1)}$ and $\ll MB P^{o(1)}$, since each window has widths $O(L),O(M)$. The set of $s$ has length $O(T)$. By Hölder and the operator norm bounded by the fourth Schatten norm,
$$
 |S|^4\ll P^{o(1)}T^3(LAMB)^2\,\mathcal T,\qquad
 \mathcal T=\int\operatorname{tr}((J_s J_s^*)^2)\,ds.
$$
It suffices to bound $\mathcal T$ by $P^{-\delta}\mathcal T_0$ for some $\delta>0$, where
$$
                       \mathcal T_0=P LM/(AB)^2,
$$
since $TLM=P$. In the expansion there are two rows $(q_i,a_i)$ and two columns $(m_j,b_j)$, $i,j\in\{0,1\}$. Write $q_0=q,q_1=q+\eta$, $m_0=m,m_1=m+\delta'$ and $I_{ij}=q_i m_j-N$. The conditions are $a_i b_j\mid I_{ij}$, and each edge contributes $Z(I_{ij})$ or its conjugate. The shifts satisfy $|\eta|\ll L,|\delta'|\ll M$.

After integrating in $s$ the cutoff product is a smooth function
$$
 \Psi(q/X,(qm-N)/P,\eta/L,\delta'/M)
$$
on a fixed compact set with first coordinate bounded away from zero and all fixed derivatives uniformly bounded. Indeed change $s$ to $s-T\log(q/X)$ and use $m/Y=(1+(qm-N)/(PT))/(q/X)$. The shifted product windows are smooth in the scaled variables.

When $\eta=0$ there are $O(P)$ base points $(q,m)$. For $I_{00}\ne0$ there are $P^{o(1)}$ choices for $a_0,a_1,b_0$ and then $\delta'$ is a multiple of $a_0$ since $(q,a_0)=1$. For $I_{01}\ne0$ the other choices are divisor-bounded. This costs $P^{1+o(1)}M/A=o(\mathcal T_0)$ with power saving by $\alpha+2\beta<\ell$. The other diagonal costs $P^{1+o(1)}L/B$ by $2\alpha+\beta<n$. From now on both shifts are nonzero. We may restore the true $Z(0)$ on these off-diagonal terms before expansion. At least one equality $q_i m_j=N$ gives at most $P^{o(1)}LM$ rectangles, each with at most $(ABC)^2 C^2 P^{o(1)}$ choices after taking absolute values. Their ratio to $\mathcal T_0$ is $\ll P^{-1+4\lambda+o(1)}$. This also permits deleting such terms in any subsum later.

## 2. Local conditions and a completion bound

Set
$$
 g=(a_0,a_1),\quad h=(b_0,b_1),\quad
 H_0=\frac{a_0a_1 b_0 b_1}{gh},\qquad
 s_1=\frac{b_0b_1g}h,\quad s_2=\frac{a_0a_1 h}g .
$$
Since the four products are units at their respective moduli, $s_1\mid\eta$ and $s_2\mid\delta'$. In particular $s_1\ll L,s_2\ll M$ or there are no terms. There are $O(LM/(AB)^2)$ such nonzero shift pairs. At each prime of $H_0$ there is just one local condition of the form $(q+i\eta)(m+j\delta')\equiv N$. For primes in $a_0$ take $(i,j)=(0,0)$, in $a_1/g$ take $(1,0)$, in $b_0$ take $(0,0)$ and in $b_1/h$ take $(0,1)$. This convention works also at common factors by the shift restrictions.

Write $e(z)=\exp(2\pi\mathrm i z)$. We record a uniform Poisson estimate. Extend $H_0$ by squarefree factors coprime to $H_0 N$ to a modulus $H$, with one such translated hyperbola at each new prime as well. For fixed shifts sum $\Psi$ over $(q,m)$ satisfying these congruences. The zero frequency gives $\varphi(H)/H^2$ times the integral. At frequency $(k,l)$ the normalized finite transform is, up to a sign convention,
$$
 H^{-2} S(k,lN;H)\,e((k\eta I+l\delta'J)/H),                         \tag{3}
$$
where $I,J$ are the CRT residues of $i,j$ and $S$ denotes a classical Kloosterman sum. Its absolute value is at most $P^{o(1)}H^{-3/2}(k,l,H)^{1/2}$ by Weil–Estermann. The integral transform has phase
$$
                -kXz/H-lY(1+w/T)/(Hz)
$$
and smooth amplitude $P\Psi(z,w,\eta/L,\delta'/M)/z$. Write $K_1=H/L,K_2=H/M$. We use $H\ll P^{2\sigma+4\gamma}<\min(X,Y)P^{-c_0}$ where needed. For (1) this last inequality follows from $2\sigma+4\gamma=4\lambda-2\sigma<2/3$. Terms with $k=0$ or $l=0$ alone, or $|k|X,|l|Y$ not comparable with a sufficiently large comparison constant, give arbitrary savings by integration by parts in $z$. Integration in $w$ allows truncation at $|l|\le P^\xi K_2$ for arbitrarily small fixed $\xi>0$. Group the remaining frequencies by $|k|\asymp r K_1, |l|\asymp r K_2$ with $r\ll P^\xi$. The integral and its fixed scaled derivatives in both shifts cost $O(P/\sqrt{rT})$ by the second derivative bound in $z$. The dyad is empty unless both indicated lengths are $\gg1$. Elementary divisor expansion gives
$$
       \sum_{k,l}(k,l,H)^{1/2}\ll P^{o(1)}r^2 K_1 K_2
$$
on the dyad. Thus for fixed shifts the nonzero frequencies cost at most
$$
  \frac PH P^{O(\xi)+o(1)}
            \frac{H^{3/2}T^{3/2}}N .                               \tag{4}
$$
In particular when $H\ll (AB)^2 C^3$, the ratio in (4) saves a power by $3\lambda-\sigma<4/9$.

For summations below, for fixed $g,h$ there are $O((AB)^2/(gh))$ choices of the outer moduli. Multiplying by $LM/(AB)^2$ and $P/H_0$ gives $O(\mathcal T_0)$. Use dyads for $g,h$, with the same conclusion on each dyad, since on $g\asymp G,h\asymp H'$ the choice bound is $O((AB)^2/(GH'))$ by summing the divisibility bounds $O((AB)^2/(g^2h^2))$.

## 3. Shared primes in two of the four c variables

We show that terms where two $c_{ij}$ share a prime cost $O(P^{-c_1}\mathcal T_0)$ for some $c_1>0$. Use absolute values here and the $P^{o(1)}$ bound for the sum over $c$ of $\mathbf1_{c\mid I}+1/c$ at each nonzero $I$. A factor $f>P^\epsilon$ occurring in two real divisibility conditions divides both corresponding $I$'s. If one of the conditions is a centering term, summing $1/c$ over $f\mid c$ costs $O(1/f)$ for each prime divisor $f$ of the other nonzero $I$, a power saving. If both are centering terms, the bound $\sum_{f>P^\epsilon}O(1/f^2)$ suffices. For the other variables use the unrestricted divisor bounds. In each of these cases (4) with $H_0$ counts the unmarked points including the main term in $O(P/H_0)$ per admissible shift.

For the two real divisibilities, the prime $f$ is coprime to $H_0 N$. If the edges are adjacent, $f$ must divide the corresponding shift. The same argument applies for opposite edges if $f$ divides one of the shifts. This loses a factor $1/f$ in the shift count since the shift is a nonzero multiple of $s_1$ or $s_2$ and $f$ is coprime to both. Keep just one condition modulo $f$ and apply (4) with $H=H_0 f$, giving $O(P/(H_0 f))$ per shift. Summing $f^{-2}$ again suffices.

If the edges are opposite and both shifts are units modulo $f$, the two translated hyperbolas intersect in at most two points modulo $f$ by elimination, since their difference gives a nonconstant line with both coefficients nonzero. In the same Poisson calculation the transform bound is now
$$
             2P^{o(1)} H_0^{-3/2} f^{-2}(k,l,H_0)^{1/2}.
$$
The zero mode costs $O(P/(H_0 f^2))$. The nonzero modes cost at most that order times $P^{O(\xi)+o(1)}H_0^{3/2} f^2 T^{3/2}/N$, saving a power by $3\sigma+2\gamma<2/3$. This last condition follows from (1). This proves the assertion.

## 4. Summing over both shifts for disjoint c variables

Assume all four $c_{ij}$ are pairwise coprime. Expand the four brackets, writing $E$ for the set of retained congruences, so that $H=H_0\prod_{ij\in E}c_{ij}$. The zero modes combine into
$$
      \frac{\varphi(H_0)}{H_0^2}
         \prod_{ij}\left(\frac{\varphi(c_{ij})}{c_{ij}^2}-\frac1{c_{ij}}\right)
$$
times the common integral. Each bracket is $O_\epsilon(P^{-\epsilon}/c_{ij})$ by the lower bound on prime factors. All nonzero modes with $|E|\le3$ save a power by (4), summing also the reciprocal weights on the omitted variables. Here and in the zero-mode bound sum the reciprocal sizes $1/c_{ij}$ over each dyad at bounded cost.

Suppose all four congruences are retained. In the phase (3), putting $\eta=s_1 u$, $\delta'=s_2 w'$, the two reduced denominators for the shift characters are
$$
 R_1=(a_1/g)c_{10}c_{11}\asymp AC^2/g,\qquad
 R_2=(b_1/h)c_{01}c_{11}\asymp BC^2/h.
$$
Indeed each prime dividing a displayed denominator lies outside the corresponding step and the CRT entry is one there, while the other entries are zero. The lengths are
$$
       Y_1=L/s_1\asymp Lh/(B^2g),\qquad
       Y_2=M/s_2\asymp Mg/(A^2h).
$$
At fixed frequencies the sum over nonzero shifts replaces the trivial counts $O(Y_1 Y_2)$ by
$$
   O\big(B_1(k)B_2(l)\big),\qquad
   B_j(w)=\min(Y_j,1/\|w\theta_j/R_j\|),
$$
where $\theta_j$ is some unit at $R_j$. This follows by two-variable partial summation against the integral amplitude, whose scaled derivatives have the same bound as the integral. Split the shift ranges at zero to omit zero.

For $j=1,2$, the crucial comparisons are
$$
                 Y_j\ll R_j^{3/4},\qquad R_j Y_j^{1/3}\ll K_j.       \tag{5}
$$
For $j=1$ use $g\ge1,h\ll B$ and substitute the lengths into each comparison. Both reduce in the worst case to $4(\ell-\beta)\le3(\alpha+2\gamma)$. The other pair is symmetric.

For completeness, suppress subscripts and take $Z\asymp rK_j$. Then
$$
 \sum_{|w|\asymp Z}(w,H)^{1/4}B_j(w)
       \ll P^{o(1)}\left[Z+R^{3/4}(ZY_j)^{1/4}\right].              \tag{6}
$$
In fact majorize $(w,H)^{1/4}$ by a sum of $d^{1/4}$ over $d\mid H,d\mid w$. For multiples of $d$, the reduced period is $R'=R/(R,d)$. A complete period costs $O(Y_j+R'\log(2R'))$ by the geometric sum. Full periods up to $O(Z/d)$ cost after multiplication by $d^{1/4}$ at most
$$
      O\left(Z\log(2R)+Z Y_j (R,d)/(Rd^{3/4})\right)
      \ll Z\log(2R)
$$
by (5). Enlarge the positive and negative intervals to start at $1$ in absolute value. The final incomplete period contains no zero residue and costs $O(\min(R\log(2R),ZY_j/d))$ before multiplication by $d^{1/4}$. Interpolating these two bounds with powers $3/4,1/4$ gives (6). There are only $P^{o(1)}$ divisors. Therefore the left side of (6) is $\ll P^{O(\xi)+o(1)}r^{1/4} K_j$ by (5).

Now use $(k,l,H)^{1/2}\le(k,H)^{1/4}(l,H)^{1/4}$. The sum in the frequency dyad, weighted by the geometric sums, costs at most $P^{O(\xi)+o(1)}r^{1/2}K_1 K_2$. This cancels the factor $r^{-1/2}$ from stationary phase. Relative to $P Y_1Y_2/H$, the total error after summing both shifts is at most
$$
     P^{O(\xi)+o(1)}
       \frac{H^{3/2}T^{3/2}}{NY_1Y_2}
     \ll P^{6\lambda-\sigma-1+O(\xi)+o(1)}.
$$
Here $H\asymp (AB)^2 C^4/(gh)$ and $Y_1Y_2\asymp LM/(AB)^2$. The last inequality of (1) gives a power saving for $\xi$ small enough. Summation over the four $c$'s and over the outer gcd dyads as in §2 proves the required trace estimate and then (2).

## Application and restriction

For a rectangular box of prime labels $q,r$ and a free cofactor $b'$ as in the hybrid-pairs note, one may group $m=rb'$ or $m=rb'f$ with an auxiliary mark. Its coefficient is divisor-bounded. Coprimality to $N$ separates between $q$ and $m$. Smooth cutoffs in $b'$ can be omitted when the counting window is supported where they are one, or separated by Mellin inversion at bounded cost. Thus (2) replaces the full signed bilinear remainder on $abc$ by the signed remainder on $ab$ with the reciprocal coefficient $\sum_c z_c/c$. The latter is within the original hybrid level since $\sigma<1/9$ by adding the first two strict inequalities in (1). This gain concerns the stated product weights. Applying the full upper linear sieve at level $\lambda$ would require a separate argument for its weights.
