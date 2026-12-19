# Two large prime factors with composite deficits on one prime row

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Analytic proposal for independent review. It gives necessary conditions. The pointwise exclusion and the original upper bound remain open.
- **Checks** [Directed enclosures and final comparisons](../../scripts/signed_pair_deficits_20261219.py)

## 1. Main result

Let $P\to\infty$, $N=P^K$ even, $5/3\le K\le1.87$, $M=P/\log P$ and $\mu=K-3/2$. Put $t_p=\log_P p$. The moduli $q$ are primes in $(\sqrt P,P]$, and $\ell$ always denotes an odd prime up to $P$. For every integer index $1<i\le P$ put
$$
 X_i=\sum_{p\le\sqrt P}v_p(N-i)t_p,\qquad g_i=K-1-X_i,
 \qquad Y_q=\frac qM\sum_{\ell:\,q\mid N-\ell}g_\ell .
$$
Here and below $p$ runs over primes. For a fixed $k$ from the table, round $K$ up to $K_+=\max(1001,\lceil600K\rceil)/600$ and take
$$
 x=\min\left(90,\left\lceil\frac{k+8}{3(1-K_+/2)}\right\rceil\right),
 \qquad z=1/x .
$$
Define a test computable solely on **composite** indices
$$
 \mathcal C=\{1<i\le P:P^-(i)>P^z,\ 2\le\Omega(i)\le k\},
 \qquad Z_q=\frac qM\sum_{i\in\mathcal C}g_i
                   \left(\frac1q-\mathbf1_{q\mid N-i}\right).
$$
The least prime factor is $P^-$, and $\Omega$ counts with multiplicity. This is a deficit in a signed sum. Decreasing the count of rows with positive $g_i$ or increasing the count with negative $g_i$ can both give positive $Z_q$.

Let $G=\{q:Y_q>(1+\beta)\mu,\ Z_q>\beta\mu\}$ and $h=\sum_{q\in G}1/q$. Write $A_\ell$ for the set of moduli dividing $N-\ell$, and let $\mathcal B$ consist of the prime rows with at least two members of $A_\ell$, all of them in $G$, and no repeated prime factor above $\sqrt P$. Set
$$
 W=\frac1M\sum_\ell\sum_{p>P,\ p\mid N-\ell}t_p,\qquad
 B=\frac1M\sum_{\ell\in\mathcal B}g_\ell .
$$

**Proposition.** For $5/3\le K\le K_{\max}$ each line gives the following inequality with strict limiting margin
$$
             \boxed{ W+B>\delta(K-1)+(1+\beta)\mu h . }             \tag{1}
$$

| $k$ | $K_{\max}$ | $\beta$ | $\delta$ |
|---:|---:|---:|---:|
| 7 | 1.70 | .06 | .007 |
| 8 | 1.75 | .20 | .018 |
| 9 | 1.80 | .26 | .023 |
| 10 | 1.87 | .03 | .070 |

The lines are separate choices. When $W=0$ the last one forces more than $.070M$ distinct prime rows for which both ends of a pair pass both tests. Indeed $g_\ell\le K-1$. At $K=5/3$ the last line uses $x=37$, $Y_q>1.03/6$ and $Z_q>.005$. For $K\ge1.87$ under $W=0$ a separate [unweighted argument](chatgpt-2026-12-19-unweighted-prime-pairs.md) forces positive ordinary count deficits at both ends, with a different choice of roughness.

**Critical range.** If $5/3\le K\le1.68$ and $W=0$, the choice $k=10$ satisfies
$$
 h>.118,\qquad |G|>P^{.562},\qquad |\mathcal B|>.100M,
 \qquad \boxed{ T_G(N,P)>.089M . }                                \tag{2}
$$
Here $T_G$ is the original pair sum with both primes restricted to $G$ and strictly below $P$ and weight
$$
 c_K(u,v)=\max(1/3,1-a(K-u-v)-w_K(u)-w_K(v)),
 \quad a=2671/2000,\quad w_K(u)=(1-a(K-u))_+ .
$$
The lower bound also holds if one selects both moduli using only $Z_q>\beta\mu$. Thus an upper bound of $.089M+o(M)$ on this **restricted** sum would suffice on this range. The estimate (2) is in the opposite direction to that missing upper bound.

## 2. Small parts on fixed rough index classes

Use the usual limiting masses in units of $M$
$$
 R_1(y)=\mathbf1_{y\ge1},\qquad
 R_j(y)=\int_{j-1}^{y-1}R_{j-1}(v)\frac{dv}v\quad(y\ge j),
 \qquad R_j(y)=0\quad(y<j),\quad j\ge2 .
$$
Write $R(y)=\sum_jR_j(y)$ and $V=\sum_{j>k}R_j(x)$. For $\mathcal I_j=\{1<i\le P:P^-(i)>P^z,\ \Omega(i)=j\}$,
$$
 \frac{|\mathcal I_j|}M=R_j(x)+o(1),\qquad
 \frac1M\sum_{i\in\mathcal I_j} X_i=\tfrac12 R_j(x)+o(1).          \tag{3}
$$
The count follows by expanding the logarithm over a distinguished prime, as in [large factor indices](chatgpt-2026-12-19-large-factor-indices.md) §3. Repeated factors of $i$ cost $o(M)$ by summing $P/p^2$ over $p>P^z$.

For clarity, the small-part input here works for each fixed $j$. For $j=1$ use [semiprime indices](chatgpt-2026-12-19-semiprime-indices.md) §2, including the power estimates. For $j\ge2$ temporarily order the $j$ factors without size constraints beyond roughness, divide by $j!$, and group the first factor and the product of the rest. Their coefficients are separately bounded by $j!$. Work on multiplicative rectangles of fixed small relative width $\eta$ inside the product cutoff $P$, with lengths of scales $U,V'$ both above a fixed power of $P$. The rectangles at the upper boundary contain $O_z(\eta M)+o(M)$ products with bounded multiplicity by the ordinary upper sieve on rough integers. Each has $X_i\le2$. On each rectangle the nonprincipal contribution from primes $p\asymp Q$ in $P^\epsilon<p\le P^{1/2-\epsilon}$, $p\nmid N$, is bounded by
$$
  O_j\left(\frac{\sqrt{(Q^2+U)(Q^2+V')UV'}}Q\right)
$$
by the multiplicative large sieve as in the same §2. This saves a power, since $UV'\ll P$. Principal terms give reciprocal density with negligible correction for $p\mid i$, since only boundedly many primes above $P^\epsilon$ divide one index. The $p\mid N$ in this range cost $o(M)$ by direct counting. Summing over all rectangles and dyads costs only powers of $\log P$ for fixed $\eta$. For the missing ranges through $\sqrt P$ sift the index in the class $N\bmod p$ below $P^{z/2}$, omitting $p$, with level $P^{.15}$. This gives $O_z(P/(p\log P))$ and the missing mass is $O_z(\epsilon M)+o(M)$ by Mertens. The power estimate of the same §2 applies with this smaller cutoff for the initial progressions modulo $p^a\le P^{.1}$, the larger powers being counted on all indices. Let $\eta,\epsilon$ tend to zero. This proves (3), also for any union of these finitely many types.

In particular the reciprocal reference in $Z_q$ is $\mu(R(x)-1-V)+o(1)$ independently of $q$. All errors below are additive and uniform over subsets of moduli, even subsets chosen from the observed counts.

## 3. Lower sifting a small prime and a selected large prime together

Write $\mathcal I=\bigcup_j\mathcal I_j$, $d_1=(3-K)/6$, $d_2=1-K/2$. Use the normalized upper and lower linear sieve functions
$$
 C(s)=2\sum_{j\ {\rm odd}}R_j(s),\qquad E(s)=2\sum_{j\ {\rm even}}R_j(s)
 \qquad (s\ge1).
$$
They are $s e^{-\gamma}F(s)$ and $s e^{-\gamma}f(s)$ by the delay equations, see [composite marginals](chatgpt-2026-12-19-composite-marginals.md) §2. In all applications $d_1x\ge d_2x>2$.

For an arbitrary subset $\mathcal Q$ of the prime moduli, put $b=\sum_{q\in\mathcal Q}1/q$. The two estimates used here are
$$
 \begin{aligned}
 \frac1M\sum_{q\in\mathcal Q}\sum_{i\in\mathcal I:\,q\mid N-i}1
       &\le b\, U+o(1),& U&=C(d_1x)/d_1,\\
 \frac1M\sum_{q\in\mathcal Q}\sum_{i\in\mathcal I:\,q\mid N-i} X_i
       &\ge \tfrac12 b\,D-o(1),& D&=E(d_2x)/d_2 .
 \end{aligned}                                                     \tag{4}
$$
The first follows by the absolute completion of [semiprime indices](chatgpt-2026-12-19-semiprime-indices.md) §3 at $d_1\le(5-K-2t_q)/6$, with the full sieve functions as in [marked indices](chatgpt-2026-12-19-marked-indices.md) §3. Take the coefficient $\mathbf1_{\mathcal Q}$ before Cauchy, so only its bound is used in the remainder. The main term is the actual reciprocal sum. Work initially up to $t_q\le1-\tau$, then use the terminal two-variable bound with cutoff exponent $\min(z,.025)$ and send $\tau\downarrow0$. Reducing that fixed cutoff leaves the remainder estimate valid and changes only the constant in the terminal bound.

Here are details for the second line, where an upper sieve on prime indices would give the wrong direction. Retain just the first powers of primes $P^\epsilon<p\le\sqrt P$ and first discard $|t_q-(K-1)|\le\tau$ and $t_q>1-\tau$ for small fixed positive $\epsilon,\tau$. Discard $p,q$ dividing $N$. Only the reciprocal mass needs to be estimated for these deletions, by nonnegativity. The loss in the prospective main term is $O(\epsilon+\tau)+o(1)$.

Use a fixed smooth nonnegative minorant $w$ of the indicator of $(0,1)$ with integral approaching one. Write $N-i=bpq$ locally, with $b$ here denoting a free positive integer, and require $(N-i,N)=1$. In the notation of [hybrid pairs](chatgpt-2026-12-19-hybrid-pairs.md), use bounded separate prime coefficients $t_p$ and $\mathbf1_{\mathcal Q}(q)$. On each dyadic block the distribution estimate (1) there is needed at every level $\lambda<d_2$ with fixed slack. In the high range it will first include one extra prime. We give the details of both changes to the range of that note.

* If $u=t_p\le1/2$ and $v=t_q<K-1-\tau$, apply the [grouped dual estimate](chatgpt-2026-12-19-grouped-dual.md) §§1–2. Its proof of the moment estimate uses only the length and bounded coefficients of the smaller polynomial. At a conductor exponent $0\le s\le\lambda$ the four exponents of the squared bound are
$$
  2s+K-2,\quad s+2u+v-2,\quad v-1,\quad 2u+2v-1-K-s.
$$
The last three are at most $K/2-1-\tau,-\tau,K-2-2\tau$ respectively, and the first has fixed negative margin. All dyadic scales can be cut at the specified boundaries, with $o(1)$ changes in the exponents. The free length exceeds a fixed power of $P$.
* If $K-1+\tau<v\le1-\tau$, mark an auxiliary prime $f\nmid N$ with smooth weight $0\le g(t_f)\le1$ supported on $(\alpha,\omega)$ and one on $[2\alpha,\omega/2]$, where $0<\alpha<\omega/4$ and $\omega<\min(z/5,\epsilon,\tau/2,1/20)$. Now write $N-i=bfpq$. The free length is at least $P^{K-3/2-\omega+o(1)}$. Both the $q$ length and the $bp$ length have exponents greater than $K-1+\tau/2$ up to dyadic constants. Thus the first-region proof of hybrid pairs applies. For large conductor use the hybrid large sieve on $q$ and $bfp$. For logarithmic conductor use the supremum estimate on the smooth $f$ polynomial before the large sieve on $q$ and $bp$, treating the small principal frequencies by the free sum. The coefficients on $q$ are only used in absolute value in these bounds. The small-conductor input here is the zero-free-region argument of that note, with its ineffective dependence on fixed parameters.
* For either range, in the principal term at a sieve divisor $d$ coprime to $N$ the restrictions $p\nmid d$ and, if present, $f\nmid d$ can be removed at total cost $O(P^{1-\epsilon}(\log P)^{O(1)})$ and $O(P^{1-\alpha}(\log P)^{O(1)})$ respectively. In fact each $d$ has only boundedly many prime factors above either fixed cutoff. In the reciprocal sum the cost is $O(P^{-\epsilon}+P^{-\alpha})$ before multiplication by $O(P/d)$, omitting the second term in the first range. This handles the change from two prime lengths exceeding the sieve level.

For each nonnegative sequence apply the lower linear sieve, for instance [Ford, Theorem LS](https://ford126.web.illinois.edu/Sieve_methods_notes_part6.pdf), with level $P^\lambda$ and cutoff $P^z$. Only sieve by primes not dividing $N$, since $(i,N)=1$. The continuous mass on a block is
$$
 P\int w\cdot\frac{\varphi(N)}N
       \sum_{m}\frac{a_m}{m}
$$
where $a_m$ counts the weighted factorizations $m=pq$ or $fpq$, coprime to $N$. The sieve density at squarefree $d$ coprime to $N$ is $1/d$. The factor $\varphi(N)/N$ times the local product is $(1+o(1))e^{-\gamma}/(z\log P)$ by Mertens, since the primes of $N$ above $P^z$ have negligible reciprocal sum. The dimension bound is uniform by comparison with the full product. Divisor errors sum with arbitrary log savings over the blocks. Sending the sieve tolerance to zero and $\lambda$ up to $d_2$ gives the multiplier $D$. The $p$ reciprocal sum with its weight tends to $1/2-\epsilon$ and the extra $f$ reciprocal sum to $H=\int g(v)\,dv/v$.

To remove the extra prime from this **lower** bound put $F_i=\sum_{f\mid N-i,\ f\nmid N}g(t_f)$ over primes. On the entire rough set
$$
 \sum_{i\in\mathcal I}(F_i-H)^2\le (R(x)H+o(1))M .
$$
Indeed split $i=m l$ by its largest prime $l$, including $m=1$. For each rough $m\le P^{1-z}$ the variable $l$ occupies an interval ending at $P/m$, with lower bound determined by roughness and the largest factor of $m$. Apply maximal Bombieri–Vinogradov to $l$ for $f$ and products of two distinct such primes, all below $P^{2\omega}<(P/m)^{.4}$. The residue $N\bar m$ is reduced since the auxiliary primes are below the roughness threshold and do not divide $N$. Each product has bounded multiplicity and the total error is $o(M)$ since $\sum_m 1/m=O_z(1)$ by the Euler product over primes in $(P^z,P]$. Replacing $1/(f-1)$ by $1/f$ costs $o(1)$ in the moment constants. The diagonal uses $g^2\le g$. This proves the variance estimate for fixed parameters.

The actual sum of $t_p$ over the selected pairs on any index is bounded by $3K$, since there are at most three possible large primes and the small log mass is at most $K$. After summing blocks, replacing $F_i/H$ by one costs $O_z(M/\sqrt H)+o(M)$ by Cauchy. The auxiliary factor is distinct from the two designated primes. Send $P\to\infty$ first, then $\alpha\downarrow0$ to make $H$ unbounded. Finally remove the trims and let the integral of the minorant tend to one. This proves (4).

## 4. Transfer and signed covering

For every subset $\mathcal Q$ return to the notation $b=\sum_{q\in\mathcal Q}1/q$. The key estimate is
$$
 \sum_{q\in\mathcal Q}\frac{Y_q-\mu-Z_q}q
 \le b\left((K-1)(U-R(x))+\tfrac12(R(x)-D)+\mu V\right)
                      +\frac V{4K-2}+o(1).                        \tag{5}
$$
Indeed, (4) bounds the actual signed contribution from all rough indices by $b((K-1)U-D/2)+o(1)$. Removing the terms with $\Omega(i)>k$ can increase the sum only where $g_i<0$. Such an index has at most one modulus, since $X_i>K-1$. If there is one, $X_i\le K-1/2$ and
$$
     -g_i=X_i-(K-1)\le X_i/(2K-1).
$$
Thus (3) charges at most $V/(4K-2)+o(1)$ for the entire removal, even after choosing the subset. The missing primes below $P^z$ have negligible total weight. Subtract the reference $\mu(1+R(x)-1-V)b$ using (3). This proves (5).

Use the [signed covering inequality](chatgpt-2026-12-19-weighted-prime-pairs.md) §2 with the present $G$. Its row proof applies to any chosen set, and gives
$$
 W+B\ge\mu-\sum_{q\notin G}Y_q/q-o(1).
$$
On the complement of $G$ first remove those with $Y_q\le(1+\beta)\mu$. On the rest apply (5) once, using $Z_q\le\beta\mu$. Since $U\ge R(x)\ge D$ by the sieve comparison or the monotonicities of $C(s)/s,E(s)/s$, (1) follows if
$$
 \frac{\mu(1-(1+\beta)\log 2)-\mathcal E}{K-1}>\delta,
 \qquad
 \mathcal E=\log2\left((K-1)(U-R(x))+\tfrac12(R(x)-D)+\mu V\right)
               +\frac V{4K-2}.                                  \tag{6}
$$
Here the term $(1+\beta)\mu h$ in (1) comes from using $\log2-h+o(1)$ for the reciprocal sum of bad moduli.

The script encloses (6) on consecutive cells of width $1/600$. Use the right endpoint for $K$ in $U,D$, which gives an upper bound for $U$ and a lower bound for $D$. Bound positive coefficients from above, use the left endpoint in $1/(4K-2)$ and in the positive numerator before the cost. The lower bounds obtained for the four rows exceed $.00715,.01884,.02347,.07025$ respectively.

For details of integration, on any open unit interval in $v\ge1$ one has $0\le R_j(v)\le v$, $0\le R_j'(v)\le1$ by induction. For $v>2$, differentiating the recurrence gives $|R_j''(v)|\le2/(v-1)$, while below two the functions are constant away from the breakpoints. Thus $|(R_j(v)/v)''|\le6$ inside each mesh cell. Use the one-sided endpoint values on the first cell starting at $1$. The trapezoid error is at most $1/(2H_0^3)$ per cell of width $1/H_0$, $H_0=7200$. The checker rounds both endpoint terms and the error outwards at scale $10^{13}$. It retains the positive part of the lower estimate on each cell. All sieve evaluation points are on the mesh. Only final decimal displays use floating point.

## 5. How much of the original pair sum is forced

Assume $5/3\le K\le1.68$, $W=0$, $k=10$. Split $G$ at $t_q=K-1$, with reciprocal masses $h_0,h_1$ below and above the cut. Assign each row in $\mathcal B$ its weight $g_\ell$ on the unique pair in the case of two factors, or $g_\ell/3$ on each of three pairs in the case of three factors. There cannot be four. On a pair with both ends below the cut this weight is at most
$$
  \max(2K-3,(K-1)/3)+o(1)\le .36+o(1).
$$
For two factors this uses $g_\ell=t_q+t_r-1+o(1)$, with the negligible difference $K-\log_P(N-\ell)$ uniform. On any other pair the bound $.68$ suffices.

For two ends below the cut use the second level $1-11K/20\ge .076$ of [pair values](chatgpt-2026-12-19-pair-values.md) §1. Above the cut in the larger variable use the first region of [hybrid pairs](chatgpt-2026-12-19-hybrid-pairs.md), with level $1-K/2\ge.16$. Both allow arbitrary separate indicators on the primes. In the latter case they persist through the hybrid large sieve and the removal of the auxiliary prime, with the exceptional row estimate independent of the indicators. In the sieve main term retain the actual reciprocal sums.

For precision, use disjoint fixed exponent cells on each side of the cut with a vanishing trim at $1/2,K-1,1$ and $t_q+t_r=K$. The first two strips cost $O(\tau)+o(1)$ in units of $M$ by Brun–Titchmarsh at fixed distance from one and bounded partners per row. The terminal strip uses the terminal argument of semiprime indices §3. The strip at the product boundary costs $o_\tau(1)+o(1)$ as $\tau\downarrow0$ by the auxiliary-prime variance argument at the end of hybrid pairs, since the remaining cofactor has size at most $P^{O(\tau)}$. Within the remaining domain either sum over both orders and divide by two, or take distinct exponent cells and treat diagonal cells separately. The bounds on a diagonal cell apply with overlapping prime labels by the same polynomial proof, using a common bound for both orders. Equal primes can be omitted by positivity. In particular closed diagonal cells cost at most a constant times the sum of squared reciprocal cell masses plus $o(1)$, which vanishes as the mesh shrinks by Mertens. The cells may be cut at the moving value $K-1$ throughout. Let the sieve slack, mesh and trim tend to zero after the large-$P$ limit.

Bounding the retained pairs by all selected pairs, with upper multipliers $2/\lambda$ for level $\lambda$, gives
$$
  B\le\frac{.36}{.076}h_0^2+
        \frac{.68}{.16}(2h_0h_1+h_1^2)+o(1)
      \le\frac{.36}{.076}h^2+o(1).                                \tag{7}
$$
In contrast (1) gives $B>.070\cdot2/3+1.03h/6$ with fixed margin. The upper quadratic minus this line is strictly negative at zero and $.118$, hence on the intervening interval. Thus $h>.118$. All primes in $(\sqrt P,P^{.562}]$ have reciprocal sum $\log(1.124)+o(1)<.118$. If $|G|\le P^{.562}$, the contribution from larger primes is $o(1)$ by splitting again at $P^{.562+\tau}$ and sending $\tau\downarrow0$. This proves the cardinality bound. Dividing (1) by $K-1$ and using $\mu/(K-1)\ge1/4$ gives the row count in (2).

Finally, on a two-factor row with exponents $u<v$ the original weight satisfies
$$
                   c_K(u,v)\ge a(u+v-1).
$$
If both single charges vanish use $1-a(K-1)>0$. If just the larger is charged the second entry of the maximum becomes $au$. Two positive charges would imply $u+v>2K-2/a>K$. Thus a two-factor row contributes at least $a g_\ell-o(1)$. A three-factor row contributes at least one and $a g_\ell\le a(K-1)<1$. The endpoint $q=P$, if prime, affects at most one row. Consequently
$$
           T_G/M\ \ge\ aB-o(1)\
            >\ a\left(.070\cdot2/3+1.03\cdot.118/6\right)>.089.
$$
No use has been made of the conjectured multiplier $2.27$. The pointwise restriction on composite deficits is the remaining issue in this approach.
