# A common growing list of quotient gaps at many distinct cofactors

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposed necessary conditions for independent review. Pointwise exclusion remains open.
- **Dependencies** [Smooth progression](chatgpt-2026-12-19-smooth-layer.md), in particular (7), [pointwise cofactor sieve](chatgpt-2026-12-19-cofactor-moments.md) (3), [Selberg square](chatgpt-2026-12-19-four-forms.md) (3). The fixed-order precursor is [six-point patterns](chatgpt-2026-12-19-six-patterns.md).
- **Checks** [Rational margins and finite difference tests](../../scripts/growing_patterns_20261219.py).

## Statement

Let $P^{5/3}\le N=P^K\le P^2$, $N$ even. Suppose every prime divisor of $N-i$ is at most $P$ for each odd prime $i\le P$. Set
$$
 L=\log P,\qquad S=\log L,\qquad k=\lfloor4S\rfloor,\qquad
 t=\lfloor L/S^2\rfloor,\qquad H=4L^2 .
$$
Take $W$ and the internally deficient set $C_W$ of the smooth progression note. For all sufficiently large $P$ the following configuration is necessary.

There are at least $P^{.0049}$ different integers $d$ with $W\mid d$, $(d,N)=1$, $P^{.005}\le d\le P^{.96}$, and $t$ lists of even integers
$$
               0=h_1<h_2<\cdots<h_k<H .
$$
The $t\binom k2$ positive differences from these lists are **all distinct**. For **every combination** of a chosen $d$ and a chosen list, there are at least $P^{.034}$ different starting integers $m$ satisfying
$$
 \boxed{\qquad i_j=N-d(m+h_j)\in C_W,\qquad
       m+h_j=q_jr_j,\qquad \sqrt P<q_j<r_j\le P\quad(1\le j\le k),\qquad}
$$
where $q_j,r_j$ are prime. One can make all these choices with **all displayed primes** $i_j,q_j,r_j$ distinct, even between different starts, lists and cofactors. No coprimality between the selected cofactors is claimed. Within each occurrence every two complementary rows have exact gcd $d$.

The window here is $4L^2$. It need not fit in the original $8\rho L^2$ window if $\rho=\varphi(N)/N<1/2$. The source of the growing length is the higher density of records per cofactor in the progression $W\mid d$. We first force slightly longer lists and then delete a few entries.

## 1. Enough records in the middle of the cofactor range

Use $M_W=P/(\varphi(W)L)$, $\sigma=\rho\varphi(W)/W\sim e^{-\gamma}/S$ and
$$
 \nu_d=\frac{W}{\rho dL},\qquad
 \nu_d M_W=\frac{P}{d\sigma L^2},\qquad
 R=K-.94,\quad \omega(v)=\max(v-.94,R/3),\quad v_d=K-\log_P d .
$$
All cofactor sums here run over multiples of $W$ coprime to $N$, with $d\le P^{K-1}$. By (7) of the smooth progression note the weighted number of records $(d,m)$ with $N-dm\in C_W$ and $m=qr$ as above is at least
$$
     (B(K)-o(1))M_W,\qquad B(K)=.20506+.97(K-5/3)
$$
before we restrict the cofactor interval further. The weight is $\omega(v_d)$. Discard indices $i\le P^{.999998}$ at a cost $o(M_W)$ since an index has at most three records and $W=P^{o(1)}$. Every remaining index is larger than every quotient prime in $C_W$ by the construction there.

At the bottom, $d<P^{.005}$ costs at most $(E_0+o(1))M_W$ where
$$
                    E_0=1.06\cdot8\cdot .005/.995^2 .
$$
This repeats the fixed-cofactor estimate and the harmonic singular-factor sum of the smooth progression note §3 with $u_0=.005$. At the top $d>P^{.96}$ costs nothing for $K\le1.96$. Otherwise both quotient primes are between $\sqrt P$ and $P^{.54}$ and the pair weight is $R/3$. At most as many such pairs as such primes occur on a row. Brun–Titchmarsh for $Wq$ and Mertens bound this loss by $(E_1+o(1))M_W$, where
$$
 E_1=\frac{1.06}3\cdot .04\cdot\frac2{.54\cdot .46}.
$$

Let $a=\lceil S^{2/3}\rceil$ and $n=k+a$. At fixed $d$, partition the interval of products of length at most $P/d$ into half-open intervals of width $H$. Split the products in each into disjoint groups of $n$, leaving at most $n-1$ products unused. In units $M_W$ the weighted loss is at most
$$
 \frac{(n-1)\sigma}{4}\sum_d\nu_d\omega(v_d)+o(1)
 \le (e^{-\gamma}+o(1))J,\qquad J=5R^2/9-.02R .
$$
Indeed the at most one extra interval per cofactor costs $O(n P^{.96})=o(M_W)$. The harmonic inequality is the one in §4 of the smooth progression note. Since $e^{-\gamma}<.562$, the remaining mass of records in groups is greater than $.005 M_W$ by
$$
 B(K)-E_0-\mathbf1_{K>1.96}E_1-.562J>.005 .
$$
The expression is concave on each piece. Lower bounds at $5/3,1.96$ (using both losses there), and $2$ are respectively $.00553,.01959,.03287$. Since each weight is at most $1.06$, the total number of groups exceeds $.005 M_W/(1.06n)$.

There is a set of cofactors of $\nu$-mass bounded below by a positive absolute constant on which each $d$ supplies $\gg \nu_d M_W/n$ groups. To see this, $\sum_d\nu_d\le1+o(1)$, and the count at every $d$ is $O(\nu_d M_W/n)$ by the dimension two sieve for $m(N-dm)$, applied on length $P/d\ge P^{.04}$. The proof of (3) of the cofactor note applies directly. Its singular factor is $\mathfrak S(Nd)\ll1/\sigma$, since $NW$ contains all primes up to $L/\log L$ except possibly one, and the prime divisors of $Nd$ above that cutoff have reciprocal sum $o(1)$. Discarding cofactors with fewer than $.001\nu_dM_W/n$ groups proves the assertion. Call the remaining cofactors good.

## 2. How many full lists can occur at a good cofactor?

A group in increasing order defines a list $\mathbf h$ of $n$ even offsets beginning at zero and a start $m$. Call the list heavy at $d$ if at least $P^{.999}/d$ of the groups there have this list. The number of possible lists is
$$
 \mathcal L=\binom{\#\{h:0<h<H,\ 2\mid h\}}{n-1}
       \le \exp(2(n-1)S+O(n))=P^{o(1)} .
$$
Thus the nonheavy lists account for $o(\nu_dM_W/n)$ groups uniformly. We claim the proportion of heavy lists at each good cofactor is at least
$$
                       \eta=\exp(-C S\log S) \tag{1}
$$
for a sufficiently large absolute constant $C$.

We give the sieve with all order dependence. Put $Y=P/d$, $b=2n$ and $z=Y^{1/4}$. For any fixed list sieve the $b$ forms $m+h_j,N-d(m+h_j)$ in the integer variable $m$ on length $Y$. All our primes exceed $z$. Omit from the sieve the primes at most $b$ and the divisors of
$$
     Nd\prod_{j<l}(h_l-h_j)
          \prod_{j\ne l}(N-d(h_j-h_l)).
$$
This integer is nonzero since $dH<N$. Every remaining prime gives exactly $b$ distinct roots. If $D$ is the product of omitted primes, $\log D=O(n^2 L)$, and $D/\varphi(D)\ll S$ by Mertens, splitting at $n^2 L$.

For squarefree moduli on the allowed primes the error in counting the forbidden tuples of classes is at most $b^{\omega_0(r)}$ where $\omega_0$ counts distinct prime factors. Inequality (3) of the four-form note, valid in arbitrary dimension, has total remainder at most
$$
 \sum_{r<z^2}\mu^2(r)(3b)^{\omega_0(r)}
      \le z^2(1+\log(z^2))^{3b-1}=Y^{1/2}P^{o(1)} .
$$
The inequality follows by comparison with $\tau_{3b}$ and summing all but one divisor harmonically. For the main term the denominator obeys
$$
 G(z)\ge \sum_{\substack{u<z\\(u,D)=1}}\frac{\tau_b(u)}u
 \ge \left(\frac{\varphi(D)}D\right)^b\frac{(\log z)^b}{b!}.
$$
Indeed $b/(p-b)\ge(1-1/p)^{-b}-1$ for $p>b$, so grouping by radical gives the first inequality. Extract the part of each variable supported on $D$ and use $b$ successive integral comparisons for the second. No error constant depending on a fixed dimension is needed. Since $b=O(S)$ and $\log z\ge .01L$, the count for each list is at most
$$
              Y\exp(-2nS+O(S\log S)).
$$
The remainder fits this bound since $Y\ge P^{.04}$. Dividing the number of groups on heavy lists by this maximum and by $\mathcal L$ proves (1), using $\nu_dM_W/n=Y/(n\sigma L^2)$.

## 3. Choosing the same lists for many cofactors

Draw $t$ full lists independently and uniformly from the $\mathcal L$ possibilities. For each new list retain zero and scan the remaining entries in increasing order. Reject an entry if a new difference with an already retained entry duplicates a difference between previously retained entries of this list, or a difference in any earlier full list. Otherwise retain it. Distinct new differences with the new entry are automatic.

Conditional on any earlier lists, the probability of at least $a$ rejections on the new list is $\exp(-\Omega(S^{5/3}))$ or smaller. Indeed there are $O(t n^2)=O(L)$ forbidden differences at each step. For each forced rejection the offset has at most $O(nL)$ possible values given its predecessors. Choose $a$ rejection positions and bound the other entries by $2L^2$ choices each, ignoring order for this upper bound. Dividing by $\mathcal L$ gives at most
$$
 \binom{n-1}a(C_1 nL)^a(2L^2)^{n-1-a}/\mathcal L
       \le\exp(-aS+O(S\log S)).
$$
This is $o(\eta)$. For each good $d$, conditionally at each step the probability of a heavy list with fewer than $a$ rejections is at least $\eta/2$. The joint probability of all $t$ successes is at least $(\eta/2)^t=P^{-o(1)}$. Taking expectation of the common $\nu$-mass gives a choice with mass $\ge P^{-o(1)}$. Every individual cofactor has mass at most $P^{-.005+o(1)}$. Keep $\lceil P^{.0049}\rceil$ of the common cofactors.

For each list, keep the first $k$ retained entries, including zero. This is possible since $n=k+a$. The reduced lists depend only on the selected full lists, so they work simultaneously for every chosen cofactor. Their positive differences have the claimed global distinctness.

## 4. Disjoint prime witnesses across all combinations

Use the original full groups for each chosen cell and select $\lceil P^{.034}\rceil$ of them successively, avoiding all previously used prime indices and quotient primes. Within a group the quotient primes are distinct since differences are nonzero and smaller than $\sqrt P$. The two types of primes are separated by $P^{.999998}$ as arranged in §1.

In a target cell at $d$ an already used index eliminates at most one group, by disjointness at this $d$. An already used quotient prime $q$ eliminates at most $1+P/(dq)\le1+P^{.5}/d$ groups, by counting multiples in the original interval of length $P/d$. In the whole process at most $P^{.0389+o(1)}$ primes are used. Thus at each step the number of unavailable groups is at most
$$
 P^{.0389+o(1)}(1+P^{.5}/d)=o(P^{.999}/d)
$$
uniformly, since $.0389+.96<.999$. Heaviness guarantees a further group. Restricting these groups to the reduced lists preserves every asserted property.

## Scope

The list length and the number of common lists both grow. The argument still allows this configuration at an exceptional height. In fact the sieve in §2 leaves a factor $\exp(O(S\log S))$ on the natural scale of an individual list. The selection proof uses that loss to rule out concentration on simpler lists, without providing the upper estimate that would exclude the full family.
