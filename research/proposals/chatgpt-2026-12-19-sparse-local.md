# A local bound on restricted heights from a sparse set of frequencies

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** c34b19baeac956ebeeed50041432e62bf794be3e on the review branch
- **Task ID** Issue #1, Wall II, exceptional heights
- **Status** Proposed analytic implication for review, outside Lean. The pointwise problem is open.
- **Checks** [Rational margins and finite identities](../../scripts/sparse_local_20261219.py)

Assume the absolute upper profile and the log-mass estimates specified in §1. For fixed $P$ tending to infinity, in **every** interval of length $P$ there are at most $P^{.711+o(1)}$ even $N$ with $5/3\le K=\log_P N\le1.68$ for which all odd primes $i\le P$ have $P^+(N-i)\le P$. Section 6 allows the rank to vary by a factor of two. The argument uses the absolute single-prime profile. It leaves open the possibility of one first failure.

## 1. Forcing a discrepancy

Use the absolute upper profile $12/(5-K-2t)$ of §2 of [unweighted prime pairs](chatgpt-2026-12-19-unweighted-prime-pairs.md) with its terminal estimate. Let $I$ be the odd prime indices through $P$, $m=|I|$, and $n_N(q)=\#\{i\in I:q\mid N-i\}$. Set
$$
 F_\theta(N)=\sum_{\sqrt P<q\le P^\theta}(\log q)(n_N(q)-m/q)
$$
over primes. The log-mass argument of [first rank](chatgpt-2026-12-19-first-rank.md) §1 at the actual cutoff $P$ gives, under restricted support,
$$
 K\le \theta+F_\theta(N)/P+6\log(1+2(1-\theta)/(3-K))+o(1).
$$
In detail, $\sum_{i\in I}\log(N-i)/P=K+o(1)$. The primes through $\sqrt P$ give $1/2+o(1)$ and the higher powers $o(1)$ as in that argument, including the distinct-base bound for powers exceeding $P$. The remaining primes through $P^\theta$ give $\theta-1/2+F_\theta(N)/P+o(1)$ by Mertens. This is a **signed** equality. A lower estimate on a sum of absolute discrepancies alone would not justify the positive sign of $F_\theta$. The logarithm in the displayed estimate is the integral of the absolute upper profile on the terminal prime range.

Take $\theta=.911$ and $T=.68$. The right side without the discrepancy or vanishing terms, minus $K$, is convex in $K$ and less than $-.0038$ at both endpoints. Thus $F_\theta(N)>.0037P$ at every such height for large $P$.

## 2. Denominators among the large prime sums

Let $R=\lceil10P\rceil$ and use the Fourier grid $\alpha=k/R$, $0\le k<R$. Write $S(\alpha)=\sum_{i\in I}e(i\alpha)$ with $e(y)=\exp(2\pi i y)$. Put $A=.289$ and
$$
 \mathcal B=\{\alpha:|S(\alpha)|>P^{1-A/2}\log^{10} P\}.
$$
Parseval gives $|\mathcal B|\le P^{A+o(1)}$. Dirichlet approximation with denominator bound $\lfloor P^{1-A}\rfloor$ and the Vinogradov–Vaughan estimate ([Kumchev and Tolev, Lemmas 3.1 and 3.2](https://arxiv.org/pdf/math/0412220#page=19)) as in [pair mean](chatgpt-2026-12-19-pair-mean.md) §2 show that each such frequency has a representation
$$
 \alpha=a/d+v/P,\qquad (a,d)=1,\qquad d\le P^A,\qquad |v|\le 2P^A/d.
$$
Indeed any approximating denominator $d>P^A$ would give $|S|\ll P^{1-A/2}\log^5 P$. Fix one representation per frequency. Separate dyads $d\asymp D=P^r$ and $\max(1,|v|)\asymp V=P^s$ so that $r,s\ge0$ and $r+s\le A+O(1/\log P)$.

For $r\ge r_0=.205$, the number of **distinct denominators** in each such block satisfies
$$
       \ll P^{A+o(1)}D^{-1}(1+D^2 V/\sqrt P)
       \ll P^{\max(A-r_0,2A-1/2)+o(1)}.                        \tag{1}
$$

By partial summation, omitting higher prime powers at cost $O(\sqrt P\log^2 P)$, every such frequency has
$$
 \max_{H\le P}\left|\sum_{n\le H}\Lambda(n)e(\alpha n)\right|
     \ge P^{1-A/2-o(1)}.
$$
Choose one such frequency per denominator. Take $U=P^{1/3}$ and use Vaughan's identity, with $*$ denoting Dirichlet convolution,
$$
 \Lambda=\Lambda_{\le U}+\mu_{\le U}*\log
 -\mu_{\le U}*1*\Lambda_{\le U}+\mu_{>U}*1*\Lambda_{>U}.
$$
Here $1$ is the constant function one. The identity follows by splitting $\mu*\log$ and using $\log=1*\Lambda$. For the middle two terms use geometric summation, with partial summation for a logarithmic weight, at each outer variable $m\le P^{2/3}$. Since $m|\alpha-a/d|=o(1/d)$, values of $m$ not divisible by $d$ cost $O(P^{o(1)}(P^{2/3}+d))$ in total on grouping consecutive blocks of $d$ integers. Multiples of $d$ cost $O(P^{1+o(1)}/d)$ by the length bound and the harmonic sum. These and the first term are negligible as $r\ge r_0>A/2$.

The last term, grouping $\mu_{>U}*1$ together, therefore supplies a dyadic block
$$
 Z_\alpha=\sum_{x\asymp B,\ y\asymp C,\ xy\le H}
                a_x b_y e(\alpha xy),\qquad |Z_\alpha|\ge P^{1-A/2-o(1)},
$$
where $P^{1/3}/2\le B\le C$, $BC\le P$, and the coefficients are independent of $H$ and $\alpha$ and bounded by $P^{o(1)}$. Relabel the two variables if necessary. We may fix the dyads and the assignment of the coefficients at a logarithmic cost.

Split the $y$ interval into $O(V)$ consecutive pieces $J$ of length $O(C/V)$. For each $h\le 2D$ put
$$
 W_h=\sum_J\sum_{l\bmod h}^{*}
       \max_{J'\text{ prefix of }J}\left|\sum_{y\in J'} b_y e(ly/h)\right|^2,
$$
where the star denotes reduced residues, including the zero fraction for modulus one. The additive large sieve gives
$$
        \sum_{h\le2D}W_h\ll P^{o(1)}(C/V+D^2)C.                  \tag{2}
$$
Indeed split a prefix into at most one interval of each dyadic length in a binary subdivision, padding by zeros if necessary. Cauchy costs a logarithm. At each scale apply the ordinary large sieve with separation $1/(4D^2)$ on every piece of the subdivision and sum over the disjoint intervals. The number of scales costs one more logarithm.

At fixed $x$ on a piece $J$, the factor $e(vxy/P)$ has bounded variation since $|v|\ll V$ and $BC\le P$. The cutoff $xy\le H$ is a prefix. Group $x$ according to $g=(x,d)$ and put $h=d/g$. There are $O(B/g)$ such $x$, and each reduced residue of $ax/d$ occurs at most $O(B/d)$ times since $B\gg d$. Partial summation on each $J$ and Cauchy in $x,J$, then over the divisors of $d$, give
$$
 |Z_\alpha|^2\ll P^{o(1)}\frac{B^2 V}{d}
               \sum_{h\mid d}\frac hd W_h.
$$
The factor $h/d$ is important. For fixed $h$ its sum over $d\asymp D$ divisible by $h$ is bounded. Summing over the chosen denominators and using (2) bounds their number by
$$
 P^{A+o(1)}D^{-1}(BC/P)^2(1+D^2V/C),
$$
which proves (1) since $C\ge\sqrt{BC}$.

## 3. A sparse frequency estimate

Let $X$ be any center in the indicated range. Use $W$ smooth supported on $[-3,3]$ and equal to one on $[-2,2]$. For $Q=P^t$ with $1/2\le t\le\theta$ use arbitrary $|\beta_q|\le1$ on primes $Q<q\le2Q$. Write
$$
 f(x)=W((x-X)/P)\sum_q\beta_q(\mathbf1_{q\mid x}-1/q),\qquad
 \widehat f(\alpha)=\sum_{x\in\mathbb Z} f(x)e(\alpha x).
$$
We claim for some fixed $c>0$ that
$$
             \sum_{\alpha\in\mathcal B}|\widehat f(\alpha)|^2\ll P^{2-c}.       \tag{3}
$$

Fix a very small positive $\xi$. Using Poisson summation on the multiples of $q$ and subtracting the reciprocal term removes precisely the frequencies $h\equiv0\pmod q$. Up to a negligible error the remaining expression is
$$
 \sum_q\beta_q\frac Pq\sum_h e(X(\alpha-h/q))
                         \widehat W(P(h/q-\alpha)),
 \qquad |P(h/q-\alpha)|\le P^\xi,
$$
where $\widehat W(y)=\int W(x)e(-xy)\,dx$. The omitted tails are smaller than any fixed power of $P^{-1}$ by rapid decay. Write $j=dh-aq$. Then $j\ne0$, since $q$ prime exceeds $d$ and $h/q$ is not an integer. Also
$$
 j\equiv-aq\pmod d,\qquad (j,d)=1,\qquad |v-Pj/(dq)|\le P^\xi.       \tag{4}
$$
Conversely (4) for $j\ne0$ gives an allowed $h$ on prime $q$ because $|j|\ll P^{A+\xi}Q/P<q$. Thus the summand in (4) can also be defined on unrestricted positive integers $q$.

Work in the dyads of §2. If $r\ge r_0$ further group frequencies according to the **exact denominator** and use the following dual estimate on each group before summing their squared norms. When $r<r_0$ use the whole dyadic block as one group. Denote the group by $\mathcal C$. By (4), $1\le |j|\ll P^\xi DVQ/P$. Blocks where this is impossible are empty. By duality apply Cauchy in $q$ to $P^{-1}\sum_{\alpha}c_\alpha\widehat f(\alpha)$ for $\sum_{\alpha\in\mathcal C} |c_\alpha|^2=1$, then extend the nonnegative square to all integers $Q<q\le2Q$. After expansion the square is bounded by a constant times
$$
 \sum_{\alpha_1,\alpha_2}|c_1 c_2|\sum_{j_1,j_2}
 \frac1Q\left|\sum_{q\text{ satisfying (4) for both}}
          W_{12}(q)e\left(\frac Xq\left(\frac{j_2}{d_2}-\frac{j_1}{d_1}\right)\right)\right|.
$$
The two Fourier weights and $(Q/q)^2$ give a weight $W_{12}$ with uniformly bounded supremum and total variation because $Pj/(dq)-v$ is monotone and $\widehat W'$ integrable. The continuous restrictions in (4) specify an interval. The two congruences specify at most one class modulo $L=[d_1,d_2]$. Since $j\ne0$, a nonempty block has $Q\gg P^{1-A-\xi}$, and $L\ll P^{2A}$, so $Z=Q/L$ tends to infinity.

For $j_1/d_1=j_2/d_2$, equality in lowest terms gives $d_1=d_2,j_1=j_2$. The congruence forces $a_1\equiv a_2\pmod{d_1}$ and the simultaneous restrictions force $|v_1-v_2|\le2P^\xi$. Hence $\alpha_1,\alpha_2$ are within $2P^{-1+\xi}$ modulo one. There are $O(P^\xi)$ partners per frequency. The number of allowed $q$ at fixed $j$ is $O(1+QP^\xi/(DV))$ by (4), bounding the interval by $O(QP^\xi/V)$ first. The diagonal therefore costs at most
$$
 P^{O(\xi)}(DV/P+Q/P)
$$
by $2|c_1c_2|\le|c_1|^2+|c_2|^2$.

Otherwise set $Y=(X/Q)|j_2/d_2-j_1/d_1|$. We have $X/(QL)\le Y\ll (X/P)VP^\xi$. Along the progression the first derivative has size $\asymp YL/Q$ and the second $\asymp Y(L/Q)^2$. For $Y\le Q/(4L)$ use the monotone first derivative test, giving $O(1/(LY))$ after division by $Q$. For $Y>Q/(4L)$ use the second derivative test on the actual interval of length $O(P^\xi Q/(LV))$ in the progression variable. Here $LV\ll D^2V\ll P^{2A}\ll Q$. The two bounds for the normalized inner sum are respectively
$$
 \begin{cases}
 O(Q/X), &Y\le Q/(4L),\\[2mm]
 O\left(P^\xi\sqrt Y/(QV)+1/\sqrt{QL}\right), &Y>Q/(4L).
 \end{cases}                                                        \tag{5}
$$
Indeed the inverse derivative term in the second derivative test initially gives $1/(L\sqrt Y)$, bounded by $2/\sqrt{QL}$ in this range.

For each $j_1$, at fixed $\alpha_1,\alpha_2$, there are at most
$$
                O\left(P^{O(\xi)}(1+LQ/(DP))\right)
$$
values of $j_2$ to consider. Indeed when $V\gg P^\xi$ with a sufficiently large implied constant, the first interval of (4) has length $O(P^\xi Q/V)$, so $d_2v_2q/P$ on it varies by $O(P^\xi DQ/P)$, and (4) for $j_2$ allows the same error. For smaller $V$ the original bound on $|j_2|$ gives this interval length directly for $j_2$. Further, consistency of the congruences in (4) forces
$$
            j_2\equiv a_2\overline{a_1}j_1 \pmod{(d_1,d_2)}.
$$
The modulus is $d_1d_2/L\asymp D^2/L$, giving the stated number of choices.

## 4. Counting the terms

The diagonal cost from §3 must be multiplied by the number of groups. By (1), after summing that cost the exponent is at most
$$
       \theta-1+\max(A-r_0,2A-1/2)<0
$$
up to $O(\xi)+o(1)$. For all remaining terms Cauchy gives $\sum |c_1c_2|\le|\mathcal C|$ in each group, so the total multiplier is $|\mathcal B|\le P^{A+o(1)}$, with no extra factor from (1).

For the first case of (5) use $2(A+\theta-1)$ for the exponent of the number of pairs of $j$ values, giving exponent at most
$$
       A+2(A+\theta-1)+\theta-5/3<0
$$
up to $O(\xi)+o(1)$. In the second case of (5) put $J=DVQ/P$. Each pair of frequencies contributes at most
$$
       P^{O(\xi)}J\left(1+\frac{LQ}{DP}\right)
             \left(\frac{P^{T/2}}{Q V^{1/2}}+\frac1{\sqrt{QL}}\right).
$$
Here $L$ depends on the two frequencies. The following are upper exponents **including** the multiplier $P^{A+o(1)}$, up to $O(\xi)+o(1)$.

* For the first term $1$ in the first parenthesis, the exponents for the two derivative terms are bounded respectively by
$$
              2A-1+T/2,\qquad 2A+t/2-1-r/2
$$
using $DV\ll P^A$ and $L\gg D$. The first is negative. The second is at most $-.001$ for $t\le.842+r$.
* When $r\ge r_0$, $L=d\asymp D$ in each group and $LQ/(DP)\ll1$. For $r<r_0$ retain the second term $LQ/(DP)$. Its two costs have exponents at most
$$
            3A/2+3r_0/2+\theta-2+T/2,\qquad 2A+3\theta/2-2,
$$
since $V^{1/2}L\ll P^{A/2}D^{3/2}$ and $V\sqrt L\ll P^A$. Both are negative.

### The residual range of the inverse derivative term

Only $t>.842+r$ remains for the cost $2A+t/2-1-r/2$. Hence $r\le .069$, $L\ll D^2$, and $LQ/(DP)\ll1$. A fixed $j_1$ admits at most $P^{O(\xi)}$ partners $j_2$. We still have $Y>Q/(4L)$. Put
$$
            E=\frac{XL}{PQ}\ll P^{.68+2r-t}\le P^{-.093},\qquad
            F=E|v_1-v_2|.
$$
On the simultaneous intervals of (4),
$$
 \frac{j_2}{d_2}-\frac{j_1}{d_1}
               =\frac qP(v_2-v_1+O(P^\xi)).
$$
Thus $F\gg1$, $Y\asymp X|v_1-v_2|/P$, $V\gg P^{.093}$ and $|j_1|\asymp J$. The derivative of the phase with respect to the variable in the progression is
$$
 -\frac{XL}{q^2}\left(\frac{j_2}{d_2}-\frac{j_1}{d_1}\right)
  =\frac{XL(v_1-v_2)}{Pq}+O(EP^\xi)
  =\frac{C_*}{j_1}+O(EP^\xi),
 \qquad C_*=\frac{XL(v_1-v_2)d_1v_1}{P^2}.
$$
For the last equality use (4) to replace $1/q$ by $d_1v_1/(Pj_1)$ with relative error $O(P^\xi/V)$ and use $F\ll EV$. In particular $C_*$ depends on the two frequencies but not on $j_1,j_2$.

The number of $j_1$ with $C_*/j_1$ within $2P^{-.06}$ of an integer is
$$
                    O(JP^{-.06}+F).
$$
Indeed $|C_*/j_1|\asymp F$ on this range. On each interval of fixed sign its derivative in $j_1$ has magnitude comparable to $F/J$. At most $O(F)$ integers occur, each costing $O(1+JP^{-.06}/F)$ choices. Outside this set, the phase derivative stays at distance at least $P^{-.06}$ from integers on the entire interval for each $j_2$. It is monotone, so the first derivative bound costs $O(P^{.06}/Q)$ after normalization. This is $O(P^{-.06}/\sqrt{QL})$, since $Q/L\gg P^{t-2r}$ and $t-2r>.77$.

Consequently the inverse derivative term costs at most its earlier bound times
$$
             P^{O(\xi)}(P^{-.06}+F/J),\qquad
             F/J\ll \frac{XL}{DQ^2}\ll P^{1.68+r-2t}.
$$
The two resulting exponents are at most $2A+\theta/2-1-.06<0$ and $2A-1+1.68-3t/2+r/2\le-.005-r$. The other derivative term of (5) was already controlled without restricting $j_1$.

All margins are fixed, so taking $\xi$ sufficiently small proves (3).

## 5. The local count

For the full $f$ with coefficients $\log q$ on $(\sqrt P,P^\theta]$ use (3) on dyads, losing only powers of $\log P$. On the frequencies in $\mathcal B$, Fourier inversion and Cauchy give a uniform contribution $o(P)$ to $f*\mathbf1_I$, since $\sum|S|^2=Rm\le O(P^2)$. On the other frequencies the squared norm of this convolution component over the cyclic group is
$$
 \le P^{2-A+o(1)}\sum_x |f(x)|^2\le P^{3-A+o(1)}
$$
because $f$ is supported on an interval of length $6P$ and is $O(\log P)$ there by the divisor log identity and Mertens. Take $X$ in the intersection of the specified height range and the interval in question. On it the cyclic convolution is exactly $F_\theta(N)$, by the support choice and absence of aliasing. The positive lower bound from §1 now gives at most $P^{1-A+o(1)}$ such heights, as claimed.

At one prescribed restricted height, the same proof gives the necessary inequality
$$
 \Re\left(\frac1R\sum_{\alpha\notin\mathcal B}
  \widehat f(\alpha)S(\alpha)e(-N\alpha)\right)> .0036P
$$
where $\alpha$ ranges over the grid and $f$ includes all prime dyads as in §3. This isolates a signed contribution on the frequencies where the prime sum is small. The local count still allows a prescribed exceptional height.

## 6. Allowing the rank to vary

For large $Y$, count **distinct** even heights $N$ in one interval of length $Y$ for which at least one rank $P\in[Y,2Y]$ satisfies the hypotheses, including $5/3\le\log_P N\le1.68$. The bound is still $Y^{.711+o(1)}$.

Take $\rho=10^{-4}$ and cover the rank range by a bounded number of intervals $[x,(1+\rho)x]$ with $x\ge Y$. Retain only the indices through $x$. In the proof of §1 at this fixed cutoff, a base in $(x,P]$ occurs at most once across all retained rows because it exceeds their width. It cannot occur twice in one row since $N<x^2$ for large $Y$. The prime number theorem bounds the extra logarithmic mass divided by $x$ by $\rho+o(1)$. Also $\log_x N=\log_P N+O(1/\log x)$, which changes the endpoint bounds by $o(1)$. Equivalently the upper profile at cutoff $x$ is used in a right neighbourhood of $1.68$, covered by its range through $2$. The forcing margin remains greater than $.0036$ for all sufficiently large $Y$. The strict negative exponents in §§2–4 survive the change of $T$ by $O(1/\log x)$. The grid and the centre are chosen once per interval of ranks. Section 5 bounds the count there, and summing over these finitely many intervals proves the claim. This counts heights, with no multiplicity for the number of successful choices of the cutoff.

## 7. A uniform consequence at one height

Write $f_q(x)=W((x-X)/P)(\mathbf1_{q\mid x}-1/q)$ for the function of §3 on a single prime. Uniformity in the coefficients in (3) gives some $c'>0$ such that
$$
 \sum_{\sqrt P<q\le P^\theta}(\log q)
 \left|\frac1R\sum_{\alpha\in\mathcal B}\widehat f_q(\alpha)
                  S(\alpha)e(-N\alpha)\right|
 \ll P^{1-c'} .
$$
For fixed $N$ choose each coefficient of modulus one to align the phase of the inner sum, normalizing the logarithmic weight by $\log P$. Apply (3) on dyads, followed by Cauchy and Parseval as in §5. The estimate thus allows the moduli to be selected after looking at $N$. The remaining contribution in §5 is still signed and no pointwise bound of the required strength is known here.
