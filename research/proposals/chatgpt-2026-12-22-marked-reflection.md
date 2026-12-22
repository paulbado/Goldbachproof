# Marked divisors in the reflected short interval of Wall II

- **Author (lane):** ChatGPT, research for PI Idriss Olivier Bado
- **Date:** 2026-12-22
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / Wall II / uniform large factor at a fixed even height
- **Status:** proposal with proofs of the candidate count and Type I estimate. Type II lower bound open. No claim of a proof of Wall II, Lemma Ω or Goldbach.
- **Assumptions:** classical Bombieri–Vinogradov, classical prime number theorem and Möbius cancellation, Mertens product formula. Precise forms and references below. No assumed distribution conjecture.
- **Dependencies:** Goldbach/WilliamsonMurII.lean (BadFamily), docs/residual-region.md §7.11 (scope), scripts/check_marked_reflection.py. Independent of FA, FA-D and the previous-rank filter.

## Statement

Let $P$ tend to infinity and let $N$ be **any even integer** with
$P^{5/3}\le N\le P^2$. Put $L=\log P$. Fix an integer $r\ge1$ and
$0<\alpha_1<\dots<\alpha_r<\gamma<1$ with $\gamma>1/2$. Set
$z=\exp(L^\gamma)$. Let $\mathcal A$ consist of products $a=p_1\cdots p_r$ with

$$
 \exp(L^{\alpha_i})<p_i\le\exp(2L^{\alpha_i}),\qquad
 p_i\text{ prime},\quad p_i\nmid N .
$$

The bands are disjoint and below $z$ for sufficiently large $P$.
Let $\mathcal C$ consist of triples $(\ell,a,m)$ with $\ell$ prime in
$(P/2,P]$, $\ell\nmid N$, $a\in\mathcal A$, and
$N-\ell=am$, where $m$ is squarefree and has no prime factor $\le z$.
There is at most one such triple per row, since $a$ is the entire part of
$N-\ell$ supported on primes $\le z$, including multiplicity. Also
$a=P^{o(1)}$ and $m\ge(P^{5/3}-P)/\max a>P$.

Write $\gamma_E$ for Euler's constant and put

$$
 \mathfrak S(N)=2\prod_{p>2}\left(1-\frac1{(p-1)^2}\right)
                    \prod_{p\mid N,\ p>2}\frac{p-1}{p-2},
 \qquad C_r(N)=\tfrac12\mathfrak S(N)(\log 2)^r .
$$

The following estimates hold uniformly in the stated $N$ range.

1. The number of distinct candidate rows is
   $$|\mathcal C|=(1+o(1))\frac{e^{-\gamma_E}C_r(N)P}{L\log z}.\tag{1}$$
2. Fix $u,v>0$ with $u+v<1/2$, let $U=P^u$, $V=P^v$, and set
   $B_V(b)=\sum_{p\mid b,\ p>V}\log p$ over prime divisors.
   Define the signed sum
   $$R_{u,v}=\sum_{\mathcal C}\log\ell
       \sum_{\substack{db=m\\d>U,\ b>V}}\mu(d) B_V(b).$$
   For every fixed $A>0$,
   $$W:=\sum_{\mathcal C,\ m\ {\rm prime}}\log\ell\log m
       = C_r(N)P+R_{u,v}+O_A(P/L^A).\tag{2}$$
   All implied constants can also depend on the fixed parameters. For example
   $r=1,\ \alpha_1=1/3,\ \gamma=3/4,\ u=v=0.24$ are admissible.

If BadFamily holds then $W=0$, since a prime $m>P$ is forbidden. Thus it
forces $R_{u,v}=-C_r(N)P+O_A(P/L^A)$ for every fixed choice above.
There is no bound here ruling out this negative value.

### Origin and scope of the transfer

The idea of choosing a divisor with one auxiliary prime per band comes from
[OpenAI's weighted dilation graphs](https://github.com/openai/math/tree/main/preprints/Weighted-Dilation-Graphs-Smooth-Shifted-Primes-and-Totient-Fibers-September-24-2026)
and the marked statistics in [the prime-predecessor paper](https://github.com/openai/math/tree/main/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026),
§§3, 6–7. Its Theorem 1.1 samples $p-1$ with $p$ prime. The present shift and
the short range of $\ell$ are different. [W. Aquila, Theorem B](https://hexagonmath.org/pdf/2611.00959v1#page=3)
already studies $N-p=ah$ with bands, conditional on a reflected estimate
and other inputs. That theorem takes $x\ge\delta N$ for a fixed $\delta>0$,
whereas here $x=P/2=o(N)$. None of those analytic conclusions is invoked.
[OpenAI's inverse Goldbach theorem](https://github.com/openai/math/blob/main/lean/docs/013.md)
concerns eventual equality of a sumset with the primes. BadFamily does
not supply its complementary residue supports.

## Proof or derivation

### 1. A prime indicator and the two ranges

For squarefree $m>V$,

$$
 \sum_{db=m}\mu(d)B_V(b)
 =\sum_{\substack{p\mid m\\p>V}}\log p\sum_{d\mid m/p}\mu(d)
 =1_{m\ {\rm prime}}\log m .
$$

In fact this identity with distinct prime divisors holds for arbitrary $m>V$.
The part $d>U$ is exactly $R_{u,v}$. On the remaining part $I$ use
squarefreeness to write
$$
 B_V(m/d)=\log(m/d)-\sum_{\substack{p\mid m/d\\ z<p\le V}}\log p .\tag{3}
$$
Every divisor $d$ is free of primes $\le z$ and coprime to $N$. In (3)
the auxiliary prime $p$ also satisfies $p\nmid N$.

We may extend the right hand side of (3) in $I$ to all rough $m$,
retaining its displayed formula even for nonsquarefree $m$. To see this,
count rows for which $s^2\mid N-\ell$ for a prime $s>z$. Up to $P^{2/3}$
there are $O(P/z+P^{2/3})$ by spacing. Above that cutoff write
$N-\ell=ks^2$ with $k\le N/P^{4/3}\le P^{2/3}$. For each $k$ there are
at most $1+P/\sqrt{kN}$ possible roots, giving $O(P^{2/3}+P^{1/3})$
in total. The same uniqueness of $a$ holds on rough rows. Their divisor
counts satisfy $\tau(m)\le 2^{2L/\log z}$. The cost is therefore
$$
 \ll (P/z+P^{2/3})L^2\exp(O(L^{1-\gamma}))\ll_A P/L^A
$$
since $\gamma>1/2$. This also permits the same extension in the candidate count.

### 2. Uniform progression average, including repeated prime labels

Write $Z=\prod_{p\le z,\ p\nmid N}p$ and
$$
 D_z(a)=\prod_{\substack{p\le z\\p\nmid aN}}\left(1-\frac1{p-1}\right)
         \prod_{p\mid a}(1-1/p).
$$
The prime 2 is absent from $Z$ because $N$ is even. For $f=d$ or $dp$
in (3) we have $(f,NZ)=1$. In the second case the condition is
$dp\mid m$, including when $p\mid d$. To count rows with $f\mid m$
and $(m,Z)=1$, truncate inclusion-exclusion at $\omega(t)<k$ for
$t\mid Z$, with $k=\lceil(\log L)^2\rceil$. Bonferroni bounds the absolute
error on each row by the unsigned sum for $\omega(t)=k$. Apply this
bound **before** the signed sum in $d$. In both sums the progression is
$$\ell\equiv N\bmod aft .$$
This remains the modulus when $t$ shares a prime with $a$, since $t$ divides
the quotient $m$. We have $(t,f)=1$. The class is reduced, and all moduli
are at most $P^{u+v+o(1)}$ because $a z^k=P^{o(1)}$.

Here are details of the error after summation. Choose fixed
$u+v<\lambda<1/2$. In the truncated sums replace the $\log\ell$-weighted
prime count in each progression of modulus $q=aft$ by $dx/\varphi(q)$
integrated over $P/2<x\le P$. A further weight $\log((N-x)/(ad))$ has
supremum and total variation $O(L)$ there. Partial summation costs a
fixed power of $L$. The omitted primes dividing $N$ cost $O(1)$ terms
per progression since $N\le P^2$, negligible over $P^{\lambda+o(1)}$
tuples. For a fixed modulus at most $O(\tau_4(q))$ tuples occur, where
$\tau_j$ counts ordered factorizations into $j$ positive integers.
This includes the unsigned boundary error. If $E(q)$ is the maximum
prime count discrepancy from $\mathrm{Li}(x)/\varphi(q)$ over reduced
classes and $2\le x\le P$, then
$$
 \left(\sum_{q\le P^\lambda}\tau_4(q)E(q)\right)^2
 \le \sum_{q\le P^\lambda}E(q)
           \sum_{q\le P^\lambda}\tau_4(q)^2 E(q).
$$
The first factor saves arbitrary logarithms by Bombieri–Vinogradov.
For the second use $E(q)\ll P\tau(q)/q$ and
$\sum_{q\le P}\tau_4(q)^2\tau(q)/q\ll L^{O(1)}$ by the Euler product
(local term $1+32/p+O(p^{-2})$). Thus all such errors are $O_A(P/L^A)$.

For the progression main terms use
$\varphi(aft)=\varphi(f)\varphi(at)$. The full signed $t$-sum of
$\varphi(a)/\varphi(at)$ equals $D_z(a)$. The absolute tail starting
at $k$ is bounded by
$$
 \sum_{j\ge k}\frac{1}{j!}
 \left(\sum_{2<p\le z}\frac1{p-1}\right)^j\ll_A L^{-A}.
$$
This also handles the Bonferroni boundary. The other absolute sums cost
only log powers, using $\varphi(dp)\ge\varphi(d)\varphi(p)$,
$\sum_{n\le P}1/\varphi(n)\ll L^{O(1)}$ by the Euler product, and the
same bound for the $a$-sum. Thus the integrated density for each
$(a,f)$ is $D_z(a)/(\varphi(a)\varphi(f))$ with the stated aggregate error.
For counting $\mathcal C$ take $f=1$ and the same proof.

### 3. The uniform Möbius sums

For $e=1$ or a prime $z<e\le V$ coprime to $N$, put
$$
 F_e(s)=\sum_{(d,NZ)=1}\frac{\mu(d)\varphi(e)}{\varphi(ed)}d^{-s}
       =\frac{H_e(s)}{\zeta(1+s)},\qquad \Re s>0 .
$$
The Euler factors of $H_e$ at primes $p$ are
$$
 \begin{cases}
 (1-p^{-1-s})^{-1}, &p\le z\ \text{or}\ p\mid N,\\
 1, &p\mid e,\\
 1-\dfrac{1}{p-1}\sum_{j\ge1}p^{-j(1+s)}, &\text{otherwise}.
 \end{cases}
$$
The middle case accounts for $p\mid d$ when $e=p$. With
$\sigma=1/\log z$ and $H_e(s)=\sum h_e(k)k^{-s}$ we have
$\sum|h_e(k)|k^\sigma\ll L^{O(1)}$ uniformly. Indeed $p^\sigma\le\exp(1)$
up to $z$, so these primes cost $\exp(O(\log\log z))$. The primes dividing
$N$ above $z$ cost $\exp(O(L z^{-1+\sigma}))$ and the remaining absolute
factors have summable errors $O(p^{-2+\sigma})$.

Consequently for each $A>0$, writing $c_e(d)$ for the coefficients of $F_e$,
$$
 \sum_{d\le U}c_e(d)\ll_A L^{-A},\qquad
 -\sum_{d\le U}c_e(d)\log d=H_e(0)+O_A(L^{-A}).\tag{4}
$$
Indeed convolve $h_e$ with $\mu(n)/n$. For $k\le\sqrt U$ the sums of
$\mu(n)/n$ and $-\mu(n)\log n/n$ up to $U/k$ are respectively 0 and 1 up
to arbitrary log savings, by the classical Möbius estimate and partial
summation (the values follow from $1/\zeta(1+s)=s+O(s^2)$ at zero).
The rest, including the tail in $H_e(0)$, costs
$L^{O(1)}U^{-\sigma/2}$, which saves arbitrary logarithms since $\gamma<1$.

### 4. Constants and conclusion

For the first term of (3), apply (4) with $e=1$ to the integral
of $\log((N-x)/a)-\log d$. For the subtracted term use the first bound
in (4) with $e=p$ and sum $\log p/\varphi(p)$ at logarithmic cost.
The interval has length $P/2$. We obtain
$$
 I=\frac P2 H_1(0)\sum_{a\in\mathcal A}\frac{D_z(a)}{\varphi(a)}
         +O_A(P/L^A).
$$
For $p\le z$ outside $aN$ the local product is
$\frac p{p-1}(1-1/(p-1))=1-1/(p-1)^2$. At $p\mid a$ it is 1.
At $p\mid N$ it is $p/(p-1)$, including 2. Consequently
$$
 H_1(0)D_z(a)=\mathfrak S(N)
     \prod_{p\mid a}\left(1-\frac1{(p-1)^2}\right)^{-1}.
$$
After dividing by $\varphi(a)$ the band factors are
$(p-1)/(p(p-2))=1/p+O(1/p^2)$. Their sums over each stated band
are $\log 2+O_A(L^{-A})$, by partial summation of the prime number
theorem with log savings at the band endpoints. Omitted divisors of
$N$ cost $O(L\exp(-L^{\alpha_i}))$. Also $\mathfrak S(N)$ is bounded
below by a positive constant and above by a log power. This proves (2).
For (1), the $\log\ell$-weighted count has the same main term divided
by $H_1(0)$, from Section 2. Mertens gives
$H_1(0)\sim \exp(\gamma_E)\log z$, since the factors above $z$ change
this by $1+O(L/z)$. Finally $\log\ell=L+O(1)$.

### References for the classical inputs

- Bombieri–Vinogradov in the integer max-over-classes, max-over-endpoints
  form, as stated in [Dey and Savalia, introduction (1.1)](https://arxiv.org/pdf/2301.12669#page=1).
  The $q=1$ case, applied at the band endpoints with an arbitrarily large
  fixed log saving, also suffices for the prime number theorem used here.
- Classical Möbius bound, [Green and Tao, *Quadratic uniformity of the Möbius function*, Example 1, (1.1)](https://arxiv.org/pdf/math/0606087#page=2).
- Mertens product, [Diamond and Pintz, *Oscillation of Mertens' product formula*, (1.1)](https://www.numdam.org/article/JTNB_2009__21_3_523_0.pdf#page=2).

## First unsupported estimate / gaps

For just one fixed parameter choice and fixed $B>0$ it would suffice to prove,
uniformly in even $N$ in the band, that
$$
 R_{u,v}\ \ge\ -C_r(N)P+P/L^B . \tag{5}
$$
Then take $A>B$ in (2). A prime quotient is impossible under BadFamily.
For one band there is also a simple numerical sufficient condition
$$R_{0.24,0.24}\ge -0.457P .\tag{6}$$
Indeed $C_1(N)\ge C_2^{\rm twin}\log 2>0.4571$, where
$C_2^{\rm twin}=\prod_{p>2}(1-(p-1)^{-2})$. A rational lower certificate
uses the product over primes up to 1000 times
$\prod_{n\ge1000}(1-n^{-2})=999/1000$ for the tail, and
$2\sum_{j=0}^{5}3^{-2j-1}/(2j+1)<\log 2$. Thus (6) gives
$W\ge (0.0001-o(1))P$. The script checks the rational inequality.
Neither (5) nor (6) is proved. The Type I calculation does not resolve the parity problem.
For a composite $m$ the Type II term cancels the Type I term exactly on
that row. Even the full leading term in (2) can be cancelled. The proposed
test requires a special shape of the cofactor and is only sufficient for
exclusion. It would not by itself give the positive proportion in Lemma Ω.
The asymptotic proof supplies no effective cutoff. There is no Lean
verification here.

## Quantitative gain (or quantified obstruction)

A bad height forces this same negative main term to arbitrary fixed
logarithmic precision for **every** fixed split $u+v<1/2$. In fact
$R_{u,v}-R_{u',v'}=O_A(P/L^A)$ for every two such splits, even without
badness, by subtracting (2). Changing only the cutoffs cannot give a
leading-order improvement. The count (1) remains large even under the
bad-family assumption. The unresolved issue is the arithmetic of the
quotients in that set.

The diagnostic uses small toy bands and checks exact log coefficients.
In 674 samples there are 27,772 divisor identities, 56,380 Bonferroni
checks, 3,240 rational local-factor checks, and 43 samples with a
candidate but no prime quotient. For $P=127,N=11302$ take bands
$\{3,5\},\{7,11\}$ and $z=11$. The only candidate has
$\ell=109,\ a=21,\ m=533=13\cdot41$. This is a counterexample to
inferring prime extraction from nonemptiness alone, not to an asymptotic
theorem. In fact $11302-67=105\cdot107$ and $11302-109=21\cdot13\cdot41$.
The finite samples play no role in the asymptotic argument.

## Next action

Test the reflected bilinear estimate with the actual constraint
$N-P\le adb<N-P/2$ and $\ell=N-adb$ prime. A dyadic box $d\asymp D$
allows only $O(1+P/(aD))$ values of $b$ per $d$. Any imported
estimate using $N/(aD)$ instead incurs a potential factor $N/P$.
In particular a bound for intervals of length comparable with $N$
does not settle (5).
