# A square supported on products of small primes for the consecutive-gap test

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Pointwise comparison proposed for independent review
- **Inputs** Bombieri–Vinogradov, Mertens, the prime number theorem and [consecutive gaps](chatgpt-2026-12-19-adjacent-gaps.md)
- **Checks** [Rational certificate](../../scripts/adjacent_selberg_20261219.py)

Use all the lists and weights of the consecutive-gap note. Write $K_*=1.68$, $R_*=K_*-.954=.726$. For every even $P^{5/3}\le N\le P^{K_*}$ and all sufficiently large $P$,
$$
 G_\sigma(I)\le\frac1M\sum_d v_d B_d<.438362
 \qquad\text{simultaneously for every }\sigma>0.              \tag{1}
$$
This improves $.4422$ without any support assumption. The target $.150$ for $\sigma=36$ remains open. The new ingredient is an exact second moment identity for logarithmic divisor sums of arbitrary fixed degree, with all moduli in the Bombieri–Vinogradov range.

## 1. A finite moment identity

Write $t_p=\log_P p$ for prime $p$ and fix $0<T<1/4$. For each odd prime index $i\le P$ set
$$
 A_n(i)=\sum_{p_1,\ldots,p_n\mid N-i}
   \mathbf1_{\prod_{p\in\{p_1,\ldots,p_n\}}p\le P^T}
               \prod_{j=1}^n t_{p_j},\qquad A_0(i)=1.
$$
The tuples are ordered, all entries prime and repetitions allowed even when the row is squarefree. The cutoff counts each distinct prime once. Define $\mathbb E$ as the sum over these indices divided by $M=P/\log P$. Uniformly in $N$, for fixed nonnegative integers $m,n$ with $m+n>0$,
$$
       \mathbb E A_m A_n
         =T^{m+n}\left(1+\frac{mn}{m+n}\right)+o(1).           \tag{2}
$$
The constant moment is $1+o(1)$.

To prove (2), partition the $m+n$ labeled positions according to equality of their primes. The first $m$ positions are red and the other $n$ blue. The modulus of the simultaneous divisibility condition is squarefree and at most $P^{2T}$. The number of tuples per modulus is bounded in terms of $m+n$, since each prime of the modulus must occur. We may discard indices $i\mid N$ at cost $o(1)$ since each $A_j\le K_*^j$. Primes dividing $N$ can then be omitted, and restoring the discarded indices for tuples coprime to $N$ has the same negligible cost. Bombieri–Vinogradov thus gives the product of $1/(p-1)$ for the distinct primes in the tuple, with total normalized error $o(1)$.

For a block $B$ of size $j$ in the partition, the corresponding limiting measure is $t^{j-1}dt$ on $[0,T]$, by Mertens applied to $t_p^j/(p-1)$. Omitting $p\mid N$ has uniformly negligible cost by splitting at $(\log P)^2$. Requiring distinct primes between blocks does not change the limit since each one-dimensional atom is $O(1/\log P)$ and the masses are bounded. The two linear cutoff boundaries have measure zero, ignoring a vacuous cutoff if one color is empty.

If there are $a$ red and $b$ blue positions in single-color blocks, let $d=m+n-a-b$ count positions in mixed blocks. The simplex integral of the product of these measures equals
$$
 \frac{T^{m+n}}{(m+n)!}\binom{a+b}{a}\prod_B(|B|-1)! .        \tag{3}
$$
For $d>0$ fix the sum $z$ of the variables belonging to mixed blocks. Their density contributes $z^{d-1}/(d-1)!$ apart from the block factorials, and the two single-color groups contribute $(T-z)^a/a!$ and $(T-z)^b/b!$. Integration gives (3). For $d=0$ the two simplex integrals are independent and give the same expression.

The product of block factorials counts permutations whose cycles are exactly these blocks. The sum from permutations with no mixed cycle gives $T^{m+n}$. For $i,j\ge1$ the number of permutations on $i$ red and $j$ blue labels with every cycle mixed is
$$
 i!j!\binom{i+j-2}{i-1}.
$$
Indeed the bivariate exponential generating function of all permutations is $1/(1-x-y)$, and the single-color cycles have generating function $1/((1-x)(1-y))$. Separating the sets of labels in these cycles leaves $(1-x)(1-y)/(1-x-y)=1+xy/(1-x-y)$ for the mixed cycles.

Choose the $i,j$ mixed labels among $m,n$ and permute the remaining labels separately by color. Thus the additional contribution in (3), after dividing by $T^{m+n}$, is
$$
 \binom{m+n}{m}^{-1}
 \sum_{i=1}^m\sum_{j=1}^n
 \binom{i+j-2}{i-1}\binom{m+n-i-j}{m-i}
      =\frac{mn}{m+n}.
$$
For $mn>0$ each fixed $i+j$ contributes $\binom{m+n-2}{m-1}$ to the sum by Vandermonde, with $m+n-1$ possible sums. An empty color contributes zero to this extra term. This proves (2).

For any fixed real polynomial $f(x)=\sum f_n x^n$, put $U_f=\sum f_n A_n$. The identity gives the useful form
$$
           \mathbb E U_f^2=f(T)^2+\int_0^T t f'(t)^2\,dt+o(1).
                                                                  \tag{4}
$$

## 2. The certificate

Let $X_i=\sum_{p\mid N-i,\ p\le P^{2T}} t_p$ over distinct primes. Then $0\le X_i\le K_*$ and $\mathbb E X_i=2T+o(1)$ by the same one-prime calculation. Since $A_n(i)\le X_i^n$, a polynomial with $f_n\le0$ for $n\ge1$ satisfies $U_f(i)\ge f(X_i)$.

Take $k=.268$, $c=R_*-kK_*$ and $h=c/(1-k)>1/4$. Let $f$ be the Taylor polynomial through degree $16$ at zero of $\sqrt{c}\sqrt{1-x/h}$. Every nonconstant coefficient is negative. Consequently for $0\le X_i\le h$,
$$
 U_f(i)\ge f(X_i)\ge\sqrt{c-(1-k)X_i}\ge0.
$$
This also holds at $h$ by continuity. For $X_i>h$ the quantity under the last root is negative and a nonnegative square already suffices. In all cases,
$$
               (R_*-X_i)_+\le U_f(i)^2+k(K_*-X_i).
$$

Every listed row has $X_i\le x_d$ because its other two primes exceed $\sqrt P$. It occurs in only one list, and $v_d\le R_*-X_i$. This proves (1) upon averaging and using (4). More precisely, first let $P\to\infty$ for fixed $T$, then let $T\uparrow1/4$. The rational checker evaluates
$$
          f(1/4)^2+\int_0^{1/4}t f'(t)^2\,dt+k(K_*-1/2)
             <.438362 .
$$
The common coefficient $\sqrt c$ disappears upon squaring. The checker also verifies the mixed-cycle sum for all positive degrees used. The argument only controls the weighted first moment. A stronger test could exploit the actual distances between consecutive entries.
