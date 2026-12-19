# Common prime-index differences at many distinct exact gcds

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** A proposed necessary condition for independent review. No individual height is excluded.
- **Checks** [Rational margins and divisor identities](../../scripts/aligned_gaps_20261219.py)
- **Inputs** The positive mass after truncation in [cofactor selection](chatgpt-2026-12-19-cofactor-selection.md) (11), the elementary Selberg square of [shift anti-concentration](chatgpt-2026-12-19-shift-anticoncentration.md) §2, Mertens and the prime number theorem. An alternative replaces the cofactor-selection input by the [adjacent-gap](chatgpt-2026-12-19-adjacent-gaps.md) lower bound and the [small-part sieve](chatgpt-2026-12-19-cofactor-cdf.md).

## 1. A simultaneous configuration

Assume $N$ is even, $5/3\le\log_P N\le1.68$, and every prime divisor of every $N-i$ for odd prime $i\le P$ is at most $P$. Let $C$ be the internally deficient set of the adjacent-gap note, $L=\log P$, $J=\log L$, $\rho=\varphi(N)/N$ and choose any fixed
$$
  0<\alpha\le.95,\qquad \beta>0,\qquad \alpha+\beta\le.98,\qquad T=\exp(L^{\alpha+.02}).
$$
For sufficiently large $P$ there are a squarefree integer $S\le T$ and four sets with these properties.

| Set | Cardinality | Elements |
|---|---:|---|
| $\mathcal B$ | $>P^{.067}$ | positive bases $b$ coprime to $S$ |
| $\mathcal U$ | $\lfloor L^{\alpha}\rfloor$ | distinct prime divisors $s$ of $S$ in one dyadic interval |
| $\mathcal V$ | $\lfloor L^{\beta}\rfloor$ | positive even integers $t$ coprime to $S$ |
| $\mathcal H$ | $\lfloor\sqrt J\rfloor$ | positive even $h<36\rho L^2$ |

For **every** $(b,s,t,h)$ in the Cartesian product, put
$$
            d=bs,\qquad k=(S/s)t,\qquad \Delta=bSt .
$$
Then $P^{.0671}<d\le P^{.499}$, $(d,N)=1$ and $T/L^{10}<k\le T^2<\exp(L^{\alpha+.03})$. There are more than $P^{.432}$ starts $m$ per combination such that
$$
   m+e=q_e r_e,\qquad i_e=N-d(m+e)\in C,
   \quad \sqrt P<q_e<r_e\le P,\qquad e\in\{0,h,k,k+h\}.
$$
All twelve displayed primes per start can be required to be distinct across the entire selection. The two pairs with quotient gap $h$ are **consecutive** in the full $C$ list of cofactor $d$. Every two of these four complementary rows have exact gcd $d$.

In particular the four prime indices are
$$
             i_0,\quad i_0-dh,\quad i_0-\Delta,\quad i_0-\Delta-dh .
$$
For each fixed $(b,t)$ the same prime-index difference $\Delta$ occurs for all $s$ and $h$. Its realizations include $\lfloor L^{\alpha}\rfloor$ distinct row gcds, even for one fixed $h$. The values $\Delta$ may be taken distinct for different $(b,t)$. The long quotient difference $k$ is subpolynomial in $P$. Only the short difference $h$ is required to lie in the original consecutive window.

For example, $(\alpha,\beta)=(.25,.73)$ gives $k<\exp(L^{.28})$. The choice $(.49,.49)$ allows $\lfloor L^{.49}\rfloor$ different row gcds at each common difference and the same number of translations. These choices give separate conclusions.

A version independent of cofactor selection replaces $.0671,.067,.432$ by $.05,.049,.450$, respectively. This version has the same four simultaneous sets with the corresponding changed base count and multiplicity.

## 2. Many choices of the two shifts

Write $M=P/L$ and let $a=.0671$ or $.05$ as appropriate. In both cases the positive consecutive edges with $P^a<d\le P^{.499}$ have total count $\gg M$. For the first case use (11) of cofactor selection and the bound one on each weight. In the second case $G_{36}(C)>.1502$. By the small-part estimate, the cumulative number of listed indices with $x_d=\log_P d\le x$ in units $M$ is at most $-2\log(1-2x)+o(1)$. Integrating with the decreasing weight $.726-x_d$ up to $.05$ shows that the small-cofactor contribution is at most
$$
                .10+.452\log(10/9)+o(1)<.1477.
$$
Indeed each starting index has a unique list and $d$ is its complete small part. In either case drop edges touching an index at most $P^{.999998}$. This costs $o(M)$ because every index has degree at most two. The remaining prime indices exceed every quotient prime, by the construction of $C$.

For a fixed $d$ put $Y=P/d$. We use the following uniform upper bound. For $j=2$ or $4$ distinct nonnegative offsets $e\le2T$, the number of starts in an interval of length $Y$ satisfying the displayed prime conditions at those offsets (with index primes above $P^{.999998}$) is
$$
                            \ll Y J^{2j}/L^{2j}.                    \tag{1}
$$
For clarity, sift $m+e$ and $N-d(m+e)$ at all these offsets, with the elementary upper square at $Y^{1/3}$. All retained primes are larger. Outside the prime divisors of the nonzero integer
$$
 D=dN\prod_{e<e'} (e'-e)\prod_{e\ne e'}(N-d(e-e'))
$$
there are $2j$ distinct roots. Here $D$ has polynomial size because $T=P^{o(1)}$. One may omit all primes dividing $D$ and all primes up to $2j$ from the sieve. For each remaining prime $p$ the local denominator weight $2j/(p-2j)$ dominates $(1-1/p)^{-2j}-1$ by Bernoulli's inequality. Grouping $2j$ harmonic variables by the radical of their product gives a denominator
$$
 \gg_j (\log Y)^{2j} \prod_{p\mid D\ {\rm or}\ p\le2j}(1-1/p)^{2j}
 \gg_j (L/J)^{2j}.
$$
Indeed extracting the forbidden prime parts in each variable costs at most the inverse local factors shown. For the last inequality use Mertens up to $L^2$ and the polynomial size of $D$ above $L^2$. The remainder of the square is $O(\sum_{n<Y^{2/3}}(6j)^{\omega(n)})\ll Y^{2/3}(1+L)^{6j}$, negligible since $Y\ge P^{.501}$. This proves (1).

Let $E_{d,h}$ be the set of starting products of retained consecutive edges with gap $h$. Use the measure $1/(dL)$ on $d$ and uniform probability on the integers $1\le h\le18L^2$, allowing empty sets. These ranges include all the necessary shifts since $\rho\le1/2$. For a sufficiently small absolute $c>0$, the cells
$$
                             |E_{d,h}|\ge c Y/L^4
$$
have measure $\gg J^{-4}$. Indeed cells below the cutoff cost $O(cM)$ in total, while (1) bounds each other cell.

## 3. Choosing prime factors of the cofactors

Call the cells just retained heavy. We shall choose a single product $S$ before looking for the long gaps. This makes it possible to prescribe a different step $S/s$ at each prime factor $s$ of $S$.

Take a union $\mathcal P$ of full dyadic prime intervals covering $L^3<p\le\exp(J^7)$, with endpoints within a factor two of the indicated ones at the extremes. Then $\sum_{p\in\mathcal P}1/p=6\log J+O(1)$ by Mertens. The total $1/(dL)$ mass of $d\le P^{.499}$ with no such prime factor is at most
$$
 \frac1L\prod_{p\le P^{.499},\,p\notin\mathcal P}(1-1/p)^{-1}
                    \ll J^{-6}.
$$
Thus the heavy cells with some $s\in\mathcal P$ dividing $d$ still have mass $\gg J^{-4}$. This works even for $N$ divisible by many small primes.

Write $d=bs$ and let $B$ comprise all integers $P^a/(2\exp(J^7))<b\le P^{.499}$. Use normalized harmonic probability on $B$, and the same uniform short-shift domain as above. The sum of $1/(bL)$ over $B$ is bounded above and below by absolute positive constants. Counting a heavy cell once for each such prime divisor gives
$$
      \sum_{s\in\mathcal P}\frac1s\Pr_{b,h}((bs,h)\text{ heavy})
                                    \gg J^{-4}.
$$
Therefore some dyadic prime interval has mean heavy probability $\gg J^{-5}$, also under uniform probability on its primes because the weights $1/s$ are comparable there. Each interval has $\gg L^3/J$ primes by the prime number theorem. Take the $\lceil L^{\alpha+.01}\rceil$ primes of largest heavy probability in this interval, call their set $U$, and put $S=\prod_{s\in U}s$. We have
$$
     \log S\le \lceil L^{\alpha+.01}\rceil(J^7+\log2)<L^{\alpha+.02}.
$$
Under uniform probability on $U$ the mean heavy probability stays $\gg J^{-5}$. Requiring $(b,S)=1$ costs $O(|U|/L^3)=o(J^{-5})$ by summing the harmonic masses of multiples of the prime factors. Also $(h,S)=1$ automatically for large $P$.

## 4. A different step for each prime

For each heavy $(d,h)=(bs,h)$ just retained take $r=S/s$. Split the interval of possible starts into intervals of length at most $rT$ and split each one by its residue classes modulo $r$. There are at most
$$
                  r(1+Y/(rT))\le2Y/T
$$
parts since $rT\le T^2=P^{o(1)}$ and $Y\ge P^{.501}$. Cauchy on the occupancies gives at least
$$
             |E_{d,h}|^2 T/(4Y)-|E_{d,h}|/2\gg Y T/L^8
$$
unordered pairs of starts in the same part. Each has difference $k=rt$ with $1\le t\le T$. Removing $t\le T/L^{10}$ costs at most $|E_{d,h}|T/L^{10}$, which is negligible. The remaining four offsets $0,h,k,k+h$ are distinct.

By (1) with $j=4$, each $t$ contributes $O(Y J^8/L^8)$ pairs. Hence a fraction $\gg J^{-8}$ of the integers $1\le t\le T$ each support $\gg Y/L^8$ such configurations. Indeed one first discards the $t$ contributing less than a sufficiently small constant times $Y/L^8$. Every configuration has both short edges consecutive. Requiring $(t,S)=1$ removes only $O(|U|/L^3)$ of the full domain in relative terms. Also $t$ is even since $k$ is even and $r$ odd.

Call the resulting quadruples $(b,s,t,h)$ good. Under the product of harmonic probability on $B$ and uniform probabilities on $U$, the integers $1\le t\le T$ and the original short-shift domain, their density is
$$
                                 \gg J^{-13}.                       \tag{2}
$$
The long index gap at a good quadruple is $d k=b s(S/s)t=bSt$. The choice of residue classes is what makes this independent of $s$.

## 5. Common neighbors and global disjointness

If a relation has density $\delta$ on a probability space times a uniform set of size $n$, at least $\delta/2$ mass on the first space has degree at least $\delta n/2$. For $m\le\delta n/4$, a uniformly sampled $m$-element subset lies entirely in any such neighborhood with probability at least $(\delta/4)^m$, by sampling without replacement. Thus some subset of $m$ different entries has common neighbors of mass at least $(\delta/4)^{m+1}$.

Apply this observation successively to (2).

1. Fix $\lfloor\sqrt J\rfloor$ short shifts. The remaining density on the other three domains is at least $\exp(-O(\sqrt J\log J))=L^{-o(1)}$.
2. Fix $\lfloor L^\alpha\rfloor$ primes from $U$. This is possible since $|U|\ge L^{\alpha+.01}$. The remaining density on the bases and translations is at least $\exp(-L^{\alpha+.01})$ for large $P$.
3. Fix $\lfloor L^\beta\rfloor$ translations from the integers up to $T=\exp(L^{\alpha+.02})$. The remaining harmonic probability on $B$ is at least $\exp(-O(L^{\alpha+\beta+.01}))=P^{-o(1)}$.

Every base in this common neighborhood works for all combinations. The largest normalized atom on $B$ is at most $P^{-a+o(1)}$, so there are at least $P^{a-o(1)}$ such bases. Keep $\lfloor P^{.067}\rfloor+1$ of them, or $\lfloor P^{.049}\rfloor+1$ for the alternative. To keep all $bt$ distinct across choices, after choosing $b$ avoid the at most $|\mathcal V|^2$ values $bt/t'$ among subsequent bases. The fixed slack in the base exponent absorbs this cost. The cofactors $bs$ are distinct for different $(b,s)$ by the identity $\gcd(bs,S)=s$. Since $S$ is odd, $k$ even implies $t$ even.

Finally at each combination select $\lfloor P^{.432}\rfloor+1$ starts, or $\lfloor P^{.450}\rfloor+1$ for the alternative. Each cell supplies $\gg P/(d L^8)$ candidate starts. Within one start the four products are pairwise coprime because their nonzero differences are smaller than $\sqrt P$. The four index primes are different and exceed all quotient primes. Across the whole construction the total number of displayed primes is $P^{.499+o(1)}$. At fixed $d,h,k$, a previously chosen quotient prime $p$ rules out at most $4(1+P/(dp))\ll\sqrt P/d$ candidate starts. Hence even at the last choice the number ruled out is $P^{.999+o(1)}/d=o(P/(d L^8))$. A reused index would have its unique small part $d$ and the same quotient product, thereby reusing quotient primes already excluded. This proves global disjointness and all claims.

The auxiliary gap $k$ can exceed the original consecutive window. The argument supplies no pointwise upper bound ruling out this simultaneous configuration at an exceptional height.
