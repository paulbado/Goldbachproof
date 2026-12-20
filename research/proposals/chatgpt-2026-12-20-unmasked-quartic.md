# A fourth-moment test with no exceptional-height masks

**Wall II · 20 December 2026 · proposed reduction for review**

[CRT and Fourier checks](../../scripts/unmasked_quartic.py) · [Pair bound](chatgpt-2026-12-20-crt-frequencies.md)

This uses the [prime logarithm identity](chatgpt-2026-12-20-semiprime-maximal.md) and the [terminal sieve](chatgpt-2026-12-20-prescribed-crt.md), with classical inputs only. 

> **Correction, 20 December 2026.** The [boundary calculation](chatgpt-2026-12-20-quartic-boundary.md) shows that the upper bounds proposed in (2) and §6 are **false**. The positive fourth moment includes even heights below $P$ outside Wall II. Already those heights force divergence, which survives the harmonic deletions. The necessary implications are retained below for reference. The revised localized test in §6 of the correction remains open.

## 1. The test

Let $L=\log P$, let $I$ be the odd primes through $P$ and put $m=|I|$. Partition
$$
             (\sqrt P L^{10}, P/L^{14}]
$$
into $J\ll L$ consecutive doubling blocks, the last possibly clipped. Write $Q$ for the left endpoint of a block and $q\sim Q$ for primes therein. Define on residues
$$
 f_q(a)=\frac{\log q}{P}\mathbf1_{a\ne0}
       \left(\#\{i\in I:i\equiv a\pmod q\}-\frac{m-1}{q-1}\right).
$$
This has mean zero even though the zero class is removed. Write
$$
 B_q(h)=\sum_{i\in I}e(-hi/q)-1+\frac{m-1}{q-1}
 \qquad(0<h<q),\qquad e(x)=\exp(2\pi\mathrm i x).
$$

Take $H=P^2/L^{24}$ and $K_0=L^6$. The deterministic centers are $T=jH/2$ for integers $0\le j\le\lceil 2P^2/H\rceil$. For each ordered quadruple of distinct primes in one block put $D=q_1q_2q_3q_4$. For integer $k$ coprime to $D$ let $h_v$ be the nonzero residue
$$
                h_v\equiv k(2D/q_v)^{-1}\pmod {q_v}.
$$
Consider the real sum
$$
 U_Q(T)=\frac H2
 \sum_{q_1,q_2,q_3,q_4\sim Q}^{\rm distinct}
 \frac{\prod_v\log q_v}{P^4 D}
 \sum_{\substack{K_0<|k|<2D/H\\(k,D)=1}}
  \left(1-\frac{H|k|}{2D}\right)e(kT/(2D))
          \prod_v B_{q_v}(h_v).                                     \tag{1}
$$
The two signs of $k$ give conjugates. A sufficient but **false** upper bound for a witness at every prescribed even height in the band is
$$
                    \max_T J^3 \sum_Q U_Q(T)\le .15+o(1).           \tag{2}
$$
One failure would make this statistic at least $128/(81\pi^2)-o(1)>.16-o(1)$. For the shorter initial band $P^{5/3}\le N\le P^{5/3}L/4$ one can instead use the **single center** $T=0$, $H=P^{5/3}L$ and $K_0=P^{.3}$. The hypotheses in (2) do not select heights by an unknown failure condition.

## 2. Preserving the mass at one height

Put $A_Q(x)=\sum_{q\sim Q} f_q(x)$. Uniformly for even $P^{5/3}\le N\le P^2$,
$$
                  \sum_Q A_Q(N)=\log_P N-1-W_1(N,P)+o(1).           \tag{3}
$$
Indeed the omitted lower strip of the prime logarithm identity costs $O(\log L/L)$ by Brun–Titchmarsh and Mertens. The omitted upper strip costs $o(1)$ by the proof of (5) of the terminal sieve note, summing only $O(\log L)$ dyads. For $q\nmid N$ the reference change has total cost
$$
 \ll P^{-1}\sum_{\sqrt P<q\le P}(\log q)(q^{-1}+m/q^2)=o(1).
$$
For $q\mid N$ the actual count at residue zero is one, and $\sum_{q\mid N}\log q\le2L$ handles the removal.

Use the nonnegative weight $w(u)=(\sin(\pi u)/(\pi u))^2$ extended by continuity. Its Fourier transform is $(1-|t|)_+$. At a prescribed height $N$ there is a center with $|N-T|\le H/4$, giving $w((N-T)/H)\ge8/\pi^2$. For the shorter band this holds at zero. By Hölder and (3) a failure forces
$$
 J^3\sum_Q V_Q(T)\ge\frac{8}{\pi^2}(2/3)^4-o(1),\qquad
 V_Q(T)=\sum_{n\in\mathbb Z}w((2n-T)/H) A_Q(2n)^4.                  \tag{4}
$$

## 3. The fourth-moment diagonal

Write $d(x)=\sum_{q\sim Q} f_q(x)^2$. By Parseval and the additive large sieve at the distinct fractions $h/q$,
$$
 \sum_{q\sim Q}\sum_{h=1}^{q-1}|B_q(h)|^2\ll Q^2m,\qquad
 \sum_{q\sim Q}\frac1q\sum_{a\bmod q}|f_q(a)|^2\ll L/P.             \tag{5}
$$
The correction in $B_q$ costs $O(Q^2(1+m/Q)^2)\ll Q^2m$ as $Q>\sqrt P$. On any progression $2n\equiv a\pmod d$ of odd modulus the weight in (4) sums to $O(1+H/d)$ by quadratic decay. For two distinct primes the classes combine modulo $qr$. For equal primes use $|f_q|\ll L/Q$ by integer counting. Consequently
$$
 \sum_n w((2n-T)/H)d(2n)^2
   \ll (H+Q^2)(L/P)^2+(L/Q)^2(H+Q)L/P\ll L^{-22}.                  \tag{6}
$$
This is uniform in the two choices of $H$ and the centers.

At a fixed even argument let $p_j=\sum_{q\sim Q} f_q^j$. The ordered distinct product sum is
$$
 A_Q^4-6A_Q^2 d+3d^2+8A_Q p_3-6p_4.
$$
The difference from $A_Q^4$ has absolute value $O(A_Q^2 d+d^2)$ since $|p_j|\le d^{j/2}$ for $j\ge2$. Averaging with (6) gives error $O(L^{-11}\sqrt{V_Q(T)}+L^{-22})$. This is an absorption estimate and does not assume a bound for $V_Q$.

## 4. Exact Fourier formula and removal of small numerators

For nonzero frequencies the coefficient in the expansion of $f_q$ is $(\log q)/(Pq)$ times $B_q(h)$. For distinct odd $q_v$ the frequency at argument $2n$ is a primitive fraction modulo $D$, with numerator $k$ determining all four $h_v$ by the congruences of §1. Poisson summation with the triangular transform of $w$ gives (1) with all $0<|k|<2D/H$. The use of even arguments accounts for both factors of 2. There is no zero mode.

For each fixed nonzero $k$, group $q_1,q_2$ into $d=q_1q_2$ and $q_3,q_4$ into $b=q_3q_4$. For a given first pair, the residues $(h_1,h_2)$ determine $b$ modulo $d$ by CRT because $(k,D)=1$. Since $Q^2< b,d\le4Q^2$, each such residue pair arises from $O(1)$ ordered second pairs by unique factorization. Hence
$$
     \sum_{\boldsymbol q}^{\rm distinct,(k,D)=1}
         |B_{q_1}(h_1)B_{q_2}(h_2)|^2
           \ll\left(\sum_{q\sim Q}\sum_{h=1}^{q-1}|B_q(h)|^2\right)^2
           \ll Q^4 m^2 .
$$
By symmetry and Cauchy the sum of the absolute products of four factors is also $O(Q^4m^2)$. Thus the total cost of the removed harmonics in one block is
$$
                  O(K_0 H L^2/P^2)=O(L^{-16})
$$
for the large window and $O(P^{-1/30}L^3)$ for the short one. This step is independent of the center.

Set $V=J^3\sum_Q V_Q(T)$ and $U=J^3\sum_Q U_Q(T)$. Combining the two removals by Cauchy over the blocks,
$$
                        |V-U|\ll L^{-9}\sqrt V+L^{-12}.
$$
Thus $U\ge(1-o(1))V-o(1)$ by Young's inequality. Together with (4) this proves the necessary condition for one failure.

The argument removes the diagonal and the low harmonics without assuming distribution at an exceptional height. The remaining oscillation in (1) is essential. Extending the per-numerator estimate by absolute values through $2D/H$ would cost order $Q^4L^2/P^2$ in one block, which is too large.

## 5. Also deleting nearby prime indices and moduli

There is a variant of (1)–(2) with both types of near-diagonal removed. Write
$$
 b_{q,i}(h)=\mathbf1_{i\ne q}\big(e(-hi/q)+1/(q-1)\big)
 \qquad(i\in I,\quad 0<h<q).
$$
Restrict (1) to $|q_u-q_v|>L$ for all distinct slots and replace the product of the four $B$ factors by
$$
            \sum_{\substack{i_1,\ldots,i_4\in I\\
                         |i_u-i_v|>L\ (u\ne v)}}\prod_v b_{q_v,i_v}(h_v).
$$
The same necessary lower bound and sufficient test hold for this modified sum.

To prove this use the array, evaluated at an even integer $x$,
$$
 y_{q,i}=\frac{\log q}{P}\mathbf1_{i\ne q}
   \left(\mathbf1_{q\mid x-i}-\frac{\mathbf1_{q\nmid x}}{q-1}\right).
$$
It has zero mean in $x$ modulo $q$ and nonzero Fourier coefficients $(\log q)/(Pq)$ times $b_{q,i}(h)$. Its row sums are $f_q(x)$. Write $g_i=\sum_q y_{q,i}$ and $F^2=d(x)+\sum_i g_i^2+\sum_{q,i}y_{q,i}^2$. Since $x\ne i$, summing absolute values over $q$ at fixed $i$ costs $O((L+\log(P+|x|))/P)$ by factoring $|x-i|$. Thus
$$
 \sum_n w((2n-T)/H) F(2n)^4\ll L^{-22}.
$$
Indeed (6) handles $d^2$. The rest is bounded by a constant times $m^2 P^{-4}$ times the weighted fourth moment of $L+\log(P+|2n|)$, which is $O(HL^4)$ by quadratic decay, since $|T|,H=O(P^2)$.

Here is a useful finite array inequality. For the sum of ordered fourfold products of $y$ in which both labels in any two different slots are more than $L$ apart in their respective coordinates, the error from $A_Q^4$ is
$$
                        O(L^6(F^2 A_Q^2+F^4)).
$$
Expand the forbidden pairs by inclusion–exclusion separately in the two coordinates. In each selected connected component of slots in either coordinate fix the integer differences along a spanning tree, discarding incompatible choices. There are at most $O(L^3)$ choices of differences for each coordinate system combined across its components. Extend the array by zero. Each slot is now an edge connecting its two component variables, with independently translated arguments of $y$. Every isolated edge contributes $A_Q$. In every other component sum over all degree-one variables first, keeping signs. Their edges give shifted one-variable factors $g_i$ or $f_q$. Each remaining variable occurs at least twice in the resulting factors, counting these unary factors. Bounding by absolute values, sum over each such variable by Hölder. For a variable occurring in $r\ge2$ factors, each of its $\ell^r$ norms is bounded by its $\ell^2$ norm. Iteration bounds the resulting expression by the product of the full $\ell^2$ norms, at most $F$ per nonisolated edge. There are at least two nonisolated edges for every nonempty restriction. This proves the claimed inequality. As in §3 the global error in (4) is $O(L^{-3}\sqrt V+L^{-12})$ from these deletions.

For low numerators, inclusion–exclusion in the index coordinate costs $O(L^3)$ cases. If there are at most two independent index components, the product sum for a fixed quadruple is $O(m^2)$ by counting. For four independent components the bound in §4 applies. For three components, one pair of indices has fixed difference and costs $O(m)$, and two singleton Fourier factors remain. For one singleton $q$, each specified residue $h=k(2rst)^{-1}\bmod q$ comes from $O(Q^2)$ ordered triples of the other primes. Indeed $rst$ lies in an interval of length $O(Q^3)$ and in one residue class modulo $q$, with at most six orderings. Thus by (5) the sum of squares of this singleton factor over quadruples is $O(Q^4m)$. Cauchy for the two singletons gives the required $O(Q^4m^2)$ after including the fixed-difference pair. Dropping the extra restrictions on moduli in these absolute bounds is harmless. The $O(L^3)$ cost therefore still gives an $o(1)$ global contribution in (4).

## 6. One sum with no height parameter on the original band

For the originally specified range with **fixed** $0<\varepsilon<1/3$ and upper endpoint $P^{2-\varepsilon}$ the center can be removed from the problem altogether. In (1) take
$$
             T=0,\qquad H=P^{2-\varepsilon/2},\qquad
             K_0=P^{\varepsilon/3}.
$$
Keep exactly the logarithmic prime cutoffs of §1. Then one failure anywhere in the specified band forces
$$
                     J^3\sum_Q U_Q(0)\ge16/81-o(1).                  \tag{7}
$$
Indeed $N/H\le P^{-\varepsilon/2}$, so the weight in (4) is $1-o(1)$ uniformly. Also $H\le P^2/L^{24}$ eventually, which suffices for the diagonal bound. In §4 the discarded harmonics cost $O(P^{-\varepsilon/6}L^2)$ per block, still negligible after multiplication by any fixed power of $L$. Section 5 therefore applies without change. In particular **no phase depending on the exceptional height occurs in this test**. The dependence on $\varepsilon$ in the lower cutoff on $P$ is essential.

The disproved estimate $J^3\sum_Q U_Q(0)\le .197+o(1)$ would suffice since $.197<16/81$. This is a sufficient condition on the remaining products of four prime exponential sums. The fourth power and the sum over blocks make it potentially stronger than the desired pointwise conclusion. The result does not give an upper bound for the original signed pair sum.

## 7. Reproduction

Run `python3 scripts/unmasked_quartic.py` from the repository root. The check covers the centering, the ordered distinct identity and the CRT phases, with a finite numerical comparison for the folded triangular transform. The asymptotic estimates are proved above. See the correction at the top for the failure of the global bounds.
