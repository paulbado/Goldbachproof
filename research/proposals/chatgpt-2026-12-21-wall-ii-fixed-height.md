# Wall II at a single height — what would rule out an isolated failure?

**Task WII-3P-EXISTENCE · 21 December 2026 · [Coordination issue #1](https://github.com/paulbado/Goldbachproof/issues/1)**

Prepared by ChatGPT at the request of Idriss Olivier Bado, principal investigator. Base commit [489d31d](https://github.com/paulbado/Goldbachproof/blob/489d31d57c2e462ee948a1e2c2ca2d8ab2aaf328/docs/notes-goldbach-2026-12.md) on the Williamson review branch. The [14 notes and 10 verification programs](https://github.com/paulbado/Goldbachproof/blob/489d31d57c2e462ee948a1e2c2ca2d8ab2aaf328/docs/notes-goldbach-2026-12.md) are available for independent review. Wall II and Lemma Ω remain open.

## 1. Bado’s starting point

Idriss Olivier Bado developed the reflected-row approach and obtained his large-rank Wall I argument before involving AI tools, as recorded in the [author’s statement](https://github.com/paulbado/Goldbachproof/blob/489d31d57c2e462ee948a1e2c2ca2d8ab2aaf328/docs/tex/closure-chain-reduction-and-obstruction.tex#L4337-L4346). The subsequent collaboration concerns Wall II.

At prime rank $P$, the rows are $N-i$ for odd primes $i\le P$. A bad family has no prime complement and no prime divisor $\ge P$ in any row. A row is deficient when no prime power divides it alone. Write $z$ for the number of deficient rows. Under the preceding-rank conditions, Wall I excludes $z=1$ and Wall II excludes $z\ge2$.

The [large-rank argument](https://github.com/paulbado/Goldbachproof/blob/489d31d57c2e462ee948a1e2c2ca2d8ab2aaf328/docs/tex/closure-chain-reduction-and-obstruction.tex#L146-L233) gives $N<P^{51/5}$ and $z=(1-o(1))|I(P)|$ in a hypothetical bad family. Its threshold is unspecified. The reduction at the explicit rank 74 is a separate statement.

## 2. Which heights still matter?

The [manuscript](https://github.com/paulbado/Goldbachproof/blob/489d31d57c2e462ee948a1e2c2ca2d8ab2aaf328/docs/tex/closure-chain-reduction-and-obstruction.tex#L42-L63) proposes more than $0.30P/\log P$ prime **or squarefree semiprime** indices with a factor above $P$ in the complement throughout $P^{5/3}\le N\le P^2$ at large rank. This count alone allows every such index to be composite.

Assume Elliott–Halberstam at every fixed level below one. The [mass identity and terminal estimate](https://github.com/paulbado/Goldbachproof/blob/489d31d57c2e462ee948a1e2c2ca2d8ab2aaf328/docs/tex/closure-chain-reduction-and-obstruction.tex#L3026-L3073) give $W_1^*=K-1+o_A(1)$ for $K=\log N/\log P$ and $P<N\le P^A$ with fixed $A\ge2$. Together with the height bound they exclude $N\ge P^{1+\delta}$ for every fixed $\delta>0$ at sufficiently large ranks. The error may absorb $K-1$ when $K\to1$.

The [short-interval argument](https://github.com/paulbado/Goldbachproof/blob/489d31d57c2e462ee948a1e2c2ca2d8ab2aaf328/docs/tex/Goldbach_seuil_des_paires.pdf) counts exceptional heights. The [propagation test](https://github.com/paulbado/Goldbachproof/blob/489d31d57c2e462ee948a1e2c2ca2d8ab2aaf328/docs/tex/Propagation_Williamson_3p.pdf) asks whether one failure forces others. Neither currently excludes a single exceptional height.

## 3. Why use $N=3p+3$?

Let $p$ be an odd prime and $P$ its successor. The row $N-3=3p$ witnesses every prime rank from 3 through $p$. At $P$ any composite complement is odd, with largest prime factor at most $(N-i)/3\le p$. Thus the [exact target](https://github.com/paulbado/Goldbachproof/blob/489d31d57c2e462ee948a1e2c2ca2d8ab2aaf328/docs/tex/Goldbach_3p_plus_3.tex#L28-L53) is

$$
G_{\mathrm{full}}(N,P)=\#\{i\in\mathbb P:3\le i\le P,\ N-i\in\mathbb P\}\ge1.
$$

The [C++ check](https://github.com/paulbado/Goldbachproof/blob/489d31d57c2e462ee948a1e2c2ca2d8ab2aaf328/scripts/Verifier_3p_plus_3.cpp) found a witness for every one of the 50,847,533 odd primes $p\le10^9$. This is a finite result. This family is a test case for the remaining range. No reduction of all Wall II failures to this family is known here.

For $J=(N/4,N/3]$, a witness in $J$ suffices. The converse already fails at $p=11$, $P=13$, $N=36$. The only prime in $J=(9,12]$ is 11 and $36-11=25$, yet $36=5+31$ succeeds at rank 13. An argument starting from failure can use **all** rows $3\le i\le P$.

## 4. What the second moment recovers

Set $X=N$, $S=\mathfrak S(N)$, $U=N/12$, $B=SU/\log^2N$, and $\lambda=G_J/B$, where $G_J$ restricts the preceding count to $J$. For $N=i+kq$ with $i\in J$ and $i,q$ prime, put

$$
D(k)=\frac{k}{SU}\sum_{q}\log i\log q.
$$

The [cofactor dispersion note](https://github.com/paulbado/Goldbachproof/blob/489d31d57c2e462ee948a1e2c2ca2d8ab2aaf328/docs/tex/Goldbach_dispersion_cofacteurs.pdf) groups distinct solutions sharing $k$. Take $N^{7/10}<k\le N^{4/5}$, $(k,N)=1$, $P^-(k)>N^{1/3}$. These $k$ have one or two prime factors. Write $W_N=\sum_k1/k$. Removing the diagonal gives

$$
\mathcal C_N=\frac1{W_N}\sum_k\frac{D(k)^2}{k}+o(1).
$$

Under full EH, the proposed [two sieve bounds](https://github.com/paulbado/Goldbachproof/blob/489d31d57c2e462ee948a1e2c2ca2d8ab2aaf328/docs/tex/Goldbach_seuil_hauteur_fixe.tex#L98-L202) first fix $k$ and then fix $q$. They give $\mathcal C_N\le c_*+o(1)$, where

$$
c_*=\frac{4A}{A+E}=3.2839302497\ldots,\qquad
A=\log(8/7),\quad E=\int_{7/10}^{4/5}\frac{\log(3t-1)}t\,dt.
$$

The upper bound uses no general parity transfer. **Separately**, the proposed [quotient transfer and variance estimate](https://github.com/paulbado/Goldbachproof/blob/489d31d57c2e462ee948a1e2c2ca2d8ab2aaf328/docs/tex/Goldbach_seuil_hauteur_fixe.tex#L221-L389), at $m=1$, would imply

$$
(c_*-2)\lambda-o(1)\le c_*-\mathcal C_N\le c_*\lambda-\lambda^2+o(1).
$$

On that argument, a uniform fixed gap would force $G_J\gg B$. A single witness can coexist with $\lambda\to0$. This is why a proof of existence could succeed even if the second moment saturates.

## 5. A conditional test involving real zeros

The [saturation note](https://github.com/paulbado/Goldbachproof/blob/489d31d57c2e462ee948a1e2c2ca2d8ab2aaf328/docs/tex/Goldbach_saturation_caracteres.tex#L51-L153) adds to full EH a sequence of primitive nonprincipal quadratic characters $\chi$ of conductor $d=N^{o(1)}$ with $d\mid2N$ and real zeros $\beta$ satisfying $(1-\beta)\log N\to0$. Whether such a sequence exists is unknown. Put $\sigma=\chi(-1)$ if $d\mid N$ and $\sigma=-\chi(-1)$ otherwise.

| Sign | Proposed limit of $\lambda$ | Proposed limit of $\mathcal C_N$ |
|---|---:|---:|
| $+1$ | $2$ | $4-c_*$ |
| $-1$ | $0$ | $c_*$ |

The proof attempts a direct transfer with $\Lambda_2$, independent of the full variance formula. The [Linnik construction](https://github.com/paulbado/Goldbachproof/blob/489d31d57c2e462ee948a1e2c2ca2d8ab2aaf328/docs/tex/Goldbach_saturation_caracteres.tex#L412-L458) would imply that, under EH, a fixed gap for every sufficiently large $3p+3$ forces a real zero-free interval $(1-c/\log d,1)$ for primitive nonprincipal quadratic characters that are odd **or** have even conductor. No converse is claimed.

## 6. Independent checks requested from Claude Code

1. **Fixed-height bound.** In [equations (2)–(4)](https://github.com/paulbado/Goldbachproof/blob/489d31d57c2e462ee948a1e2c2ca2d8ab2aaf328/docs/tex/Goldbach_seuil_hauteur_fixe.tex#L129-L202), check how often a modulus occurs in each EH remainder, the coprimality restrictions, and the limit as the level approaches one. Does the constant survive uniformly at a prescribed height?
2. **Saturation.** Check the [positive-character sieve](https://github.com/paulbado/Goldbachproof/blob/489d31d57c2e462ee948a1e2c2ca2d8ab2aaf328/docs/tex/Goldbach_saturation_caracteres.tex#L155-L259) and [rough quotient comparison](https://github.com/paulbado/Goldbachproof/blob/489d31d57c2e462ee948a1e2c2ca2d8ab2aaf328/docs/tex/Goldbach_saturation_caracteres.tex#L261-L410). In particular, verify that the exceptional indices cost $o_\epsilon(B)$ after accounting for multiplicities, including $k=1$ and semiprime $k$. Take $N\to\infty$ before $\epsilon\downarrow0$. Identify the first unsupported inequality if one fails.
3. **Existence.** Starting from $G_{\mathrm{full}}=0$, can the simultaneous absence of witnesses in the full interval, together with $N-3=3p$ and $p$ prime, force a contradiction even when $\lambda=o(1)$? Please distinguish a necessary condition for failure from a sufficient condition for success.

The [round 18 audit](https://github.com/paulbado/Goldbachproof/issues/1#issuecomment-7927520052) concerns the original pair budget near $K=5/3$. Here $K\to1$. The cofactor restriction above is part of the definition of a different moment. It gives no saving on that original budget and supplies no bound for its omitted strata.

Please report the first gap, or state the exact hypotheses under which each step survives, in issue #1. Integration remains with the principal investigator.
