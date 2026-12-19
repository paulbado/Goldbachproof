# Single large factors in a fixed divisibility class

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, local normalization
- **Status** Transfer of prior proposed estimates for independent review. The three variants have different inputs.
- **Dependencies** [Progression setup and terminal estimate](chatgpt-2026-12-19-smooth-layer.md), [absolute completion](chatgpt-2026-12-19-first-rank.md), [factorable case](chatgpt-2026-12-19-short-hybrid.md), [signed determinant calculation](chatgpt-2026-12-19-dispersion.md). The last two variants use [Iwaniec, Theorem 1 and the sentence after (9)](https://bibliotekanauki.pl/articles/1393119.pdf).

## Statement

Fix odd squarefree $w$ and suppose $(w,N)=1$, $N$ even, $5/3\le K=\log_P N\le1.70$. Let $M=P/\log P$, $I_w$ the odd prime indices $i\le P$ with $i\equiv N\bmod w$, and $t_q=\log_P q$. For fixed $.94\le a<1$ the following is the tail estimate needed when normalizing the score:
$$
 \frac{\varphi(w)}M \sum_{i\in I_w}\sum_{q\mid N-i,\ q\le P\ {\rm prime}}
                 (t_q-a)_+
 \le \int_a^1(1-a/t)G_K(t)\,dt +o_w(1).                    \tag{1}
$$
The choices of $G_K$ in order of increasing input are
$$
 \frac{12}{5-K-2t},\qquad \frac{12}{6-K-3t},\qquad
 \frac{36}{18-4K-7t}.
$$
The first uses Selberg's square and absolute Kloosterman completion. The second adds the factorable linear sieve. The third also uses the signed periodization and two differences of the dispersion proposal. Claim (1) only needs fixed $w$. One can take limits over the finite subsets of a fixed primorial after the limit in $P$.

## 1. The phase after including the progression

On $Q<q\le 2Q$, $Q=P^t$, $.94\le t\le1-\tau$, write $n=N/2$ and use a smooth nonnegative compactly supported majorant $W$ of $[0,1]$ with integral arbitrarily close to one. Primes $q\mid N$ cost at most $\log N$ in logarithmic weight. All remaining indices satisfy $i\equiv N\bmod wq$. For a sieve divisor $d$ coprime to $2w$ and smaller than $Q$, Poisson summation on the odd multiples of $d$ in that class gives
$$
 \frac{P}{2dwq}\sum_{h\in\mathbb Z}(-1)^h
   \widehat W\left(\frac{hP}{2dwq}\right)e(hn\bar d/(wq)).
$$
Here $e(x)=\exp(2\pi i x)$. The inverse is modulo $wq$. All frequency cutoffs in the original arguments are multiplied by the fixed factor $w$. The divisor blocks and smooth Fourier separation are otherwise unchanged. On the enlarged $q$ sum after Cauchy the combined phase is $e(nk\bar m/(wq))$ with $m$ the local modulus, $(m,wq)=1$, and $k$ the frequency determinant. Reciprocity gives
$$
 e(nk/(wmq))\,e(-nk\bar w\bar q/m).                        \tag{2}
$$
Both inverses in this formula are modulo $m$. In particular there is no extra restriction $(q,w)=1$ needed in the enlarged sum. The identity extends to $m=1$ by taking the modular phase to be one.

Put $n'=n/w$ as a positive real and $n_m=n\bar w\bmod m$. Completion in $q$ has the oscillatory integral of the dispersion note with $n'$ in place of $n$, and Kloosterman sum $S(-n_m k,-j;m)$. The complete sum bound for frequency $j$ after division by $\sqrt m$ is $\ll P^{o(1)}(j,m)^{1/2}$. On every nonzero determinant block with $n'/(mQ)$ larger than a fixed power of $P$, the absolute bound therefore remains
$$
 \left|\sum_{(q,m)=1} W_1(q/Q)e(nk\bar m/(wq))\right|
           \ll_w P^{o(1)}\sqrt{n'|k|/Q}.                    \tag{3}
$$
Here $W_1$ is the fixed smooth majorant used after Cauchy. This follows from the stationary frequency range $j\asymp n'|k|/Q^2$ and the second derivative estimate as in §3 of the first-rank calculation. A negative determinant is handled by conjugation.

## 2. The Selberg variant

Use the Selberg square of the smooth-layer calculation with divisors below $P^{\lambda/2}$ coprime to $2w$, now with $\lambda=(5-K-2t)/6-\eta$ and small fixed $\eta>0$. Its denominator is at least $\varphi(w)\lambda\log P/(4w)$ by the radical argument there. The zero frequency after summing $\log q$ over the dyad costs at most
$$
            (2/\lambda+o(1))M(\log 2)\int W/\varphi(w).
$$
Small prime indices below the sieve cutoff cost $O(P^{\lambda/2}\log N)$. For a divisor block $d\asymp D\le P^\lambda$, keep $0<|h|\le H=10wDQP^{-1+\xi}$. Empty blocks have negligible tail. The zero determinant costs at most $P^{o(1)+O(\xi)}\sqrt{PQ}$ by the counting in the first-rank proof. For a nonzero determinant $m\ll D^2$, $|k|\ll HD$, and $K-t-2\lambda\ge 2/9$. Thus (3) applies. After division by $P^2$, the contribution to the Cauchy square is bounded by
$$
 \ll_w P^{o(1)+O(\xi)} H^2 \sqrt{NHD/Q}/Q .
$$
The exponent before the frequency losses is at most $3\lambda+t+(K-5)/2=-3\eta$. Taking $\xi$ small gives power saving. This proves the first dyadic bound on sending $\eta$ and the excess of $\int W$ to zero.

## 3. Factorable variants

Sift the odd integers in the displayed class using primes not dividing $2w$. For large $P$, $z=P^{\lambda/2}<Q$ exceeds the fixed prime factors of $w$. The local density is $1/p^j$ for every sifted prime power. The product condition and the prime-power condition of the linear sieve hold exactly as for $w=1$ since finitely many primes are deleted. For the continuous main term $P\int W/(2wq)$, the sieve product acquires the factor $w/\varphi(w)$, giving the same overall factor $1/\varphi(w)$ as above. The level-set integration in the dispersion note applies since the bilinear coefficients are independent of the sifting sequence. Use its squarefree restriction on $rs$, which now also implies $(rs,w)=1$.

For the ordinary estimate take $\lambda=(6-K-3t)/6-\eta$. In the factorable calculation of short hybrid §1, replace the small splitting slack there by $\zeta=\min(\eta/10,(1-t)/2)$, so $S_*=P^{1-t-\zeta}$ and $R_*=P^\lambda/S_*$. The diagonal saves a power since $PQS_*=P^{2-\zeta}$. Here $m\ll R_*^2 S_*$ and $K-t-2\lambda\ge2/9$. With $H_*=10wP^\xi R_*S_*Q/P$, the Cauchy square divided by $P^2$ away from the diagonal costs at most
$$
 P^{O(\xi)+o(1)}H_*^2\sqrt{NH_*R_*/Q}/Q
$$
by (3). The exponent before frequency losses is $-3\eta+\zeta/2<0$.

For the signed version use the factorizations and slack of dispersion §3. In its §1 replace the real phase parameter by $n'$ and the complete sum parameter by $n_m$ as in (2). The periodic factors in $k$ still have the same two coprime periods and the same product bound from Weil–Estermann. The differentiations use only the positive real phase parameter. The sign $(-1)^h$ is unchanged, and the periodization of $h_1v-h_2u=k$ in §2 of that note is unchanged, apart from multiplying the truncation length by $w$. The bound $H\ll_w R$ on each block is sufficient for the sum of Fourier norms there. All fixed power margins in §3 persist since $\log_P w=o(1)$. This transfers the third profile with the same dependencies as that proposal.

Finally the terminal blocks $P^{1-\tau}\le Q\le P$ for small $\tau$ cost $O_w(\tau)+o(1)$ in (1) by the terminal estimate of the smooth-layer note. Summing the compact dyadic range against $1-a/t$ and then sending $\tau$ to zero gives (1). None of these steps places a restriction on the factorization of $N-i$ other than the indicated divisibility.
