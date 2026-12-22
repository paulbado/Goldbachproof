# What Chebotarev majorants cost in Lemma Ω

- **Author (lane):** ChatGPT, research for PI Idriss Olivier Bado
- **Date:** 2026-12-22
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / Wall II / deterministic majorants for Lemma Ω
- **Status:** proved finite optimization and asymptotic obstruction for the specified strategy, pending independent review. The analytic estimate on the even characters is open.
- **Assumptions:** finite Galois correspondence, cyclicity of finite field units, Chinese remainder theorem, [Lenstra, Chebotarev Theorem 3.1 and cyclotomic example](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf#page=3). For the degree threshold use [Dey–Savalia, introduction (1.1)](https://arxiv.org/pdf/2301.12669#page=1), the classical Bombieri–Vinogradov estimate for primes, including its modulus 1 case. No GRH in either proof.
- **Dependencies:** docs/residual-region.md §7.11 for the target. scripts/check_chebotarev_cost.py for optional numerical checks.

## Statement

Fix distinct odd primes $q$ in a finite set $S$, with $q\nmid N$, and weights $w_q\ge0$. Write $K=\mathbf Q(\zeta_{\prod_{q\in S}q})$ and identify its Galois group with $\prod_q G_q$ where $G_q=(\mathbf Z/q)^\times$ has order $n_q=q-1$. The target is
$$
 f(x)=\sum_q w_q 1_{x_q=N\bmod q}.
$$
Fix a degree cap $D\ge1$. Allow any finite collection of Galois extensions $E_i/\mathbf Q$ of degree at most $D$, and form the common compositum with $K$. On its Galois group $\Gamma$ allow any signed sum $F$ of real class functions pulled back from the $E_i$, subject to $F(g)\ge f(g|_K)$ for **every** $g\in\Gamma$. The fields may be chosen after seeing $N$. For
$$
 d_q=\max\{d:d\mid n_q,\ d\le D\},\qquad m_q=n_q/d_q,
$$
the exact minimum of the normalized group mean over all these choices is
$$
 \boxed{\min \mathbf E_\Gamma F=\sum_q w_q/d_q.} \tag{1}
$$
This also handles mixed cyclotomic tests involving several moduli. A product of functions is covered if it factors through an allowed extension, or is a linear combination of allowed functions. Products of unrestricted degree are outside the assertion.

For the full Ω range $S=\{\sqrt P<q\le P:q\nmid N\}$ of primes and $w_q=\log q$, put $L=\log P$, $P^{5/3}\le N\le P^2$. If $D\le(1/2-\kappa)P$ for any fixed $0<\kappa<1/2$, the optimal **density main term** $\operatorname{Li}_2(P)\mathbf E F$ exceeds $P$ by an unbounded factor. Here $\operatorname{Li}_2(P)=\int_2^P dt/\log t$. At $D=\lfloor P/2\rfloor$ it is at most $(1+o(1))P$. This is a threshold for main terms under a common degree cap. It does not evaluate the actual finite prime sum.

## Proof or derivation

### 1. Positive dual weight against signed tests

Choose generators and identify each $G_q$ with the additive cyclic group of order $n_q$, translating its coordinate by the discrete exponent of the target residue solely in the notation for the kernel. On a cyclic group of size $n$ use
$$
 K_m(t)=m^{-1}\left|\sum_{u=0}^{m-1}\exp(2\pi iut/n)\right|^2 .
$$
For $1\le m\le n$ this is nonnegative, has average one and takes value $m$ at zero. Each nonconstant Fourier mode has an integer representative $0<|k|<m$. For $m=m_q$, the order $n_q/\gcd(n_q,k)$ exceeds $D$: otherwise this divisor would be at most $d_q$, forcing $\gcd(n_q,k)\ge m_q$.

Multiply these kernels centred at the target coordinates, and pull the product $W$ back to $\Gamma$. The map to the cyclotomic product is surjective. Every nonconstant character in $W$ has order greater than $D$ since its order is the least common multiple of the coordinate orders. Such a character is nontrivial on the kernel of restriction to each $E_i$, since otherwise it would factor through a group of order at most $D$. Its average on every coset of that kernel vanishes. Therefore
$$
 \mathbf E F=\mathbf E(WF)\ge\mathbf E(Wf)=\sum_q w_q m_q/n_q.
$$
For equality, independently in each coordinate take the indicator of the target coset in the cyclic quotient of order $d_q$. The corresponding subfield is Galois, has degree $d_q$, and the weighted sum is an admissible majorant. This proves (1) even against nonabelian auxiliary fields.

### 2. Why degree slightly below half the endpoint is expensive

Take $z=L^3$. In $((1-\kappa)P,P]$ there are $\gg_\kappa P/(L\log z)$ primes $q\equiv3\bmod4$ with $(q-1)/2$ free of prime factors $\le z$. We give the count because taking $(q-1)/2$ prime instead would require an unproved input.

For each odd squarefree product $e$ of primes up to $z$, the restrictions $q\equiv3\bmod4$, $q\equiv1\bmod e$ define a single reduced residue modulo $4e$. Use the lower Bonferroni sum through the least odd $r\ge100\log\log z$. Its moduli are distinct and at most $4z^r=P^{o(1)}$. Apply (1.1) at both endpoints with exponent 4. The total error is $O_\kappa(P/L^4)$. The main term is the logarithmic-integral increment divided by two times the alternating expansion of $\prod_{3\le s\le z}(1-1/(s-1))$ through order $r$, over primes $s$. By partial summation from the modulus 1 estimate,
$\sum_{3\le s\le z}1/(s-1)=\log\log z+O(1)$, so the product is $\asymp1/\log z$. The omitted absolute tail is at most
$\sum_{k>r}(2\log\log z)^k/k!=o(1/\log z)$ by $k!\ge(k/e_{\rm nat})^k$, where $e_{\rm nat}=\exp(1)$. This proves the count. Removing the primes dividing $N$ costs $O(1)$.

For these primes $(q-1)/2>D$ for large $P$. The integer $m_q$ divides $q-1$ and exceeds 2. Since $q-1$ is twice an odd integer free of prime factors up to $z$, $m_q>z$. Thus
$$
 \operatorname{Li}_2(P)\sum_q\frac{\log q}{d_q}
 \gg_\kappa \frac{P}{L}\cdot\frac{P}{L\log z}\cdot\frac{Lz}{P}
 = \frac{Pz}{L\log z}.
$$
For the converse every $q$ admits the quotient of order $(q-1)/2$, which identifies $N$ and $-N$. Thus the mean is at most $\sum_q2\log q/(q-1)=(1+o(1))L$ by PNT. The proof also works for a fixed upper cutoff $P/\mathcal T$ in place of $P$ with threshold $P/(2\mathcal T)$, for fixed $\mathcal T\ge1$, using the same argument at that endpoint. The obstruction need not survive a separate treatment of the sparse costly moduli.

### 3. The real cyclotomic quotient and the remaining margin

Let $I$ be the odd prime rows up to $P$. The indicator of the two classes $\pm N$ on units is exactly the Frobenius test in $\mathbf Q(\zeta_q+\zeta_q^{-1})$ of degree $(q-1)/2$. Among all combinations of proper subfields of this single cyclotomic field, (1) shows that its density cost of two classes is optimal. This follows by using $D=(q-1)/2$ for a single prime. For $q\mid N$ only $\ell=q$ is possible, giving total weight at most $\log N$.

For $q\in S$ extend multiplicative characters by zero and denote the principal one by $\chi_0$. Orthogonality gives the following one-sided bound for the exact sum of §7.11:
$$
 \Sigma_{\rm large}(N)\le (1+o(1))P+\mathcal E(N),\quad
 \mathcal E(N)=
 \sum_{q\in S}\frac{2\log q}{q-1}
 \sum_{\substack{\chi\bmod q,\ \chi(-1)=1\\\chi\ne\chi_0}}
 \overline{\chi(N)}\sum_{\ell\in I}\chi(\ell).
$$
Indeed the principal term is $\sum_{q\in S}2\log q\,(|I|-1)/(q-1)$, as each $q$ itself is omitted. This also accounts for ramification locally. The expression is real by conjugation. For $K_N=\log N/L$, a sufficient uniform bound for Ω would be
$$
 \mathcal E(N)\le (K_N-3/2-\sigma)P
$$
for some fixed $\sigma>0$ throughout the target range. At $K_N=5/3$ this leaves $1/6-\sigma$ in units of $P$. This is a **stronger** sufficient condition obtained by adding the opposite residue. It discards odd characters at a cost. No cancellation in the even-character sum has been proved here.

### 4. A price visible at finite height

For an odd prime $q\nmid N$ the two conditions are disjoint and
$$
 1_{q\mid N-\ell}+1_{q\mid N+\ell}=1_{q\mid N^2-\ell^2}.
$$
With $N=2200$, $P=101$, $q=13$ the first class contains $3,29$ and the reflected class contains $23,101$. In the character expansion the multiplier $1+\chi(-1)$ kills exactly the odd characters. A factor two describes the density, not the ratio of the two observed counts.

Let $A$ denote the exact Ω sum, $B$ the extra sum for $q\mid N+\ell$ omitting $q\mid N$, and $T=(\log N/\log P-1/2)P$. At $P=101$, $N=2272$, the previous prime is 97 and the witness is 41. One has
$$
 67.984<A<67.985,\qquad 53.675<B<53.676,\qquad
 118.633<T<118.634 .
$$
Thus $A<T<A+B$. The script scripts/check_reflection_cost.py checks the strict comparison by rational bounds for the series of twice the inverse hyperbolic tangent after removing powers of two. On the five blocks $P=101,211,401,1009,4001$, $X=\lceil P^{5/3}\rceil$, $X\le N\le2X$, it also enumerates the even previous-rank admissible heights. Out of 81,254 heights it finds 0 with $A\ge T$ and 98 with $A+B\ge T$ (floating-point census). This tests zero slack at finite sizes. It makes no claim about asymptotic Ω or the existence of a bad family.

## First unsupported estimate / gaps

The group mean is the Chebotarev density for a fixed family as the counting limit tends to infinity. Here both the fields and the observation limit depend on $P$. The proof gives no uniform control of that passage. In the joint compositum even the primes $q\in S$ themselves ramify. The group optimization constrains universal class-function inequalities followed by density evaluation. It cannot rule out majorants tailored only to the finitely sampled primes, analytic cancellation between the main term and error, or a hybrid argument using independent estimates on some moduli.

## Quantitative gain (or quantified obstruction)

Degree $o(P)$ cannot suffice via this full-range common-cap density strategy even allowing signed linear combinations and mixed fields. With no loss beyond a factor two, the real quotient is admissible, and the analytic obstacle is a single signed even-character remainder. The numerical LP script checks 214 cyclic and 89 mixed degree thresholds using signed variables, primal and dual constraints and integer witnesses. Maximum absolute residual below $3\cdot10^{-12}$ on this run. The proof is finite Fourier analysis and is independent of the solver.

## Next action

Retain the sign in the even-character sum. Test whether one can discard the moduli with rough $(q-1)/2$ using a separate upper bound before applying smaller quotients. The degree obstruction alone gives no pointwise contradiction to BadFamily.
