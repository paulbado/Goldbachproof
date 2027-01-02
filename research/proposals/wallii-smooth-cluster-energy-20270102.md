# Mur II — all-row smoothness forces additive-energy and major-arc concentration of short clusters of bad heights

- PI Idriss Olivier Bado; ChatGPT harmonic/polytransfer lane, 2027-01-02 09 cycle.
- Source: PR #121 head `3d68b4a0425594a2633ecbb308a031240159d845`; earlier genuine-large-rectangles, shifted-prime-energy-effective, smooth-rank-counterfeit and global-moving-badfamily-exception notes. This concerns simultaneous all-row smoothness on a **set of different heights**, not marks at one height; no claim about the independent Lemma Ω.
- Status: elementary unconditional finite support/energy inequality; the particular absolute Fourier-uniformity hypothesis in §3 is vacuous (see referee addendum); explicit major-arc inverse corollary via Helfgott's stated theorem (primary-source transfer checked, full proof not re-derived). No Goldbach closure, no exclusion of singleton BadFamily, no Lean certification.
- First remaining lock: deduce a contradictory bound on the actual spectrum of hypothetical bad heights, including a singleton possibility, or use the positive nonsmooth-pair count to reach every height rather than only some. Neither the global exceptional-set bound nor a local rank/rectangle countermodel does this.

## 1. Definitions and the new finite theorem

Let P>=5 be prime. Let E be any nonempty finite set of even heights in [P^(5/3), P^(42/25)] of span H=max E−min E<=P. Put h=|E|, I={odd primes <=P}, and J the odd integers in [Y,X], where Y=min E−P>1, X=max E−3. Then
    M=|J|=(H+P−1)/2; (P−1)/2 <= M < P.
Write S for the set of integers in J all of whose prime factors are <P. A row (N,i) is smooth if N−i belongs to S. Under the all-row BadFamily hypothesis all these rows are smooth, but the theorem works without this hypothesis, for any E. The strict cutoff <P can be relaxed to <=P without changing the upper estimates.

Let
    D = M(log P+5) + 1.01624(P+sqrt(X)log_2 X)
    kappa = M log(Y)/D .
For any nonnegative row weights w_i on I with W=sum_i w_i>0, and W2=sum_i w_i², define
    mu = (1/(hW)) sum_{N in E,i in I: N−i in S} w_i .
In the cyclic group Z/MZ (all vectors and transforms use actual integer coordinates modulo M), put t=N/2, u=(i−1)/2, and unnormalized Fourier transforms
    Ehat(a) = sum_{N in E} exp(2*pi*i_complex*a*t/M),
    Ihat(a) = sum_{i in I} w_i exp(2*pi*i_complex*a*u/M).
Then
    |S| <= M/kappa,
    sum_{a=1}^{M−1} |Ehat(a)|² |Ihat(a)|² >= (kappa*mu²−1) h²W².    (1)
In particular if all rows are smooth and kappa>1,
    max_{a !=0} |Ehat(a)|/h >= sqrt((kappa−1)*W²/(M*W2−W²)).           (2)
Here M W2−W²>0 whenever the weights have at least one zero position and W>0, as in I for all sufficiently large P. If denominator vanishes, (1) with mu=1, kappa>1 already excludes this case. For all E (no BadFamily assumption), if sup_{a !=0} |Ehat(a)|<=rho*h then
    mu <= min(1, sqrt((1 + rho²*(M*W2/W²−1))/kappa)).                 (3)
These are exact pointwise finite conditions, not ensemble-average hypotheses on E. They employ the product of the spectra (the sharper quantity); replacing either vector by an equidistributed average is not justified.

## 2. Proof of the sparse support bound with constants and endpoints

There are exactly M consecutive odd candidate positions. For any odd prime q and k>=1, their number divisible by q^k is <=M/q^k+1, since multiplication by 2 is invertible modulo q^k. Each n in S has log n=sum_{q^k|n} log q (with q odd and q<P), and each n>=Y. Summing and then enlarging the count from S to all candidates gives
    |S| log Y <= M sum_{q<=P} log q/(q−1) + theta(P) + sum_{k=2}^{floor(log_2 X)} theta(X^(1/k)).
Here theta(P) and the sum include any missing primes or exponent cutoffs for an upper bound. The factorial identity at integer P gives
    (log P!)/P >= sum_{d<=P} Lambda(d)/d − psi(P)/P,
and log P! <= P log P. Rosser–Schoenfeld (1962) Thm 9 (3.32) bounds theta(x)<1.01624 x, so psi(P) <= 1.01624(P+sqrt(P)log_2 P). The elementary uniform maximum log_2 t/sqrt(t) <= 2/(e log 2) < 1.062 gives psi(P)/P<2.1. Also
    sum_{q<=P} log q/(q−1)
      = sum_{q<=P} log q/q + sum_{q<=P} log q/[q(q−1)]
      <= log P+2.1 + 2 sum_{n>=2} log n/n²
      <= log P+2.1 + 2*(log 2/4 + (log 2+1)/2) < log P+5.
The integral comparison applies since log(t)/t² decreases for t>=2. The remaining endpoint error is bounded by 1.01624(P+sqrt(X)log_2 X). This proves the support estimate.

At L=log P>=100, M >= .49P and X<=P^(42/25). Thus
    D/M <= L+5+(1.01624/.49)*(1+(42/25)/log(2)*L*exp(−4L/25)) < L+8.
The exponential term is decreasing for L>=100. Also log Y >= (5/3)L+log(1−P^(−2/3)) >= (5/3)L−1. Therefore kappa >= ((5/3)L−1)/(L+8) >= 3/2 for L>=100. As P→∞ in this sector all estimates are uniform in E, and kappa>=5/3−o(1). The lower bound on heights and upper bound on X were used separately: exact finite formula is valid without this sector as long as Y>1, H<=P, but no asymptotic claim then.

## 3. Energy and partial-smoothness proof

The maps t,u are injective modulo M individually: spans H/2 and (P−3)/2 are strictly smaller than M. The difference t−u lies in an interval of exactly M consecutive integers as (N,i) varies, and n=2(t−u)−1 identifies it with a position of J. Thus there are no modular aliasing collisions between distinct actual n. Let r(b)=sum_{t−u=b mod M}w_i, so sum_b r(b)=hW and sum_{b in image S}r(b)=mu*hW. If S=∅ the latter is zero, and the desired inequality follows from nonnegative spectral excess. Otherwise Cauchy–Schwarz gives
    sum_b r(b)² >= (mu*hW)²/|S| >= kappa*(mu*hW)²/M.
Finite Fourier orthogonality on Z/MZ gives rhat=Ehat*conj(Ihat), so
    M sum r² = sum_a |Ehat(a)|² |Ihat(a)|².
The zero frequency equals h²W² exactly. Subtract it, obtaining (1). Similarly sum_a |Ihat(a)|² = M W2, using no aliasing, hence the nonzero sum is M W2−W². Maximizing |Ehat|² on this sum proves (2) for mu=1 and (3) for arbitrary mu. This also proves unweighted additive-energy excess for actual prime-position difference collisions; no independence assumption.

**Referee correction:** The following absolute-uniformity implication is algebraically valid, but its stated sufficient hypothesis is impossible for EVERY cluster in this geometry, since one of frequencies 1 or 2 has normalized amplitude at least 1/3. See `wallii-cluster-relative-energy-20270102.md` for the proof and a nonvacuous relative criterion using the actual interval baseline. Do not count the .175 figure as an achieved exclusion.

For L>=100, w_i=1 and m=pi(P)−1>=P/(2L) (Rosser–Schoenfeld (3.5)). Thus for a height set E with normalized nonzero Fourier maximum <=1/(10 sqrt L), inequality (3) gives
    mu <= sqrt(1.02/1.5) = sqrt(.68) < .825.
At least .175 of the actual (even-height, odd-prime-position) pairs in such a set have a complement with a prime factor >=P. For an all-row smooth cluster this is a contradiction. Conversely an all-smooth cluster forces max normalized coefficient >=sqrt((1/2)m/(M−m)) >= 1/(2 sqrt L); the condition is essential and not yet known for hypothetical bad-height sets. Note complements with a large prime factor need not themselves be prime: this is Mur II's all-smooth branch, not a direct Goldbach conclusion.

## 4. A major-arc localization for large short clusters

This section uses a primary-source analytic theorem, not an additional claim of elementary proof. Let eta(t)=4 max(log 2−|log(2t)|,0), supported [1/4,1]. Let w_i=eta(i/P)log i. L>=100. Define Q=(3/4)P^(2/3) and
    A={1<=a<M: exists (c,q)=1, 1<=q<=P^(1/3)/6,
           ||a/M−c/q||_{R/Z} <= 1/(qQ)}.
Then for a not in A, Dirichlet approximation to 2alpha=a/M (alpha=a/(2M)) gives a reduced fraction c/q, q<=floor(Q), satisfying the same distance criterion. For real Q this follows by the circular-gap argument with floor(Q)+1 multiples, then reducing the rational; adding an appropriate integer restores a real signed error. Since a not in A, q>P^(1/3)/6.

Primary source H. A. Helfgott, *Minor arcs for Goldbach's problem*, arXiv:1205.5252v4, Main Theorem, printed pp.2–3, eqs. (1.4) and large-q case, https://arxiv.org/pdf/1205.5252 . For x>=2.16*10^20, 2alpha=c/q+delta/x, gcd(c,q)=1, q<=Q=(3/4)x^(2/3), |delta/x|<=1/(qQ), q>x^(1/3)/6, it gives
    |sum_n Lambda(n) e(alpha*n) eta(n/x)|
       <= .2727*x^(5/6)*(log x)^(3/2)+1218*x^(2/3)*log x .
The shift u=(i−1)/2 is only a unit complex phase for the prime part. At P>=exp(100) the prime 2 has zero weight. Proper prime powers contribute at most
    3 sum_{k=2}^{floor(log_2 P)} theta(P^(1/k))
       <=3*1.01624 sqrt(P)log_2 P .
Here eta<=4log 2<3. By division by P^(5/6)L^(3/2), the two secondary ratios are <=1218*exp(−100/6)/10 and (3*1.01624/log 2)*exp(−100/3)/10, decreasing for L>=100. Their sum plus .2727 is <1. Therefore
    |Ihat(a)| <= B=P^(5/6)L^(3/2) on the complement of A (a!=0).        (4)

For an all-smooth cluster, (1) and kappa>=1.5 give total nonzero spectral product >=.5 h²W². By Parseval on E the part off A is <=B² M h. Consequently whenever
    h >= 4 M B²/W²,
    sum_{a in A} |Ehat(a)|²|Ihat(a)|² >= .25 h² W²,
and there exists a in A with |Ehat(a)|/h >= W/(2 sqrt(M W2)). The actual W is just a finite prime sum; the threshold is fully explicit.

Simpler sufficient numbers: RS (3.5)–(3.6) give for L>=100
    pi(3P/4)−pi(P/2) > (.75−1.25506*.5*L/(L−log2))*P/L > .117 P/L.
For P/2 < i <=3P/4, eta(i/P)>=4log(4/3)>1, log i>=L−log 2>.99L; thus W>P/10. Also W2<=3LW. Since M<=P, it suffices that
    h >= 400 P^(2/3)L³.                                               (5)
Then there must be a nonzero grid Fourier coefficient on A with
    |Ehat(a)|/h >= 1/sqrt(120 L).
This scale is asymptotically smaller than P, but at moderate P the criterion h<=M can make (5) vacuous. It does not imply small modulus residue-class bias by itself: A includes near-zero frequencies, and spatially narrow E can naturally have big coefficients on those arcs. This is a necessary concentration alternative, not an exclusion.

## 5. Sources, coverage, and audit

- RS primary paper, *Approximate formulas for some functions of prime numbers*, Illinois J. Math. 6 (1962), 64–94, p.69 Cor.1 (3.5),(3.6), p.70 Thm 9 (3.32). https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf . Upper theta constant and lower/upper pi estimates in source; no PNT error term or unproved prime distribution used. Thresholds in our finite theorem deliberately conservative. The elementary support lemma is fully proved here.
- Helfgott primary source above: exact weight, doubled-frequency convention, range, q threshold, log powers and coefficients checked; conversion from Lambda to prime-only labels and grid denominators proved explicitly. Full original analytic proof is not re-derived or certified; section 4 is a transfer using the stated theorem, independent of the elementary sections 1–3. No reliance on unverified Hughes theorem 12, reflected moving target, or a modern formalization.
- Classical finite convolution/Parseval and Cauchy–Schwarz: no outside theorem needed, suitable for Lean via finite sum orthogonality; no compilation performed in this lane. No claimed Lean certification.
- Comparison with previous PR #121 work: shifted-prime-energy-effective examines energy of a genuine label graph/marked configurations at a varying or fixed height; genuine-large-rectangles and rank-counterfeit concern what a local mark can prove. Here the support variable is the actual complement integer, injective modulo the interval length, and the energy is of the unmarked complete set E×I for a set E of heights sharing radius P. No local marks are used. The previous global moving-badfamily exception count is an upper bound on cardinality over a large height interval; (1) imposes a distinct local structural condition even when a sparse E survives that count. A singleton enjoys the maximal Fourier coefficients; therefore its exclusion remains open.
- Numerical finite check companion: `wallii-smooth-cluster-energy-20270102-check.py` (actual P-smooth odd complements, actual prime rows; no fictitious BadFamily). Its finite results cannot certify asymptotic conclusions.


Finite test result (Python, no Lean): 120 sampled actual-prime/smooth-complement clusters at P=31,...,16381; all integer support/collision checks pass, including 48 direct DFT comparisons. Observed support fraction max 0.4111898831 and smooth-pair fraction max 0.4246592016; finite kappa ranged 0.2871977806 to 0.7801994089, so the conservative explicit kappa>1 threshold is not met in these examples. Endpoint constants at L=100 pass; their uniform continuation is by analytic monotonicity in the proof, not sampling.
