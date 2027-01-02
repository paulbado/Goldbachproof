# Mur II — locally sparse actual bad heights, with genuinely unused prime rows in early terminal fibers

- **Author/lane:** ChatGPT sieve/distribution specialist, PI Idriss Olivier Bado, 2027-01-02 09 cycle.
- **Source:** PR #121 head 3d68b4a0425594a2633ecbb308a031240159d845; main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; prior wallii-smooth-rank-counterfeit-20270102.md and wallii-rank-records-20270102.md.
- **Status:** unconditional local asymptotic transfer from a published analytic proof, with explicit support and a finite singular-series tail estimate; NOT certified in Lean. No global-exponent improvement asserted; earlier global counts for all BadFamily heights are power savings and are better for sufficiently large windows. The new property is *uniform local concentration* in each short window, especially inside a fixed cofactor fiber. No pointwise closure or effective numerical P0.
- **Primary reference:** Lasse Grimmelt, *Goldbach numbers in short intervals*, Ann. Sc. Norm. Super. Pisa Cl. Sci. 23 (2022), 1395–1416, DOI 10.2422/2036-2145.202002_001, publisher https://journals.sns.it/index.php/annaliscienze/article/view/5433. Author full proof arXiv:1910.05187v2 (20 Apr 2022), https://arxiv.org/pdf/1910.05187 : Prop.2.1 pp.6–7, Lemma 3.3 pp.8–10, Lemma 4.2/Cor.4.3 pp.11–12, Lemma 5.1 pp.12–13, final convolution argument pp.13–14. We use the supports and minorant theorem in Lemma 5.1 and the stated proof bounds in §5, NOT just the abstract or unrestricted Goldbach exceptional-set theorem. Lemma 5.1's source is Harman, *Prime-Detecting Sieves* (2007), §10.6, equation 10.2.8 and pp.198, and Thm.10.8 (the long-prime minorant, as described in Grimmelt proof); no independent claim to have re-proved these substantial Dirichlet-polynomial/minorant inputs. 
- **Previous work avoided:** wallii-shaik-transfer-integrated-terminal-20270101.md already integrated the terminal Selberg denominator; wallii-hyperbola-short-ap-20270101.md and later reciprocal-sieve notes improve global exceptional powers. We do not reassert that integration as new. This note uses actual prime complements in a short height block. No paid API or workflow changes.

## 1. Uniform local theorem

Let P be a sufficiently large prime and L=log P. Let J be any real interval of length W>=P^(51/500) (=P^.102) whose intersection with the balanced sector [P^(5/3), P^(42/25)] is considered. Define D_P(N) to be the number of distinct actual prime labels i with

    P^(263/300) < i <= P,   i prime,   N-i prime and N-i>P.

For every fixed A>0, uniformly in P,J, all but O_A(W L^(-A)) even N in J∩[P^(5/3),P^(42/25)] satisfy

    D_P(N) >= P^(263/300)/(1500 L²).                         (1)

In particular the number of actual BadFamily(P,N) in *each* such interval is O_A(W/L^A). The constant may depend on A and the fixed Grimmelt ε below, not on J,P, the terminal prime, cofactor, or owner. The same elementary tiling proof gives for shorter windows the bound O_A((W+P^(1/10))/L^A), with no assertion of emptiness at length 1.

For any fixed terminal predecessor p and odd cofactor h, write N=ph+j with odd prime j≤p. Allow ANY interval J_j of possible owner labels of length W≥P^.102. Then (1) applies to translated J=ph+J_j. In particular in the early-owner region j∈(R/2,R], R=P^(17/25)/8, actual BadFamily owners obey

    # { j in (R/2,R] : j prime, N=ph+j in sector, BadFamily(P,N) }
      = O_A(P^(17/25)/L^A), uniformly in h.                  (2)

Moreover on nonexceptional heights within this early window, all the D_P(N) prime labels in (1) lie STRICTLY ABOVE j (since 263/300>17/25). They are distinct from both smooth witness labels 3,j of the prior counterfeit. Under actual FirstFailure, all high rank record owners lie ≤j by M23RankRecords.lean, so these would be unused labels of its compressed rank system.

Compared to the *lower* counterfeit count (B) for some fixed h, ≥(1/400)P^(17/25)/L² under two smooth witness rows and all rank cuts, (2) with A>2 shows that that fiber has only an o(1) fraction of candidates left if full BadFamily is imposed. Equivalently for this h, at least (1−o(1)) of the constructed early j candidates have ≥P^(263/300)/(1500 L²) genuine prime-output rows outside the two witnesses. No existence of a genuine BadFamily is implied.

## 2. Exact support transfer, not unrestricted Goldbach

Write X for the RIGHT endpoint of a primitive short block and set the fixed source parameter ε=1/1000,

    Y=X^(21/40+ε)=X^(263/500),
    H_X=Y^(1/9+2ε)=X^(133867/2250000).

The source Lemma 5.1 supplies ν supported on (Y,2Y], ω supported on (X−3Y,X−Y], each lying below the weighted prime indicator Λ'(n)=(log n)1_{n prime}. It also supplies cν>.05, cω>.09 with the conditions of Lemma 3.3 and (29) respectively; ω is Q-rough for Q=(log Y)^B, B fixed as large as desired. All assertions are uniform for sufficiently large X at fixed ε,B.

Define nonnegative functions
    a(n)=Λ'(n)1_{X−3Y<n≤X−Y},
    b(n)=Λ'(n)1_{Y<n≤2Y}.
The restriction of *both* is important for the norms; minorization still holds pointwise on all integers including off the minorant supports. These are the precise dictionary for the proof of Thm 1.1 (where untruncated Λ' notation is used). As in that proof, Cor.4.3 and Lemma 4.2 give the two local Fourier closeness conditions (17),(18) in Prop.2.1 with θ an arbitrarily high inverse log power of Y. Their estimates depend on ν,Tν,Tν+, unchanged by restricting a,b. The norm bounds in the proof (p.13) are each O(Y(log Y)^C) in squared norm; for a,b this follows even from the trivial interval cardinality times log²X. For ω,ν and the model functions use the bounds explicitly given in §5. The short-support divisor moment of ω follows, e.g., from Shiu's standard upper bound for nonnegative multiplicative functions: τ(n)^k satisfies f(p^a)=(a+1)^k≤2^(ak) and f(n)≪δ n^δ, interval length ≍Y>X^1/2. The original theorem is P. Shiu, J. reine angew. Math. 313 (1980), 161–170, DOI 10.1515/crll.1980.313.161. The proof of Grimmelt directly states the needed short-support norm bound, so no new norm hypothesis imposed.

Proposition 2.1 with κ=Y/log Y therefore gives, for all n∈[X−H_X,X] but O_A(H_X(log X)^−A), the lower inequality

    a*b(n) >= ω*Tν(n) − O(Y/log Y).                         (3)

Here Tν=cνΛ_Q inside (Y,2Y] and zero outside, Λ_Q(n)=Σ_{q≤Q} μ(q)/φ(q) Σ_{a mod q, (a,q)=1} e(an/q). To make the final major arc step explicit for these restricted functions: the n-dependent interval [n−2Y,n−Y) lies in (X−3Y,X−Y] up to harmless endpoint choices because H_X<Y. Condition (29), applied to its two endpoints, gives the main term cω μ(q)Y/φ(q) in the additive Fourier sum of ω over this interval, with error O(Y(log Y)^−2B sqrt q) (Gauss character decomposition and Cauchy/Parseval). The source proof on p.13 makes exactly this computation. Multiplying by μ(q)/φ(q) then summing the φ(q) reduced a and q≤Q makes total error O(Y(log Y)^−B/2); integer endpoints add at most O(Y/log^A Y) eventually via the given coefficient bounds or the same (29). Consequently

    ω*Tν(n)=cω cν Y S_Q(n)+O(Y(log Y)^−B/2),
    S_Q(n)=Σ_{q≤Q} μ(q)^2 c_q(n)/φ(q)^2.

The cutoff singular sum S_Q need not be pointwise equal to the infinite series. Section 3 below proves its difference negligible for almost every n in this precise short block with constants uniform in that block. In particular S_Q(n)≥1/2 outside O_A(H_X/log^A X) further exceptions. Combining with (3), cω cν>.0045, gives for sufficiently large X

    a*b(n) >= Y/500                                      (4)

for all even n in the block except O_A(H_X/log^A X). No claim for the exceptional heights. Here all genuinely represented primes i are inside (Y,2Y], and N−i is prime. A single term weighs log i log(N−i)≤(log X)^2, so (4) gives ≥Y/(500(log X)^2) distinct labels.

If X is the right endpoint of a block chosen inside the balanced sector, then exactly
    Y≥P^(263/300),
    2Y≤2P^(5523/6250)<P for sufficiently large P,
    H_X≤P^(937069/9375000)=P^(.0999540266...) < P^.1,
where the exponent for H_X may equivalently be computed as (42/25)*(133867/2250000). (The rational exponent should always be interpreted by this product, independent of decimal rounding.) As n lies in the actual balanced sector, N−i≥P^(5/3)−P>P for sufficiently large P. Since log X≤(42/25)L, the count in (4) is ≥P^(263/300)/(1500 L²), using (42/25)^2<3. Thus all these are unused real prime rows of the early-terminal configuration, not a truncated or synthetic divisor incidence.

Tiling arbitrary J∩sector: start at its greatest integer X, cover [ceil(X−H_X),X], then set the next right endpoint to ceil(X−H_X)−1 until the entire integer interval is covered. Every right endpoint lies in the sector, all H_X grow as a fixed power, so this greedy cover terminates. The sum of H_X over the blocks is ≤W+P^.1+2, including the last overshoot; log X is comparable to L uniformly. Summing the exceptional estimates yields (1),(2). Intersections containing no integers are trivial. No dependence on a particular h or rank witness enters the tiling.

## 3. Elementary uniform completion of the singular series (explicit finite estimate)

Let S(n)=Σ_{q≥1} μ²(q)c_q(n)/φ(q)^2. For a squarefree q write d=(q,n), e=q/d. Then d|n, (d,e)=1, and the absolute summand equals 1/[φ(d)φ(e)^2] because c_q(n)=∏_{p|d}(p−1)∏_{p|e}(−1). Thus the series is absolutely convergent for every n≥1. For even n the Euler product is
    S(n)=2 ∏_{p>2}(1−1/(p−1)^2) ∏_{p>2,p|n}(p−1)/(p−2)≥1.
Indeed omitting factors from ∏_{m≥2}(1−m^(-2))=1/2 can only increase the first product, and the last product ≥1.

For any real M>=1, use the elementary φ(k)≥k^(3/4)/3: for p≥5, p/(p−1)≤p^(1/4), and p=2,3 have combined cost at most 3. Hence
    Σ_{k≥1} 1/φ(k)^2 ≤27,
    Σ_{k>M} 1/φ(k)^2 ≤27 M^(-1/2),
    Σ_{k>M} 1/(kφ(k)) ≤7 M^(-3/4),
by comparison to integrals starting at floor M≥M/2 (round constants upward if needed). Also
    k/φ(k)=Σ_{l|k} μ²(l)/φ(l)
implies, by sum exchange and Euler product,
    Σ_{k≤Z} 1/φ(k) ≤ e(1+log Z),   Σ_{k≥1}1/(kφ(k))≤ e ζ(2) < 5.
For the first, after k=l r use Σ_{r≤Z/l}1/r≤1+log Z, and Σ_l μ²(l)/(lφ(l))=∏_p(1+1/[p(p−1)])≤e since Σ_{m≥2}1/[m(m−1)]=1. For the second use Σ_{r≥1}1/r²=ζ(2), and Σ_l μ²(l)/(l²φ(l))≤e.

On any real interval I⊂[1,X] of length H, count multiples of d by at most H/d+1. For q>Q, d>sqrt Q or e>sqrt Q, so the nonnegative absolute tail satisfies
    Σ_{n∈I∩Z}|S(n)−S_Q(n)|
    ≤27( H Σ_{d>sqrt Q}1/(dφ(d)) + Σ_{d≤X}1/φ(d) )
      +27 Q^(-1/4)( H Σ_d1/(dφ(d)) + Σ_{d≤X}1/φ(d) )
    ≤ 330 H Q^(-1/4) + 150(1+log X)                       (5)
for Q≥1; first H factor 27*7=189 times Q^(-3/8), second 135 times Q^(-1/4), endpoint error ≤54e<150. Integer rounding constants as above ensure validity even Q=1. Markov gives #n for which |S(n)−S_Q(n)|>1/2 ≤660 H Q^(-1/4)+300(1+log X). Taking B large versus A proves the required exceptional estimate on H=H_X, since H_X is polynomial in X. This explicit finite singular-series step is independent of prime distribution, all prime minorant inputs remain as in Grimmelt. The bound (5) can be separately formalized in Lean.

## 4. Limit and first remaining lock

This approach reduces concentration of true bad heights in every primitive block P^.102, incorporating the *full* bad-family condition rather than only rank witnesses or two smooth rows. It does not rule out a single exceptional height, and cannot use a density-one statement as a pointwise bound. The remaining lock is to force an unused genuine prime (>P) complement at each exceptional height, or show through additional arithmetic constraints that a single actual first failure would force many distinct nearby heights in a common short block, exceeding (1). The current result also does NOT assert M2/M3 or Lemma Ω. Source minorant constants implicit and no certified numerical threshold. No model agreement relied upon. Finite tests in companion script are only exact local arithmetic diagnostics and a check of (5) on truncations.

Finite script run: 15 exact rational singular-tail checks (finite q≤1024 truncations, including the d,e identity), and all 271 distinct counterfeit heights in the earlier finite enlarged-scale sample P=50021,100003,200003 were tested. For X=N at each sample height, exact integer roots define Y=floor(N^(263/500)) and 2Y's floor; primality of each actual N−i was tested. Total 100002 unused prime rows, minimum 86 in a single height. Example from the earlier witness construction: P=50021, N=69748802, j=197,h=1395,r=701; i=13399 and N−i=69735403 are both prime; 103 labels in this restricted prime support. Another example gives the minimum 86 at N=69248962 with j=347. All these tested heights are demonstrably NOT BadFamily. As in the earlier finite test, R_test≈P^.68/4 rather than asymptotic R=P^.68/8 only to permit nonempty samples at moderate P. No numerical extrapolation.

**Complementary sector extension.** Exactly the same support proof and tiling works up to N≤P^(19/10): α*(19/10)=4997/5000<1, H_X≤P^((19/10)*(133867/2250000))<P^.114, and (19/10)^2<4. For windows W≥P^.115 this gives O_A(W/L^A) exceptions and ≥P^(263/300)/(2000 L²) prime-output labels at every other even N∈[P^(5/3),P^(19/10)]. One still needs P sufficiently large for 2Y<P; this is a larger sector but not a pointwise result, and the complementary near-square strip above exponent 19/10 is not covered by this particular prime-support transfer.
