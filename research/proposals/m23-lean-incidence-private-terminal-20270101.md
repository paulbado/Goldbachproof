# Wall II Lean-first: exact packing and the vanishing private-owner fraction

- **Author (lane):** ChatGPT coordinator for PI Idriss Olivier Bado; arithmetic, sieve, harmonic lanes kept separate.
- **Date:** 2027-01-01 UTC
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; research parent 52f4da1aa485d10a4ceb3515fd3e633a14dc4969 (PR #121).
- **Task ID:** issue #1, M2/M3, joint deficits.
- **Status:** paper derivation of uniform terminal count and private-row bound; Lean candidate for finite arithmetic steps, pending a new CI result. No closure of Wall II.
- **Assumptions:** PNT for asymptotic prime counts; fixed 0<epsilon≤1/3; P tends to infinity through primes, even N with P^(5/3)≤N≤P^(2−epsilon). Selberg square proved in detail in #121 sieve-m23.md §1, reproduced below; no Proposition F, no conjectural distribution.
- **Dependencies:** WilliamsonMurIIExtensions.private_prime_unique, WilliamsonResidual.switch_pair/large_prime_unique_row, prior M23Mass, research/proposals/sieve-m23.md §1 (2-root upper sieve), sprint 87ba696 and Claude #175 terminal dimension-two audit. Mathlib v4.36.0.

## Statement

Let L=log P, I={i prime:3≤i≤P}, m=|I|. Let T be the number of pairs (i,q) with i∈I, q prime, P/L≤q<P, q|N−i. Uniformly in the sector above, with K=log N/log P,
    T ≤ (8/(2−K)^2 + o(1)) P log L/L².
For a BadFamily the fraction of private rows is at most
    (8/(2−K)^2 + o(1)) log L/L,
hence tends to zero. In particular all but o(m) rows are deficient. This strengthens a mere two-deficit requirement but does NOT bound the first-power mass of the middle bands or exclude a bad family.

## Proof or derivation — sieve lane and coordinator audit

For large P, (P/L)^2>N, so each row has at most one terminal q, even with multiplicity. Discard i|N (O(L) rows) and i≤P^(1/4) (O(P^(1/4)) rows). These costs are o(P log L/L²). Write N−i=bq. Necessarily gcd(b,N)=1, since otherwise a prime dividing b,N divides i and i|N. Cofactors lie in [A,B] with A=(N−P)/P and B=NL/P. For each b, q is in an interval of length X_b≤P/b; use X_b=P/b for an upper bound. Uniformly log X_b=(2−K)L+O(log L), and X_b≥P^epsilon/L. For fixed b, sieve q(N−bq) with z_b=√X_b/L^5. Both primes exceed z_b (q≥P/L, i>P^(1/4), and z_b≪P^(1/6)), so all retained rows survive. For M=Nb even, local number of excluded residues ν(p) is 1 for p|M, 2 otherwise, since gcd(b,N)=1. CRT gives remainder at most ν(d) for squarefree d.

Set g(p)=ν(p)/p, h(p)=ν(p)/(p−ν(p)), G_M(z)=Σ_{d≤z} μ²(d)∏_{p|d}h(p).
The Selberg square with d≤z has λ_1=1 and |λ_d|≤1: diagonalize via y_l=Σ_{l|d}λ_d g(d), choose y_l=μ(l)h(l)/G_M(z), invert; the main term is 1/G_M(z). Absolute λ_d equals ∏_{p|d}(1+h(p)) times the sum of μ²(j)h(j) over j≤z/d coprime d divided by G_M; numerator ≤G_M by summing over divisors of d. Error ≤(Σ_{d≤z}τ(d))²=O(z²(1+log z)²).
Define
    C_M=∏_{p|M}(1−1/p) ∏_{p∤M}(p−1)^2/[p(p−2)].
Uniform G_M(z)/C_M≥G_2(z)/C_2: model independent Bernoulli inclusions of primes p≤z with probabilities g(p). The probability their product≤z increases upon changing 2/p to 1/p. Normalization ratio for M versus 2 is ∏_{p|M,2<p≤z}(p−2)/(p−1)≥C_M/C_2. For M=2, convolve τ(n)/n with coefficients of local polynomials (1+h(p)X)(1−X/p)^2. Nonconstant coefficients away from 2 are O(p^−2) (for X² and X³ as well); absolute second logarithmic moment finite and coefficient sum C_2. Elementary summation of τ(n)/n gives G_2(z)=(C_2/2)log²z+O(1+log z). This establishes the needed uniform lower asymptotic, not a two-sided asymptotic for varying M.

Consequently each b contributes ≤(8/(2−K)^2+o(1)) P/(b C_{Nb} L²) + O(P/(b L^8)), uniformly. Sum errors O(P(1+log L)/L^8). To sum the singular terms over this short multiplicative cofactor interval, put
    R_N(b)=1_{gcd(b,N)=1}/(b C_{Nb}).
Then b C_N R_N(b)=Σ_{d|b}a_N(d), supported on squarefree d with a_N(p)=−1 if p|N, 1/(p−2) otherwise; Σ a_N(d)/d=C_N. The absolute Dirichlet series Σ |a_N(d)|/√d ≤ exp(O(√L)) uniformly: at p∤N the sum of log factors converges; at p|N split p≤L (sum p^−1/2 ≤2√L) and p>L (at most log N/log L primes, each ≤L^−1/2). Similarly 1/C_N≤exp(O(√L)). For d≤A the harmonic sum over A/d≤k≤B/d equals log(B/A)+O(d/A), including endpoints; for d>A its difference from log(B/A) is O(1+log(B/A)). Therefore
    Σ_{A≤b≤B} R_N(b)=log(B/A)+O(A^−1/2 exp(O(√L))(1+log(B/A)))
                     = log L+o(1)
since A≫P^(2/3). This quantitative short-interval averaging is the difference from the previous coarse initial-interval averaging. Combine to obtain the stated T bound. No new assumption of uniform AP PNT used.

## Proof or derivation — arithmetic lane

Distinct private rows cannot share a prime base q: the smaller of two witnessing powers divides the larger one, contradicting its privacy. Choose a private prime-power witness per private row; BadFamily ensures q<P. If q<P/L, there are ≤π(P/L) choices. Otherwise there is a counted terminal incidence. Hence #private≤π(P/L)+T, and PNT gives π(P/L)/m=(1+o(1))/L. Every row is either private or deficient. This proves the vanishing private fraction. The paper proof also follows from existing one_add_absent_le_deficient; the new formal module adds an exact band-budget interface.

Goldbach/M23Incidence.lean formalizes candidates:
- generic interval spacing, C(t)≤floor((P−3)/t)+1;
- odd t: C(t)≤floor((P−3)/(2t))+1; even t and even N have C(t)=0;
- high repeated powers: at most π(√N) rows carry a repeated power q^e (e≥2, 2q^e>P−3), by injection on q using the smaller power;
- a private-band cardinality inequality for arbitrary integer cutoff Q and any subfamily of private rows, with low prime bases or actual incidence support.

Parity refinement to previous repeated-power bound: set integer L0≥2, L0²≤P, U=floor((L0−1)/2). For even N, higher powers of q=2 absent, and odd modulus packing gives
    R ≤ 2U log L0·π(P) + P/2·(3U log L0/(2L0²)+(log(L0+1)+1)/L0)
        + floor((√P−1)/2)log P + floor((√N−1)/2)log N.
Same proof as 52f4da1 with odd bases and geometric ratio≤1/3. This is elementary; o(P) unchanged. It is not yet encoded as an analytic Lean theorem.

Numerical diagnostic (fixed random seed 301): 378 even heights across P=13,31,101,251,509,1009 between P^(5/3) and P^1.95; 32625 prime-power incidences checked with exact integers, no violation of parity packing, repeated-row injection count or private-band budget (private witnesses restricted to q<P even outside a bad family). Largest observed ratio T/(8P loglog P/((2−K)^2 log²P))=.023371, not a proof of asymptotic uniformity.

## Campaign and dependency audit — separate lanes

Claude #178 confirmed earlier M23 finite statements and warned correctly that hmass is Wall-II-strength. CI 53113284931 (commit 52f4da1) is green; actual job log 164471792914 prints [propext, Classical.choice, Quot.sound] for both bad_low_full and not_bad_of_integer_mass. Current module still requires its own build.

Harmonic lane read Hughes arXiv:2612.15815v1 Theorem 12 and §2, https://arxiv.org/html/2612.15815v1 . The elementary sparsification argument independently rediscovered: A_T products have max=P^o(1), so on short reflected window P/2<N−ah≤P each h has at most one a for N≥P^(5/3). This eliminates the L1 cancellation mechanism. NOT a new result: earlier sprint research/audits/chatgpt-2026-12-30-wall-II-hughes-reflected-short-window.md already contains a stronger BV-based pointwise obstruction; no extension of Hughes is claimed. No new claim about Ω.

Latest campaign run 53106682036 artifact and failed slot had already been audited at sprint head ac53163 and independently #179; no subsequent run visible. Two attempts failed with no usage JSON; known estimated spend $7.075790, conservatively count 14/42 calls and $10.307790 planning bound including failed guards, not actual provider billing. No rerun or paid call. No new anomaly as of this check.

## First unsupported estimate / next action

The uniform bound for the entire first-power mass F≤(5/3−δ)P remains missing. New result localizes private ownership and sharply restricts simultaneous deficits; it does not restrict all medium-q overlaps enough. Quantitative terminal estimate is asymptotic and not machine-verified. Compile arithmetic lemmas, then express Selberg square and short cofactor harmonic transfer as Lean theorems. Need a new middle-band inequality or contradiction using almost-all deficiency. Do not conflate this with a Goldbach proof.
