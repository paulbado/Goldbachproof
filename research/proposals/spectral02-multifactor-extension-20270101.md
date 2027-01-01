# Mur II — fixed-degree multifactor extension of the sparse-set collision estimate

PI Idriss Olivier Bado, harmonic lane, 1 Jan 2027 02 UTC. Sources main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2, #121 head 44fd2cf462fe6263d1836726d7ecbc0e666fcb2a, sprint 86cdedd9f32c652562981786bc91b06c4fbd649c. Same-cycle direct parent: spectral02-sparse-set-collision-20270101.md, especially Eq. (1); previous harmonic01 db1ed4727cf730967cf488c5ba75da927ed02bed. Exact status **unconditional concentration of arbitrary fixed-degree truncated squarefree low-prime weighted statistics**, not a pointwise lower bound and no claim of solving the narrow branch, F, Ω or Goldbach. No paid API/main edit. MV 1973 Thm1 (1.4) p119, Rosser–Schoenfeld 1962 Thm9 (3.32) p71 reopened this cycle (links in direct parent), classical maximal-residue BV and BT as in harmonic01, Mertens. The extension matters for joint low-factor moments: proper divisors of a higher-degree modulus can themselves cross BV, so one cannot discard all lower-degree Fourier modes by BV. Instead split all Fourier denominators by their size.

## Theorem and hypotheses

Fix integer k≥2, B>0, λ>0, β∈(.5,1) and δ>0. Let P prime tend to infinity, L=log P, Q=P^β, m=π(P)−1, label set the odd primes ℓ≤P, p always an odd prime≤√P, t_p=log_P p. For squarefree d with all such prime factors, set t_d=∏_{p|d}t_p (t_1=1). Choose an arbitrary family of real weights w_d supported on d≤Q, ω(d)≤k with |w_d|≤λ t_d. The weights are fixed for each P, independent of the height N. Define A_d(N)=m^(-1)#{odd prime ℓ≤P:ℓ≡N mod d} and F(N)=Σ_d w_d A_d(N), C=Σ_d w_d/d. Then

    #{N even, 1≤|N|≤P^B : |F(N)−C|≥δ} ≪_(k,B,β,λ,δ) P^(2β−1).   (M1)

Uniform in the entire family of weights; no fixed residue hypothesis. Signed weights, noncontiguous moduli and degree mixture are allowed. A finite number of tests with fixed degree/weight bounds simultaneously miss their predicted C by less than δ outside the union of their exceptional sets, which still has this order if the maximum β is fixed. No assertion that E is empty.

## Proof

For e squarefree, primitive Ramanujan kernel c_e(n)=Σ_{a mod e,*} e(an/e), c_1=1. Full Fourier splitting

    1_(d|n)=d^(-1) Σ_{e|d} c_e(n)

follows by dividing the fractions a/d according to their reduced denominator. If S(x)=m^(-1)Σ_ℓ e(−ℓx), the exact F identity is

    F(N)=C + Σ_{e>1} (B_e/e) Σ_{a mod e,*} S(a/e)e(aN/e),
    B_e=Σ_{d:e|d} w_d/(d/e).

Each e carries at most k primes. For fixed e, put s=d/e; s squarefree and coprime to e. Then `|B_e|≤λ t_e Σ_s t_s/s ≤ λ t_e Σ_{j=0}^k (Σ_{p≤√P} t_p/p)^j/j!`. Weighted Mertens bounds the latter by Λ=O_(k,λ)(1) uniformly. Thus |B_e|≤Λ t_e. All constants below depend on that fixed bound.

### Small Fourier denominators: e≤√P

For e>1, use c_e(n)=Σ_{q|e} μ(e/q)q 1_(q|n). In each e summand replace A_q(N) by (A_q(N)−1/q), because Σ_{q|e} μ(e/q)=0. The absolute sum of these small-denominator terms is bounded by

    Σ_{q≤√P,ω(q)≤k} (Σ_{e≤√P:q|e}|B_e|/(e/q)) |A_q(N)−1/q|
       ≪_(k,λ) Σ_q t_q |A_q(N)−1/q|,                         (M2)

since the second divisor sum again has total ≤Λ t_q Σ_j (Σ_p t_p/p)^j/j!. For q=1 discrepancy zero. To see (M2)=o(1) uniformly for N≠0 polynomially bounded:
- If gcd(q,N)>1 then at most k labels occur in that residue, since a prime label must be a prime dividing q. Summing actual counts over q≤√P costs O(k√P/m)=o(1). Reciprocal mass of these q is ≤C_k Σ_{p|N}t_p/p=o(1); split p≤L² and p>L² exactly as harmonic01 §3.
- If gcd(q,N)=1 and q≤P^(.5−η) with fixed η>0, classical maximal-residue BV gives total weighted errors vs 1/φ(q) of o(1) because |t_q|≤1. Removing label 2 costs O(√P/m). Replacing 1/φ(q) by 1/q costs O_k(1/L): for each degree j the sum of t_q(1/φ(q)−1/q) over distinct unordered primes is bounded by the ordered all-prime expression (Σ t_p/(p−1))^j−(Σ t_p/p)^j, and Σ t_p/[p(p−1)]=O(1/L).
- On P^(.5−η)<q≤√P reduced residues use BT with log(P/q)≥.5L and bound the weighted reciprocal mass by O_k(η)+o(1). Indeed the weak limit of Σ_{p≤√P}t_p/(p−1) δ_(t_p) is Lebesgue measure on [0,.5]; product measure for each fixed j gives the strip .5−η<Σ t_i≤.5, whose volume is O_k(η) by integrating in one coordinate. Distinctness only reduces the nonnegative mass. Let η→0 after the P limit.

All estimates are uniform over weights with fixed bounds; no q>√P AP input in this step. This proves that the low-denominator term is uniform o(1).

### Large Fourier denominators: √P<e≤Q

Here e denotes any squarefree product of ≤k distinct eligible primes, not necessarily a semiprime. The sparse-set proof works without modification to orthogonality/Cauchy. Call their primitive sum Z(N), and E the set of heights |Z(N)|≥δ/2, with h=|E|. Define A=Σ_e |B_e|/e Σ_(a*)|S(a/e)|², D0=Σ_e |B_e|. Using the same dyadic primal MV bound (reduced denominators unique) and |B_e|≤Λ gives A≤10ΛQ/m=o(1).

For the diagonal, D0=O_(k,λ)(Q/L). In degree j, drop distinctness and order to bound

    Σ_{ω(e)=j, e≤Q} t_e
       ≤ L^(-j) Σ_{p_1,…,p_(j−1)≤√P} (∏_{i<j}log p_i) θ(Q/∏_{i<j}p_i)
       ≤ (1.01624 Q/L)(Σ_{p≤√P} t_p/p)^(j−1).

Sum degrees and multiply by Λ. For an off-diagonal difference Δ=N−M≠0, the weighted divisor kernel is uniformly bounded by

    Σ_{e|Δ}|B_e|≤Λ Σ_{j=1}^k (Σ_{p|Δ}t_p)^j/j!
      ≤Λ Σ_{j=1}^k (B+1)^j/j! = O_(k,B,λ)(1).

For the last inequality use ∏ distinct p|Δ≤|Δ|≤2P^B. Apply signs σ_N matching real Z(N), weighted Cauchy, then extend second primitive energy to all residues and use congruence orthogonality exactly as in spectral02. Obtain δ² h²/4≤ A(hD0+C_B h(h−1)); absorb A C_B=o(1), giving h≪ A D0≪Q²/(mL)≪Q²/P. The first small-denominator result then proves (M1).

## First lock and interpretation

For weights with a fixed limiting mean C bounded strictly beyond a proposed saturation cap, (M1) supplies sparse exceptions uniformly over the whole polynomial band. This includes new joint moment statistics with nonnegative weights built from several low-prime factors whenever their truncated product is below P by a fixed power; signed combinations are allowed with fixed uniform domination. It does not guarantee an actual mean/cap margin, and pure density cannot eliminate the remaining exceptional heights. It also does not apply automatically to N-dependent weights (fixed on the exceptional set is essential to energy factorization), moduli with prime powers, high factors beyond √P, or β=1 where absorption need not hold. Lean unavailable; no claim of pointwise closure.

Companion `spectral02-multifactor-extension-20270101.py` ran exactly on P=101,257,1009,4001,10007 with rational exponent approximations, signed and positive weights, and degrees up to 4. All 1056 Ramanujan kernel checks, 240 multifactor decomposition/low-mode domination checks, and 22080 degree-wise divisor collision tests passed. These are finite algebra checks, not tests of BV or saturation.
