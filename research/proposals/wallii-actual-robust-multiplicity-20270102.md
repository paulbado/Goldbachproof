# True BadFamily: near-total robust deficiency and superlinear genuine wedge multiplicity

- **Author (lane):** ChatGPT arithmetic/geometry, PI Idriss Olivier Bado.
- **Date:** 2027-01-02, 10 UTC cycle.
- **Base/source:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR #121 1d6bac8bf284b619db8f5d7afba3d8b1303a947f. Same-cycle nested-power lemma in wallii-earliest-owner-robust-deficits-20270102.md §5.
- **Task:** actual all-row smoothness, deletion multiplicity of deficits, joint wedges. This is separate from the companion rank-only counter-obstruction.
- **Status:** rigorous asymptotic paper implications from actual BadFamily; no assumption F, no numerical starting threshold, no Lean certification of analytic parts, no closure. Not an ordinary-height construction.
- **Dependencies:** `m23-lean-incidence-private-terminal-20270101.md` (two-root terminal Selberg square, uniform short harmonic transfer); `wallii-global-moving-badfamily-exception-20270101.md` §2 (polynomial terminal band, same square, independently re-derived by Claude PR #180); `wallii-shared-terminal-local-deficits-20270101.md` §3 (uniform low prime-power mass by ordinary maximal-residue BV, BT and repeated-power bound). PNT (reference in companion), ordinary two-root sieve algebra re-derived below as needed. No moving-target Hughes, no assumed independent witnesses or large-modulus AP asymptotic.

## 1. Definitions and theorem

Fix P→∞ through primes, N even, P^(5/3)≤N≤P^(42/25), K=log N/log P, L=log P; I=odd prime labels ≤P, m=|I|. A row i is R-robust if each prime power q^a|N−i has ≥R other labels j∈I with q^a|N−j. This is equivalent to deficiency persisting after ANY deletion of fewer than R other labels, with definition relative to the retained family. Let D_R be this set, no smoothness requirement built into its definition.

Assume actual BadFamily(P,N): every N−i is composite and all prime factors strictly <P. Then uniformly in this balanced sector:

* For every fixed B≥0 and R=floor(L^B),

    |D_R|/m ≥ 1−(8(B+2)/(2−K)^2+o(1)) log L/L.             (A)

  Thus for any fixed polylog number of permitted adversarial deletions, nearly ALL rows remain truly deficient.

* For every fixed 0<δ<4/25 and R=floor(P^δ),

    |D_R|/m ≥ 1−8δ/(2−K−δ)^2−o(1).                          (B)

  This only gives a useful positive fraction where RHS is positive; examples δ=1/1000, >92.1% eventually, and δ=1/10000, >99.2% eventually.

* For δ=3/1000, the number of actual ordered distinct-label triples (i,j,k), with a center i and two distinct high primes q<r in (sqrt(P/2),P), such that q r | N−i, q|N−j, r|N−k, and i is R-robust, is at least

    (1/100) m P^(3/500)                                    (C)

  for sufficiently large P, uniformly. The two witnesses are distinct and differ from the center; the two high primes can be chosen deterministically per center. This is a **superlinear count in P relative to m**, not a disjoint-wedge count, not an upper bound, and not a contradiction. Earlier proofs of abundant ordinary wedges are fully consistent with it. No inference from independent counts of q,r is made.

## 2. Uniform terminal incidence with tunable power/log cutoff

Let fixed 0≤δ<4/25 and fixed A≥0, T=P^(1−δ)/L^A. Let H_T count pairs (i,q) over i∈I, prime T<q<P, q|N−i. This count applies to ANY even N in the sector, without BadFamily.

For large P, T²>N since 2(1−δ)>42/25; each row has at most one such q. Thus the rows with i≤P^(1/4) or i|N cost O(P^(1/4)+L)=o(P/L²), since i prime. For other rows write N−i=b q. Then gcd(b,N)=1 (a prime factor of gcd would divide i), and

    A0=(N−P)/P ≤ b ≤ B0=N/T,
    q in [(N−P)/b,(N−3)/b] intersect (T,P),
    X_b=P/b, log X_b ≥ (2−K−δ)L−A log L,
    log(B0/A0)=δ L+A log L+O(P/N).

The upper bound q range length X_b is valid also with endpoints and intersection. Since K≥5/3, X_b≤2P^(1/3) for large P, and since K≤42/25 with δ<4/25, log X_b diverges uniformly. Set z_b=sqrt(X_b)/L^5. Both prime forms q and N−bq exceed z_b, since q>T and i>P^(1/4). No singular exceptional gcd allowed in retained b.

For clarity, the inherited two-root square bound is used for a consecutive integer interval of q of length ≤X_b, with CRT remainder at most ν(d) for odd squarefree d (we allow factor 2 as well). Roots for q and N−bq are 1 at primes dividing Nb and 2 otherwise: gcd(N,b)=1 prevents an identically zero form; 2|N and ν(2)=1. Put g(l)=ν(l)/l, h(l)=g(l)/(1−g(l)) and

    G_M(z)=Σ_(d≤z, squarefree) h(d), M=Nb,
    c_M=prod_(l|M)(1−1/l) prod_(l∤M)(l−1)^2/[l(l−2)].

With weights supported on squarefree d≤z, λ_1=1, expanding the Selberg square has main quadratic form Σ_{d,e}λ_d λ_e g([d,e]); diagonalize via y_l=Σ_{l|d}λ_d g(d) and identity 1/g(gcd)=Σ_{l|gcd}1/h(l). The choice y_l=μ(l)h(l)/G_M(z) gives main 1/G_M(z), and inversion yields |λ_d|≤1 because its absolute numerator is prod_(l|d)(1+h(l)) times Σ_{j≤z/d,(j,d)=1,squarefree}h(j), which counts a subset of G_M(z) by summing over divisors of d. The remainder is O(z²(1+log z)²)=O(X_b/L^8), using ν([d,e])≤τ(d)τ(e) and Σ_{d≤z}τ(d)≤z(1+log z).

Uniform lower G_M(z)≥c_M[(log z)^2/2−O(1+log z)] is the earlier terminal lemma: compare independent Bernoulli prime inclusions up to z with probabilities g(l) to the baseline M=2. Decreasing a mean from 2/l to 1/l increases the probability the product is ≤z by monotone coupling. Normalization ratio is prod_(2<l≤z,l|M)(l−2)/(l−1)≥c_M/c_2. For baseline G_2 convolve τ(n)/n with coefficients of local (1+h(l)Z)(1−Z/l)^2; nonconstant coefficients for odd l are O(l^−2) with convergent absolute second log moment, and local polynomial at 2 is finite. Coefficient total c_2. Sum τ(n)/n=(log x)^2/2+O(1+log x) yields required leading coefficient. Only a one-sided uniform bound, not a varying-M asymptotic equality, is used.

Consequently each retained b contributes at most

    (8/(2−K−δ)^2+o(1)) P/(b c_(Nb)L²) + O(P/(b L^8)),      (1)

uniform in any b in [A0,B0] and K∈[5/3,42/25]. Indeed (log z_b)≥(1/2)(2−K−δ)L−(A/2+5)log L and the denominator margin is fixed positive. All prime q retained exceed z_b, so square bound is valid; no extraneous residue or shift uniformity assumption.

We reproduce the harmonic average to verify the wider interval. Let a_N be multiplicative supported on squarefree integers, a_N(l)=−1 for l|N, 1/(l−2) for l∤N (l=2 divides N). Then

    1_{gcd(b,N)=1}/(b c_(Nb)) = (1/(b c_N)) Σ_(d|b) a_N(d),
    Σ_(d≥1) a_N(d)/d = c_N.

The first identity follows from Euler factors (ratio c_N/c_Nb at a new prime = (l−1)/(l−2)); if b shares a factor with N, a_N cancels. The second identity follows from the same local constant factors. Absolute series Σ |a_N(d)|/sqrt(d) and 1/c_N are ≤exp(O(sqrt L)) uniformly: large primes l∤N give convergent product; primes l|N split at L, small l contribute ≤sum_{n≤L} n^(−1/2) ≤2sqrt L and larger l occur at most log N/log L times. For d≤A0, harmonic sum over A0/d≤k≤B0/d is log(B0/A0)+O(d/A0) including rounded endpoints; for d>A0 the discrepancy is O(1+log(B0/A0)). Summing absolute errors, dividing by c_N and using A0≫P^(2/3), gives

    Σ_(A0≤b≤B0) 1_{gcd(b,N)=1}/(b c_(Nb))
       = log(B0/A0)+O(A0^(-1/2) exp(O(sqrt L))(1+log(B0/A0)))
       = δL+A log L+o(1).                                  (2)

Hence summing (1), and the discarded rows, with Σ 1/b=O(1+L) gives the exact uniform terminal bounds:

    δ>0:  H_T/m ≤ 8δ/(2−K−δ)^2+o(1);
    δ=0, A>0: H_T/m ≤ (8 A/(2−K)^2+o(1)) log L/L.          (3)

Here m~P/L, and combined errors O(P/L^7+P^(1/4)+L) are negligible in BOTH normalizations, so δ=0 is not obtained by treating a generic o(1) as o(log L/L). At δ=A=0, T=P and H_T=0 trivially.

## 3. Transfer to nearly-all robust rows

Pointwise nested-power lemma from companion: for each q≤T, the union over a≥1 of S(q,a) with |S(q,a)|≤R has cardinal ≤R, because S(q,a) decreases with a and empties beyond N. Hence among all row labels, ≤Rπ(T) may fail R-robustness due to some prime base ≤T. For actual BadFamily every prime base <P; any other failing row is among the H_T incidences. Therefore

    m−|D_R| ≤ Rπ(T)+H_T.                                  (4)

This is true simultaneously for all rows at a SINGLE N; no counting of individual deletions or independent witness assumption. For R=floor(L^B), set δ=0, A=B+2; PNT gives Rπ(T)/m=O(L^(−2)), (3) yields (A). For R=floor(P^δ), set A=2, T=P^(1−δ)/L²; Rπ(T)/m=O_δ(L^(−2)), (3) yields (B). For polynomial δ both counts are pointwise uniform in K. The fraction constants use 2−K≥8/25, exact:
    δ=1/1000: 1−8δ/(8/25−δ)^2 = 93761/101761 > .921;
    δ=1/10000: 1−8δ/(8/25−δ)^2 = 10153601/10233601 > .992.
Strict margins absorb o(1). No statement for δ not giving positive RHS.

## 4. Actual higher-multiplicity joint wedges

A new exact arithmetic strengthening: for an R-robust row i, any power t=q^a|N−i has ≥R+1 points in its congruence class among I (i plus its witnesses). Since t is odd (N even, labels odd), every gap between successive such labels is a positive even multiple of t. Thus

    2 R t ≤ P−3.                                          (5)

Take R=floor(P^δ), δ=3/1000. Define high primes q>sqrt(P/2); their number on a row is ≤3 since N≤P^1.68 for large P, but this cap is not used. If an R-robust row has at most one high prime base, (5) for its maximal power leaves low-prime log mass at least

    log(N−P) − log((P−3)/(2R)) = (K−1+δ−o(1))L.           (6)

If zero high bases the same lower bound follows from the entire log complement (since (P−3)/(2R)>1 eventually). All prime powers are counted with multiplicity in the low mass.

Use earlier `wallii-shared-terminal-local-deficits-20270101.md` §3: for I odd primes ≤P, even N in this sector,

    S_low = Σ_(i∈I) Σ_(q≤sqrt(P/2), a≥1:q^a|N−i) log q
          ≤ (1/2+o(1))P

uniform in N. This is an unconditional analytic PAPER input (ordinary maximal-residue BV up to sqrt(P)/log^B P weighted, BT plus reciprocal Mertens for short residual log strip, and uniform repeated-power mass o(P); primes dividing N contribute only bounded log mass as in that proof). Reference for BV there is R. C. Vaughan, *The Bombieri–Vinogradov theorem*, theorem 1, https://personal.science.psu.edu/rcv4/Bombieri.pdf ; for BT, MV 1973 theorem 2 eq.(1.10). No claim of new Lean certification or proof of the sharper desired M2/M3 bound. For independent check of this particular low-mass transfer: take D=sqrt(P)/L^C in maximal-residue BV for π(P;q,a), with log saving ≥3 and C chosen from that theorem, and sum the errors weighted by log q≤L. The BV version for π follows from theorem 1 for ψ by partial summation (the source also states this equivalent version); lower prime powers in ψ are negligible on this level by the same standard transfer. Explicitly one may instead apply the maximal-x ψ version below: on q≤D, split labels i≤P/L^4 at trivial cost O(P/L²) in total log prime-power mass by unique factorization and the row bound log(N−i)≪L; for larger i, log i=L+O(log L), the weighted ψ upper bounds (discard proper powers), and division by L−4log L gives first-power upper
    Σ_{q≤D,q∤N} log q C_q(N) ≤ [P Σ_{q≤D}log q/(q−1)+O(P/L²)]/(L−4log L) + o(P)
                            ≤ (1/2+o(1))P.
Here maximal-residue BV at x=P has sum ψ-errors O(P/L³), weighted log q gives O(P/L²); Σ log q/(q−1)=log D+o(L) by PNT partial summation. For q|N the only possible prime label is i=q, so their first-power total ≤log N=O(L). Residual shell D<q≤sqrt(P/2) contributes O(P/L) times Σ_{D<q≤sqrt(P/2)}log q/(q−1)=o(L), by BT and PNT, hence o(P). For repeated powers, first fix a large constant M. For q≤M and q^a≤P^(.1), BT on reduced classes gives O_M(P/L) times Σ_{q≤M,a≥2}log q/q^a=O_M(1), and q|N costs only O_M(L). The q≤M higher-power tail has trivial packing ≤P/q^a+1, giving o_M(P). For q>M trivial packing yields a coefficient Σ_{q>M}log q/[q(q−1)]→0 as M→∞ plus O(sqrt(N)L²)=o(P) from the +1 counts over q^a≤N, a≥2. First P→∞ then M→∞ yields repeated-power mass o(P). This proves the stated uniform S_low input directly from standard BV and BT, without any uniform moving-residue claim beyond the BV maximum.

From (6), at most [1/(2(K−1+δ))+o(1)]m robust rows can have 0 or 1 high prime base. Together with (B), true BadFamily must therefore have a fraction at least

    1−8δ/(2−K−δ)^2 − 1/(2(K−1+δ))−o(1)

of R-robust double-high centers. To get a uniform conservative numerical lower bound, minimize each favorable denominator separately over the band (this only weakens the assertion, and no joint maximization assumption is used):

    1−24000/100489−1500/2009 > 14/1000.

This is exact rational arithmetic. For each of these centers i choose any two high prime bases q<r. By robustness the sets J_q={j≠i:q|N−j}, J_r={k≠i:r|N−k} have ≥R points each. These sets are disjoint: if one j lay in both, qr would divide both N−i and N−j, so qr|(i−j), a nonzero even integer, and |i−j|≥2qr>P; impossible in [3,P]. This uses only actual labels and prime factors, not a synthetic graph. Therefore ≥R² distinct ordered witness pairs (j,k) for each center i. There are ≥(14/1000−o(1))m such centers, R/P^δ→1, giving (C) with the smaller constant 1/100. The witness labels need not themselves be robust. No multiple counting ambiguity: fixed prime choice per center, distinct centers or ordered witness pairs give distinct triples. Distinct primes can be inferred if necessary from gcds but this is not needed for lower count.

## 5. Quantitative interpretation, checks, and first remaining lock

(A) strengthens private-owner rarity to uniform individual robustness under arbitrary polylog deletion. (B) makes the robustness polynomial on a specified near-total subset. (C) requires many quantitatively distinct actual joint-deficit witnesses per genuine all-smooth family; earlier proofs that a fixed positive fraction of rows carry a disjoint wedge on ordinary heights do not resolve this higher-multiplicity cut (nor refute it). Conversely local degree multiplicities of this magnitude are not known inconsistent with genuine ordinary prime labels; a new upper bound or coherent overlap count is needed on actual wedge incidences, not reuse of a refuted generic wedge sparsity route. The first missing step is a uniform upper estimate for the joint witness mass, or a stronger coupling to the full rank system and all-row log mass. M2/M3, Lemma Ω and Goldbach remain open. No API changes.

Numerical companion tests actual nested sets and deterministic spacing for R=1,2,3, with chosen smooth threshold scaled for feasible P; no actual BadFamily is assumed. Exact rational comparisons and representative geometric implications are finite diagnostics, not evidence of an infinite closure. The companion test passed 319,431 robust power-spacing comparisons, 43,076 robust double centers and counted 1,715,331 actual ordered witness pairs, over the same 79-p arithmetic diagnostics as the companion note.
