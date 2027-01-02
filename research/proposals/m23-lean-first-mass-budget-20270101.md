# M2/M3 — Lean-first exact mass budget and quantitative repeated-power bound

- **Author (lane):** ChatGPT coordinator; arithmetic, sieve, harmonic specialists (separate session lanes)
- **Date:** 2027-01-01 UTC
- **Base commit:** `43f9d1c26d22669b9c383e316faa92d499fc0e7d` (PR #121 research head; main untouched)
- **Task ID:** issue #1 / PR #121 / Mur II
- **Status:** paper-proved integer reduction and explicit elementary tail; candidate Lean bridge awaiting CI; uniform first-power bound open.
- **Assumptions:** PNT for asymptotic corollary; fixed epsilon>0, P<N≤P^(2−epsilon). No uniform varying-modulus PNT assumed.
- **Dependencies:** Goldbach/M23Sweep.lean, WilliamsonSmoothRows.lean, WilliamsonResidual.lean; pinned Mathlib v4.36.0, Mathlib/NumberTheory/LSeries/WeakPNT.lean (Nat.isEquivalent_primeCounting, Nat.isEquivalent_card_prime_modEq).

## Exact target

Let I=idxFin P, n_i=N-i. For P>0, all n_i in a bad family have prime factors <P. Therefore the integer bound
`(∏ i ∈ idxFin P, M23Sweep.low (P-1) (N-i)) < (N-P)^(idxFin P).card`
implies not BadFamily P N. In Goldbach/M23Mass.lean, take y=P-1 in split_row; mid is empty and topPart is empty in a bad family by good_iff and badFamily_no_good_row. Then low=n_i≥N-P; multiply. No capped first or second moment is necessary for excluding a bad family. The integer product bound is itself still open.

## Quantitative repeated-power budget (refines earlier qualitative tail controls)

Let C(m)=#{i ∈ I : m | N-i} and R=∑_{q prime,k≥2,q^k≤N} log(q) C(q^k). For integers L≥2 with L²≤P<N,
```
R ≤ 2 L log L · π(P) + P (3 log(L+1)+1)/L
    + √P log P + √N log N .
```
1. For q^k≤L², q≤L and the sum of log q over k≥2 for each q is ≤2 log L; C(q^k)≤π(P). Cost ≤2L log L π(P).
2. For L²<q^k≤P, interval packing gives C(q^k)≤P/q^k+1. For q≤L the sum of q^(−k) over q^k>L² is ≤2/L² by the geometric series, giving ≤2 log L/L after summing over bases with log weights. For q>L, the infinite weighted tail is ≤∑_{n>L} log(n)/(n(n−1)). Telescope 1/(n(n−1))=1/(n−1)−1/n, use log(1+1/n)≤1/n and ∑_{n≥L+1}1/n²≤1/L, obtaining ≤(log(L+1)+1)/L. The weighted +1 terms cost ≤√P log P, since q≤√P and each base contributes ≤log P.
3. For q^k>P each power hits at most one row (differences ≤P−3), and q≤√N, so ≤√N log N.
Combine, replacing 2 log L+log(L+1) by 3 log(L+1).
With L=floor(√log P) eventually, ordinary PNT gives π(P)≤2P/log P eventually. Uniformly for P<N≤P^(2−epsilon), R/P=O(loglog P/√log P)+O(P^(−epsilon/2) log P)=o(1). Not uniform when epsilon tends to zero, and no effective threshold for this PNT application is claimed.

Numerical diagnostic: SPF enumeration checked 554662 triples (P,N,L) for prime 5≤P≤127, even P<N<P², 2≤L≤floor(√P); no violation (floating point, not certification). Max observed R/bound≈0.076281 at (7,30,2).

**Sharper parity count (arithmetic lane).** For even N and odd prime indices, rows for which some q^e | n_i, e≥2, 2q^e>P−3, inject into primes q≤√N. Choose one such q,e per row. If the same q is chosen twice, its smaller chosen power divides both complements; that odd power is > (P−3)/2, so WilliamsonResidual.large_prime_unique_row forces identical indices. Thus at most π(√N) rows, total log mass ≤π(√N)log N, without prime distribution. Includes q² below the threshold but q^e above it. Diagnostic witness P=251,N=12038,i=59,q=11,e=3; 1331 divides N−59=11979 whereas 121≤124.

## First unsupported estimate

F(P,N)=∑_{q<P,q prime} log q · C(q). Log of the small-factor product equals F plus the restricted repeated-power tail. For P^(5/3)≤N≤P^(2−epsilon), |I|log(N−P)≥(5/3−o(1))P by ordinary PNT. Any fixed δ>0 and uniform F≤(5/3−δ)P eventually would imply the strict product budget, using the above tail. This is the first unsupported estimate, not a proof of Goldbach. The fixed-modulus Nat.isEquivalent_card_prime_modEq does not give uniformity for q growing with P; even q=P prime and residue 3 gives one prime, versus a predicted ~1/log P, so do not infer uniform relative estimates.

## Bibliographic / formal coverage

- Sieve lane: pinned Mathlib WeakPNT.lean proves ordinary PNT and fixed-modulus PNT. For the capped first moment, candidate dependency https://github.com/kimihiro64/bombieri-vinogradov/tree/7a1748306e026825ed6a5555516cc2f28989b2ac exports a BV theorem with exponent θ<1/2, uniform reduced classes in the summed error; source Solution.lean and Challenge.lean inspected by specialist. Reported CI success 33976826783, raw logs unavailable, no independent axiom audit or port (v4.33.1 vs v4.36.0); do not import the challenge placeholder. If independently validated, θ=.49999 gives capped first moment limit .2(1+log(θ/.2))=.383254146... >.38325. Excluding q|N costs o(1) uniformly since ∑_{q|N}log q≤log N, splitting at log P, and excluding 2 is negligible. No second moment for moduli products above P^.5 or uniform F follows.
- Arithmetic lane: exact product bridge and generalized high-power row count above.
- Harmonic lane: CRT-consistent countermodel to BV pair transfer (not supported on actual prime labels ≤P): fix 1/4<a<b<1/2, log(b/a)<1, B={p:P^a<p≤P^b}. Choose exactly one p∈B to hit N0 mod p with prob 1/(p−1), or none with remaining probability; other coordinates avoid N0 uniformly, independent conditional on choice; independent uniform units outside B. Each single reduced marginal is uniform and d≤√P contains at most one B prime. All pair hits for distinct B primes vanish although expected independent pair mass with log weights tends (b−a)^2/2, by reciprocal-prime estimates. This illustrates why global consistency alone, without support on actual short prime-label interval, does not close the pair estimate. Not a counterexample to Goldbach or to a statement explicitly assuming short support.

## Next action

Lean-first as instructed by PI: compile bridge, then formalize C, interval packing, geometric/log bounds and PNT tail. Port and independently audit external BV before relying on it. Attack F band by band; also exploit any actual short-support consistency beyond abstract models. Generate formal lemmas without human-readable length constraint; reconstruct later. No paid calls or reruns, no main modification. Every analytical input must become an actual theorem with audited dependencies before claiming closure.
