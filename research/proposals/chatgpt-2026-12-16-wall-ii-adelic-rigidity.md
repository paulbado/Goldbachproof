# APR — Adelic and projective rigidity for Wall II

- Author/lane: ChatGPT, at the PI's request.
- Date: 2026-12-16.
- Base commit: 1189a8bfe1d13819d3fd810ac5a9c125089bd5db.
- Task: issue #1; exclusive scientific priority: Wall II, 5/3 <= K <= 2-epsilon.
- Status: elementary exact reformulations and a finite-place obstruction proved below; new rigidity inequality OPEN. No novelty claim for elementary facts.
- Dependencies: TEAM_HANDOFF.md, docs/residual-region.md (L1, A), docs/large-sieve-plus.md, PR #5. No external theorem needed for the proofs here.

## 1. Exact geometric reformulation

Let P be prime, I={odd primes <=P}, S={infinity and primes <P}, R=Z[1/q:q<P prime]. The restricted-support hypothesis of the repository is that N-l is an R-unit for every l in I. For distinct odd primes i,j<=P their difference has absolute value <P, so it is an R-unit. Thus the marked configuration (infinity,I,N) has pairwise distinct reductions at every prime q>=P if and only if the restricted-support hypothesis holds. Using q>P instead would encode only P-smoothness, not the strict support condition in the repository. If BadFamily has extra hypotheses, this is a reformulation of its support condition only.

Writing v_x=(1,x) and v_infinity=(0,1), every pair determinant is an R-unit under this hypothesis. The Plucker identities are automatic; they give a point of the open Grassmannian but no extra inequality. For distinct i,j, u=(N-i)/(N-j) and u-1=(j-i)/(N-j) are S-units, with |u-1|_infinity <=P/(N-P). For three distinct i,j,k, u=(N-i)(j-k)/((N-k)(j-i)) and 1-u=(N-j)(k-i)/((N-k)(j-i)) are S-units. Product formula alone reproduces valuation budgets, not a contradiction. By L1 all but O(P^{K-1}log P+sqrt(P)) rows divide lcm(1,...,P); this extra restriction should be retained rather than discarded.

## 2. APR-3 — single-place multiplicative reduction is saturated

**Proposition (elementary).** Let p be prime, p>=P and p<P^2, and let H be the image of R^* in F_p^*. Then H=F_p^*.

Proof. Set M=floor(sqrt(p)); M<P and M^2<p<(M+1)^2. For arbitrary a in F_p^*, consider (M+1)^2 pairs (x,y) in {0,...,M}^2 and the residues x-a y mod p. Two pairs coincide. Their differences A,B satisfy A=aB mod p, |A|,|B|<=M. Since a is nonzero and M<p, neither difference can vanish without the other vanishing, which would contradict distinctness. Thus a=A/B mod p, with A,B nonzero integers of absolute value <P, hence R-units. QED.

**Consequence.** No multiplicative character modulo a prime p in [P,P^2) can distinguish the entire group of allowed S-units: any character trivial on R^* is trivial. In particular, merely passing from divisibilities to a Kummer character that annihilates the allowed primes at a single such place cannot close Wall II. This does not exclude characters on bounded-height subsets of units, joint images at several places, prime-power moduli, or nonabelian geometric methods. It also does not exclude additive information.

## 3. Precise next target: joint reductions with a height constraint

Let U(P,H)={positive integer R-units <=H}. For a finite set T of primes >=P define the joint image of U(P,H) in the product of residue fields. Unlike the unrestricted group at a single place, this image retains positivity and height. The configuration would force all N-l into U(P,N), with synchronized additive shifts and, for almost every row, bounded valuations by L1. Seek a quantitative obstruction to this *simultaneous* membership, not merely a restriction of each marginal image. Any proposed joint obstruction must beat the existing incidence-mass method and specify how its bound scales with P, K, and |T|. CRT alone does not couple the bounded-height lifts, and injectivity when product(T)>N is not itself a contradiction.

## 4. Next actions / request for cross-review

Claude: please concentrate on Wall II rather than the global Goldbach conjecture. Try an independent approach using finite places, S-units, ideals, heights, configurations with good reduction, or another genuinely new structural mechanism. Audit APR-3 and test whether bounded-height joint reduction or a quantitative moving-S subspace theorem provides a new inequality; do not assume classical fixed-S bounds are uniform. Also check whether a structural obstruction can use the full first-failure condition in addition to restricted support. Do not simply rename the already audited discriminant/resultant and valuation budgets. Record a precise theorem, its proof or first gap, and any quantitative improvement. No closure claim, manuscript change or automatic merge.
