# Wall II: a saturated factor-law countermodel to deduction from low-product moments

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-22
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / Lemma Ω / window W (PR #59)
- **Status:** proved — abstract information obstruction, not a counterexample to any arithmetic conjecture. A probability law on factor sizes is constructed explicitly; it is not a law of integer factorizations of the actual shifted primes.
- **Assumptions:** none for the model theorem. For the comparison with arithmetic moments only: classical Bombieri–Vinogradov with maximum over reduced residues, PNT and Mertens (as used in docs/distribution-profile.md §1, Lemma T). No extension of the distribution level is assumed.
- **Dependencies:** PR #59, head 453f8835343db57505b671a7401252728ddcf4e1 (its forcing window and average calculation); PR #55, head 18b08023caec825ed19c9c715b7c811b6905dc24 (its proposed full-row pair cap, not assumed true); docs/distribution-profile.md §1.

## Statement

Write K = 5/3, or more generally fix 5/3 ≤ K < 2. Put a = K−1 and b = 2−K. Consider abstract rows consisting of positive factor-log sizes at most 1 with total mass K. There exists a limiting factor-size law with the following properties simultaneously:

1. For every fixed r ≥ 1, and every continuous test f compactly supported in the positive orthant with sum of coordinates strictly below **K−1** (in particular below 1/2), its ordered distinct-factor factorial moment tends to
   `∫ f(t_1,…,t_r) dt_1…dt_r/(t_1…t_r)`.
   Below exponent 1/2 these are exactly the leading fixed polynomial-size, distinct-prime moments supplied by ordinary BV. The abstract equality actually persists up to exponent K−1, beyond that theorem.
2. If S is the sum of sizes at most 1/2, then S ≤ 1/2 or S ≥ K−1, on **every row** of each approximating finite model. Consequently the PR #59 window [K−1−δ, K−1−δ/4] has zero mass for every fixed 0 < δ < K−3/2.
3. Mean small-factor mass tends to 1/2. Mean large-factor mass tends to K−1/2, exactly the trivial Ω threshold. No size exceeds 1.
4. At K=5/3 the limiting one-factor log-weighted density on (1/2,1) is 1 up to 2/3 and 3 thereafter. The unordered distinct large-pair density relative to dt du/(tu), t<u, is at most 5. In particular its density weighted by the smaller size is at most 6 per unit area: far below the proposed 288 in PR #55. The comparison extends to moving logarithmic grids as detailed below.

This establishes an obstruction to deducing a strict Ω saving (or W) from these low-product limiting moment identities, per-row mass, and those *upper* large-factor and pair bounds alone. It does not show that an actual BadFamily exists.

## Proof or derivation

### 1. Construction

Choose m uniformly on [a,1]. Independently choose a uniform permutation of n objects. If its cycles have lengths k_1,…,k_j, put in the row the sizes m k_i/n (one size for each cycle). Append the additional size v = K−m. All sizes are positive, at most 1, and sum exactly K. Since m ≤ 1, at most one cycle size is strictly greater than 1/2. The appended size is in [a,1], strictly above 1/2.

If there is no large cycle size, S=m≥a. If there is one, of size x>1/2, then S=m−x<1/2. In particular, the gap (1/2,a) is exact, including at finite n. Since δ<a−1/2, both endpoints of the window lie strictly inside this gap. No averaging, numerical experiment, or conjecture enters this exclusion.

### 2. All accessible fixed low-product factorial moments — and further, up to K−1

For prescribed ordered positive cycle lengths h_1,…,h_r with H=sum h_i ≤ n, the expected count of ordered tuples of distinct cycles of those lengths in a uniform permutation is exactly 1/(h_1…h_r). Indeed the number of ways of choosing and cyclically ordering the disjoint ordered cycle supports is (n)_H/(h_1…h_r); each choice extends to (n−H)! permutations. Divide by n!. For H>n the expected count is zero. Repeated lengths are allowed; the distinct cycle objects, not lengths, are being ordered.

The appendage is never in a test supported below total a=K−1. Conditional on m, the factorial moment of f is therefore
```
sum_{h_i≥1, sum h_i≤n} f(m h_1/n,…,m h_r/n)/(h_1…h_r).
```
On the support the sum restriction is automatic, because total size ≤a−η for some η>0 and m≥a. Rewrite 1/h_i as (m/n)/(m h_i/n). This is a Riemann sum of f(t)/(t_1…t_r). Its support is compact away from the coordinate hyperplanes; the convergence is uniform in m∈[a,1] because the mesh is at most 1/n, with a fixed compact support and uniform continuity. Thus the stated limit also holds after averaging m.

For the arithmetic comparison, write L=log P and t(q)=log q/L. For each even N in the stated band (including its critical block), take the sum over distinct ordered primes q_i and prime rows ell≤P, of f(t(q_1),…,t(q_r)) times the indicator q_1…q_r | N−ell. Normalize by L/P. The support has all t_i≥c>0 and total ≤1/2−η, so the product d≤P^(1/2−η) is squarefree, and each d has at most r! ordered representations. For (d,N)=1, BV bounds the sum of the errors of replacing the row count by li(P)/φ(d) by o(P/L), uniformly in N. Removing ell=2 costs O_r(P^(1/2−η)), also negligible. For a nonreduced residue, a row can occur only if ell is a prime dividing both N and d; the total contribution is at most O_r(P^(1/2−η)) again. In the main term, excluding primes dividing N removes a mass o(1): at most O_K(1/c) such primes have t≥c and each has reciprocal O(P^(−c)); other reciprocal sums over the fixed exponent support are bounded. Replacing 1/(q−1) by 1/q incurs o(1). By Mertens and removal of coincident primes (cost O(P^(−c)) times bounded reciprocal sums), the resulting multidimensional prime reciprocal sum converges to the displayed integral. Thus the model matches the entire family of these fixed tests, not just first moments.

Scope: this does not reproduce individual integer-valued residue counts, small fixed primes, prime powers, arbitrary P-dependent high-dimensional tests, correlations across different rows, or identities involving shared actual prime labels. The distinct-factor model includes size multiplicities from distinct cycles. It is a relaxed information model, and those omitted arithmetic constraints may be decisive.

### 2b. A sharper barrier and an explicit discriminating test

In fact the argument just given matches all fixed log-size factorial moments with total exponent below a=K−1, including tests above the BV level. For tests supported exclusively on small coordinates 0<t_i<1/2, but with unrestricted total T=sum t_i, the same conditional Riemann sum has an additional cutoff T≤m. Integrating over uniform m gives the exact limiting factorial intensity
```
H(T) dt_1…dt_r/(t_1…t_r),
H(T) = 1                         (T≤a),
       (1−T)/(1−a)               (a<T<1),
       0                         (T≥1).
```
The conditional Riemann convergence remains valid: the only new boundary is the hyperplane T=m, of measure zero; the integrand is bounded on a fixed compact support away from zero, so dominated convergence applies in m. Rectangular indicator tests in that support are also Riemann integrable. At K=5/3 even a hypothetical ordinary product-moment extension exactly to exponent 2/3 would therefore not distinguish this model by those tests. In particular a pair-divisibility test with total exponent within the forcing window just below 2/3 is insufficient on its own: a tail test detecting additional factors, or other structure, is required.

Conversely take two distinct small factors whose sizes lie in J=[3/8,2/5]. Their total is between 3/4 and 4/5, so H(T)=3(1−T)≤3/4. The unrestricted reciprocal-product moment baseline is M=(log(16/15))². The model's expected ordered pair count in J² is at most 3M/4, with a deficit at least M/4>1/1024, because log(16/15)>1/16. To eliminate this specific model by this test it would suffice to prove a uniform arithmetic lower bound strictly greater than 3M/4 (with fixed slack) for the corresponding normalized ordered distinct-prime count. Such an estimate addresses composite moduli up to P^(4/5) with varying residue N, and is not known from BV. It is a concrete discriminating test, **not** by itself a sufficient condition for W or Ω, since other abstract models might survive it. No such beyond-level estimate is asserted here.

### 3. Exact small and large mass; bounded marginal

For r=1 the expected number of cycles of length h is 1/h. Conditional on m, the expected weighted mass in an interval I⊂(0,1] is therefore (m/n) times the number of h∈[1,n] with mh/n∈I. This converges to the length of I∩(0,m), including intervals touching zero. In particular E[S|m]=(m/n) floor(n/(2m)) → 1/2 uniformly. The total log mass is K, so the large part approaches K−1/2.

Averaging this conditional size-weighted intensity and adding the atom v=K−m gives an absolutely continuous log-weighted marginal C(t) dt:
- for 0<t<a, C(t)=1;
- for a<t<1, C(t)=(1−t)/b+t/b=1/b.

Endpoints have zero limiting mass. For K=5/3, the large density is thus 1 and 3 as claimed. It satisfies the Brun–Titchmarsh limiting marginal cap 2/(1−t) on (.5,1), and the integrated mass is (a−1/2)+(1−a)/b=K−1/2. At K=5/3 this is 7/6. Thus ordinary small-prime mass together with this smooth, low large-prime marginal need not force any positive Ω saving. The model also has no outside factors or additional log mass from powers.

### 4. Joint large-pair density, including moving cells

There is at most one pair per row. With labelled coordinates x (large cycle) and v (appendage), conditional intensity in x is dx/x on 1/2<x<m and the v density is 1/b on (a,1). The joint density is
```
(1/(b x)) * 1{1/2<x, a<v<1, x+v<K}.
```
Therefore after sorting t=min(x,v), u=max(x,v), the density relative to ordinary area is
```
ρ(t,u) = (1/b) * (1{u>a}/t + 1{t>a}/u)
         * 1{1/2<t<u<1, t+u<K}.
```
There is no diagonal mass in the limit. Multiplying by tu bounds the density relative to dt du/(tu) by (t+u)/b≤K/b, and multiplying by t bounds the smaller-log-weighted density by 2/b. At K=5/3 these are 5 and 6 respectively. In particular the latter is below the PR #55 proposed cap 32/(2−K)^2=288. The pair density even vanishes when t+u<1/2+a, including the narrow pair strip of PR #59. The same comparison 2/b<32/b² holds for the general fixed K band.

If the geometric grid has O(L²) pairs of logarithmic cells, mesh O(1/L), choose n=ceil(L^4). For every interval I⊂(1/2,1), the conditional inner first-moment sum over h with mh/n∈I differs from its integral dx/x on I∩(1/2,m) by O(1/n), uniformly in endpoints and m: away from zero the integrand is bounded with bounded derivative, and there are two boundary partial cells. Conditional on m the appended v is fixed. Integrating the product with the cell indicator for v preserves the error bound. Sorting gives two rectangles for off-diagonal cells, and the same bound for the diagonal cell's pair count by regarding it as a single labelled rectangle. Weighted cells with the smaller size have a uniformly Lipschitz bounded integrand on x≥1/2, even across x=v. The same error estimate applies. Summing over all cells incurs O(L²/n)=o(1). In fact for standard fixed-ratio cells the O(1/n) error per cell is o(L^−2). Thus this countermodel is not dependent on a singular limiting pair measure that would violate the proposed cell bounds at shrinking mesh.

### 5. Finite checks and formal scope

The companion Python program enumerates permutations for n≤7 to verify the ordered factorial moment identity exactly with rational arithmetic, checks the gap for all integer partitions of n≤24 against a rational grid of m, and checks the density constants and mass formula with fractions. Execution passed 952 exact moment identities and 227,447 exact row/window probes. It also checks the small-mass mean on a rational grid against its exact uniform finite-n error bound. Lean companion verifies the elementary gap implication, window exclusion, appendage bounds and constants. The Riemann-sum and analytic moment comparisons are ordinary mathematical derivations, not declared formalized in Lean.

## First unsupported estimate / gaps

A new arithmetic input is needed to forbid the factor-size law above. This is not an assertion that W is false in the actual rows or that no proof can use BV plus further structure. In particular a pointwise bound for suitably chosen joint divisibilities with product exponent strictly above K−1 for this model (a concrete discriminator is §2b), or an arithmetic relation linking rows and actual prime labels not captured by the model, could rule it out. This argument does not supply that estimate. It also does not check all constraints in other PRs (e.g. rank chains, private factors, factorial moments of incidences across rows); those are not automatically constraints on the size law alone.

The proof is at fixed exponent K (or a sequence tending to it); it is an obstruction at the leading scale, not a statement about explicit finite thresholds. The row mass K models log(N−ell)/log P=K+o(1), not its exact ell-dependence. No finite simulation is used in place of an arithmetic theorem.

## Quantitative gain (or quantified obstruction)

At K=5/3, W with δ=1/500 asks for mass at least 0.001, whereas the model has exactly zero for every n; the witness mass is also zero. The average-over-height lower bound >0.00105 in PR #59 does not exclude an atypical height law. The model matches every fixed low-product distinct-factor test above and saturates Ω at 7/6, even with a large-pair coefficient at most 6 instead of 288 in the smaller-log-weighted area measure. Thus even a 48-fold tightening of that pair cap to 6 would not, in isolation with these low-product and marginal inputs, prove W. These numerical comparisons refer to the abstract model with unrestricted factor labels, not a numerical refutation of Goldbach or of Lemma Ω.

## Next action

Attack a specific beyond-BV product test: the ordered pair moment in §2b already distinguishes this model with an explicit gap >1/1024; alternatively a test near the forcing window must include a signed tail adjustment for further small factors, not merely the pair count below 2/3. Alternatively exploit the actual shared-label incidence structure, which this permutation construction deliberately omits. Any improved sieve or distribution estimate must be checked against the model before treating it as sufficient for pointwise W. No change to main and no paid API calls.
