# Mur II — synchronized many-column prime–rough grids

- **Author/lane:** ChatGPT, arithmetic/geometric specialist.
- **Date:** 2027-01-02 18 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR121 source 9ce42b12873aa3d1aa451ed50bc5483ee1bf2ee7.
- **Task ID:** issue #1 / Mur II / marked-overload small-mark fork.
- **Status:** proved structural implication under the inherited BF and its small-mark fork, NOT BF exclusion.
- **Dependencies:** `wallii-synchronized-rough-c4-20270102.md`, its cycle-16 marking/occupancy inputs, ordinary PNT. No new analytic distribution theorem.
  
## Statement

Same data as cycle 17: P odd prime, N even with P^(5/3)≤N≤P^1.68, m=π(P)−1, L=log P, h=2/3, gamma=10^−8, beta=.00205, rho=.02, U=P/L^5. In the small-mark branch there is an oriented collection of distinct odd-prime labels i≤P, with weights in [0,1] of total ≥.0003m. Each is assigned one high prime P^h<q≤U and one rough mark P^beta<d≤P^rho, all of whose prime bases exceed P^gamma, with qd | N−i. The alternative ≥.0006m of large prime marks is unaffected.

Fix r=14, theta=.285, delta=.001, bin width T=P^theta, and B=ceil(P^delta). For sufficiently large P uniformly in N, >.00029m marked weight of the small branch can be partitioned into row-disjoint B-by-r grids of actual distinct odd-prime labels i_{aj}, satisfying:
* q_a (a=1,...,B) distinct high primes in one width-T interval within a dyad R≤q<2R; d_1<...<d_r pairwise coprime rough marks, q_a d_j | N−i_{aj};
* for each j, an integer b_j=(i_{a1}−i_{aj})/(2q_a) is independent of a (b_1=0; all b_j distinct);
* u_{aj}=(N−i_{aj})/q_a=u_a+2b_j and u_a−u_c is divisible by D0=prod_j d_j>P^.0287 for every a,c.

If min_a q_a≥2P^.9713 then the entire reflected matrix N−i_{aj} is rank one: N−i_{aj}=q_a u_j. This improves the sufficient rank-one threshold 2P^.9959 from the cycle-17 rectangle argument. There is no guaranteed positive density in that upper band; the growing-grid assertion holds for the whole chosen collection. No claim of grid impossibility.

## General packing proof

Keep any fixed integer r≥2 and B=ceil(P^delta), 0<delta<theta<h. Partition dyads into half-open width-T bins. Within a bin let Q be number of active q's, E total current labels, e_q occupancy, D≤P^rho number of available marks. For q fixed and mark d fixed, odd labels congruent mod 2qd number ≤M=1+P/(2RP^beta). Each d has at most J=ceil(1.68/gamma) distinct prime bases. The number of rows at q whose mark has a common factor with a given mark (INCLUDING the given row) is at most H=J(1+P/(2RP^gamma)): for each common prime p>P^gamma, labels differ by multiples of 2qp. Thus sequentially choosing r rows with pairwise coprime marks gives at least (e_q−(r−1)H)_+^r ordered choices if e_q>(r−1)H, and otherwise the lower bound zero is valid. Each unordered successful choice corresponds to exactly r! ordered choices. Marks cannot coincide (each >1).

Order the r rows by increasing mark d_j. Its color is the ordered marks together with the r−1 signed nonzero integer gaps b_j=(i_1−i_j)/(2q), j≥2. Each gap has at most A=P/R possibilities (the number of signs and magnitudes is at most 2 floor(P/(2R))≤P/R). There are at most binom(D,r) A^(r−1) colors. For each fixed q and color, choosing i_1 forces every i_j exactly, and i_1 belongs to the single q,d_1 fiber. Color multiplicity is therefore ≤M irrespective of r.

Greedily delete rB labels whenever one color occurs at B distinct q's in the bin (choose one matching tuple per q). The original orientation ensures distinct labels across q, so deletion is legitimate and row-disjoint. After termination each color is present at fewer than B q's. Therefore
```
sum_q (e_q−(r−1)H)_+^r ≤ r! binom(D,r) A^(r−1) B M
                              ≤ D^r A^(r−1) B M .
```
For Q>0, elementary convexity (or power mean) and E≤(r−1)HQ+sum_q (e_q−(r−1)H)_+ imply
```
E ≤ (r−1)HQ + D Q^(1−1/r)(A^(r−1) B M)^(1/r).
```
For Q=0, E=0.

Sum the first term over all bins and dyads. Since sum of Q in a dyad is ≤2R, O(L) dyads, R≤U, the sum is O_r(P/L^4+L P^(1−gamma)), hence o(m). For the second, eventually R≥T≥1; bin count ≤2R/T, every bin Q≤2T, so second-term sum per dyad ≤4D R (A^(r−1) B M/T)^(1/r). Using M≤1+A/(2P^beta), B≤2P^delta, (x+y)^(1/r)≤x^(1/r)+y^(1/r), and R≤P, this is
```
O_r(P^(1+rho+(delta−theta)/r) +
    P^(1+rho+(delta−theta−beta)/r)).
```
Sufficient condition theta−delta>r rho. At r=14, delta=.001, theta=.285, the larger exponent is 1+.02−.284/14=3499/3500=.9997142857; smaller exponent < this. O(L) dyads give o(m) by PNT, uniformly in N (all constants depend only on fixed parameters). Hence residual weight o(m), removed weight >.00029m eventually. This proves the grid packing. No external approximation or averaging is used.

## Arithmetic and new stronger rank restriction

Write u_{aj}=u_a+2b_j, u_a=(N−i_{a1})/q_a. For every a,c, u_{aj}−u_{cj}=u_a−u_c. As d_j divides both u_{aj},u_{cj}, pairwise coprimality implies D0 divides u_a−u_c. For any distinct a,c and j,k:
```
det [[N−i_aj,N−i_ak],[N−i_cj,N−i_ck]]
 = 2(b_k−b_j) q_a q_c D0 * t_ac,
t_ac=(u_a−u_c)/D0 ∈ Z.
Delta_acjk = i_aj−i_ak−i_cj+i_ck
 = 2(b_k−b_j)(q_a−q_c) ≠ 0,
|Delta_acjk| ≤ PT/R.
```
The integer quotients t_ac are coherent: t_ac+t_ce=t_ae. Thus *every* minor has all 14 pairwise coprime rough marks as a divisor after normalization, not only the two involved columns. The matrix has rank ≤2 over Q even if not rank one.

For x=min(q_a,q_c), difference of u_a,u_c is bounded by N T/x²+P/x (the difference of i_a1/q_a and i_c1/q_c, each in [0,P/x], has abs ≤P/x). Therefore
```
|t_ac| < NT/(x² P^(r beta)) + P^(1−r beta)/x .
```
At r beta=.0287 and x≥2P^(1−r beta)=2P^.9713, the last term ≤1/2 and the first is ≤(1/4)P^(1.68+theta−2+r beta)=(1/4)P^(−.0063). Hence |t_ac|<1, so t_ac=0. If all q are above this threshold then all u_a equal; all rows of the reflected matrix are q_a times one common vector of cofactors. If the packing is applied only to the upper-band portion, all but o(m) of its weight are in rank-one grids. Nothing currently ensures the upper-band portion is positive.

More generally the number of distinct u_a inside any grid is ≤1+floor((NT/R²+P/R)/D0), by the common residue and range bound. This gives an exact quantitative dichotomy between many equal-cofactor rows or many nonzero minor indices; it is not an exclusion bound.

## Bibliography and next lock

The counting is a marked version of the common-neighbor / Zarankiewicz principle. The primary Fox–Sudakov survey *Dependent Random Choice*, p.3 Lemma 2.1 and p.4 Theorem 3.1 (PDF https://kam.mff.cuni.cz/~matousek/cla/paper-dependent-random-choice.pdf) discusses common-neighbor subsets; Theorem 3.1 bounds extremal edges for fixed bipartite H with one side of bounded degree r by c(H)n^(2−1/r). It does not give our uniform growing B or signed-gap alignment, and no transfer via c(H) is used. The explicit tuple/color counting above handles both features; the underlying Kővári–Sós–Turán paper DOI 10.4064/cm-3-1-50-57 was located, not imported as a bound. The only prime asymptotics used are inherited PNT for comparing o(m) and P/L. No Hughes, M2/M3 cancellation, or Lemma Ω estimate is claimed.

Exact finite checker tests the r-th power terminal inequality with integer arithmetic, the arithmetic identities on constructed grid specimens (some non-prime labels, explicitly synthetic), and the previous actual rank-one rectangle at relaxed scales. These do not prove asymptotic BF existence. Lean/lake absent locally. No paid calls.

**First unresolved estimate:** uniform o(m) upper bound on marked weight of these actual growing prime grid configurations (all bands), or independently eliminate the small-mark branch. Growing B and r coprime columns now require many simultaneously affine prime labels with common cofactor congruence and exact coherence. A generic bound only for rank-one configurations in the top band cannot exclude the whole family; the large-mark branch remains separate. No effective P0 and no Goldbach closure.

### Supplemental: rank-one packing already in q≥P^.90, with five columns

Apply the general packing to the subcollection with q≥P^.90, now r=5, delta=.16, theta=.262. The residual exponent is 1+.02−.102/5=.9996. Every grid has B=ceil(P^.16) q's and D0>P^.01025. Its quotient span divided by D0 is bounded by NT/(x²D0)+P/(xD0), x=min q≥P^.90, hence at most P^.13175+P^.08975. At most O(P^.13175) distinct u values occur. Partition the q's according to equal u (all five columns then rank one), discarding groups with fewer than ceil(P^.025) q's. The number of discarded q's in a grid is O(P^.15675)=o(B), uniform. Each carries five labels and weight ≤5, so over all row-disjoint grids the discarded marked weight is o(m) (there are at most m/(5B) grids). Thus all but o(m) weight of the upper-band subcollection q≥P^.90 is in genuine row-disjoint rank-one grids with five pairwise coprime rough columns and at least ceil(P^.025) distinct high-prime rows. This substantially lowers the upper-band threshold for *packing rank-one subgrids*, distinct from requiring the entire 14-column grid to have rank one. Again this conclusion does not assert that the band has positive mass, nor bound its rank-one grid count.
