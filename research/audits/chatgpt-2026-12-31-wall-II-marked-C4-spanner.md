# Ω / Wall II: common-mark 4-cycle reconstruction in the I slab

- **Author (lane):** ChatGPT arithmetic/combinatorics specialist for PI Idriss Olivier Bado, separate from the paid lanes.
- **Date:** 2026-12-31 UTC.
- **Source commits:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint 73142c8d8226290e138b2e16d92000e596a7dc94.
- **Task:** issue #1 / Lemma Ω / genuine cofactor geometry within the critical I slab.
- **Status:** proved deterministic sublinear compression on two regions of I; conditional obstruction to independent marked lifting; no unconditional upper bound on their edge mass.
- **Dependencies:** 0d9e9e326f3fd0e5ba592c382ccec3dbd3e5d16d (high-sector cycle spanner), f948a53 (AM determinant shells), 919c549 (PD factorial formula), previous polygon redistribution witness and exact script (2026-12-30). PR #163 and the 30 Dec PM artefact audit were checked; this is a new deduction, not an extract from either paid lane.
- **Assumptions:** elementary divisibility, graph counting, PNT only for comparing sublinear core to m=π(P)-1; PD only for the explicitly conditional lifting tests.

## New statement

Let P tend to infinity, N even, K=log_P N∈[5/3,42/25]. Let ell range over odd primes in [3,P]. Write q<r for distinct prime factors of N−ell both exceeding sqrt(P), u=log_P q, t=log_P r, s=u+t. In the strict high-pair region considered below each edge represents a unique ell (qr>P), and each row has at most one eligible pair (s+.5>K).

Use the following two regions (overlap on the boundary s=1.346 is harmless; one may assign it only to the upper region):
    Dlo: 1.291≤s≤1.346, .725≤t<s−.5.
    Dhi: 1.346≤s≤1.414, 2s−1.99≤t<s−.5.

For the lower region partition s into eleven intervals [a,a+.005), a=1.291+.005j, 0≤j≤10. Include final right endpoint if needed. Define
    b0=max(.006,1.342−a),     b1=b0+.004.
On each s-interval and for each prime p with P^b0<p≤P^b1, form the genuine marked bipartite graph: its vertices are the actual q,r, edge iff (q,r) satisfies the region, pqr divides N−ell for an eligible row ell. Put v_e=(N−ell)/(pqr). Split into dyads on q,r. There exists a core Slo of marked incidences, size ≤55 P^(1987/2000)(1+floor(log_2 P))², which reconstructs **every marked** cofactor label from an alternating quotient of three kept labels in its same p-graph and dyad.

For the upper region similarly (no common mark, v_e=(N−ell)/(qr)) there exists a core Shi of size ≤5 P^(.995)(1+floor(log_2 P))² reconstructing every cofactor label. Both bounds are o(m), uniformly N, for P≥2^251. This reaches below the I endpoint 1.414, unlike the previous 1.58≤s≤1.64 theorem. It does not assert all arithmetic rows in Dlo are marked, nor assert full cycle balance.

## Proof

### 1. Exact C4 balance

For a simple four-cycle at fixed p (or no p in Dhi), the denominator of the products on its two alternating matchings is the same, p²q1q2r1r2 (omit p² in Dhi). Numerator factors N−ell lie in [N−P,N−3], so difference in cofactor products has integer absolute value bounded by
    (N²−(N−P)²)/P^(2(a+b0)) ≤ 2 P^(1+K−2(a+b0)).
In Dlo a+b0≥1.342, hence exponent ≤−.004. In Dhi with no mark exponent ≤1+1.68−2(1.346)=−.012. For P≥2^251, the bound is strictly below 1. Therefore opposite products agree exactly. Every valuation, with multiplicity, has corresponding alternating sum zero.

### 2. Sparse core

For each graph use lexicographic greedy insertion: retain edge unless a path of length≤3 already connects its endpoints. Every skipped edge closes a simple C4 with kept path; every kept graph is C4-free. If the two parts have cardinality L,R and retained graph z edges, counting pairs of left vertices with a common right neighbour gives
    Σ_r d_r(d_r−1)≤L(L−1).
By Cauchy z²/R−z≤L², so z≤R+L sqrt(R) (positive quadratic root). This is the elementary bipartite Zarankiewicz bound; no external extremal-graph constant is imported.

For a nonempty dyad take an actual edge with exponents u,t; its vertex counts satisfy L≤2P^u,R≤2P^t. Thus z≤5P^max(t,u+t/2). In Dlo, t<s−.5, u+t/2=s−t/2≤a+.005−.725/2. After summing over ≤P^b1 common primes, exponent ≤a+.005−.3625+b1 ≤.9935 (first ten slabs ≤.9885, final slab .9935). Sum over eleven intervals and at most (1+floor(log_2 P))² dyads. In Dhi, t≤.914 and u+t/2≤s−(2s−1.99)/2=.995. This gives the stated explicit constants. Reconstruction uses the original C4 integer equality, not a heuristic about rank. Marked incidences at different p may refer to the same row; they are counted separately, never treated as independent prime rows.

### 3. Conditional obstruction: residual PD marks

In either graph take B=(.07,.09] as exponent band for a *second* mark, disjoint from the common p band (b1≤.055). If the one-edge conditional residual PD distribution of mass w' (after removing common p) is maintained conditional on the entire fixed labelled graph, define M_e as the number of parts in B (arithmetic analogue: valuations summed with multiplicity). Uniformly, Dlo w'=K−s−b≥5/3−1.346−.055>.18; Dhi w'=K−s≥5/3−1.414>.18. By 919c549's ordered factorial density, first moment λ=log(9/7), second factorial λ², hence variance λ. The atanh series with argument 1/8 gives 1/4<λ<.26. A nonzero atom is at most P(M≥1)≤λ<.26, zero atom at most 1−λ+λ²/2<.7838<.79 by the first two Bonferroni terms.

Given graph and S, every omitted edge satisfies M_e=M_f1−M_f2+M_f3. Under independent conditional margins the probability of all identities is ≤(.79)^(E−|S|) (condition first on S); use this separately for each fixed graph, or for a joint graph family only if the required conditional independence is genuinely assumed across all marked incidences. For **any** coupling obeying those identities and keeping these conditional margins, taking covariance with M_e gives Var M_e=Σ±Cov(M_e,M_fi), so for each omission one covariance has magnitude >1/12, with E−|S| distinct unordered pairs. Full covariance matrix has rank≤|S| by linear reconstruction, diagonals in (.25,.26), and Σ_{e≠f} Cov(M_e,M_f)^2 ≥ E²/(16|S|)−(.26)^2 E.

These bounds are conditional, not contradictions of an ordinary one-row PD law. In particular conditioning on an actual graph may destroy those margins; an artificial marked completion can be highly dependent.

### 4. Mass relevance and donor test

The old PD high-pair field has density H≥3/u when t>K−1 (see 0d9e9e3, section 3). For both strips this holds. Dlo area ∫_{1.291}^{1.346}(s−.5−.725)ds=2057/400000; u≤.621. By residual Palm formula expected count of the selected common p is log(b1/b0)≥.004/.055. Thus the normalized expected common-mark incidence mass in old law is at least
    (2057/400000)*(3/.621)*(.004/.055)=187/103500.
An 11/20 mixture retains at least 2057/2070000. This is a first-moment statement, not simultaneous incidence or mark-realization theorem. Dhi area ∫(1.49−s)ds=.00748, and u≤.644; old PD high-pair mass there at least .00748*3/.644>.0348, old-law mixture >.0191.

The previous polygon-redistribution donor field uses trimmed grid cells. Exact auditing of only cells wholly contained in Dlo or Dhi (companion script, same rational rounding and exception list) gives:
    Dlo mass 498106331419/2500000000000 = .1992425325676,
    Dlo s-weight 1318914027859213/5000000000000000;
    Dhi mass 865510792933/2500000000000 = .3462043171732,
    Dhi s-weight 2382868319110853/5000000000000000 = .4765736638221706.
Thus a genuine realization of that insertion field requires unmarked C4 relations in ≥.3462m rows asymptotically. Marked conditional PD, if also imposed, gives ≥.19924*(.004/.055)m lower mark incidences. No claim that the donor construction supplies such marks or realizes the identities.

## Bibliography / proof-level transfer

The earlier proof 0d9e9e3 audited Algorithm SPANNER and Lemmas 1–2 (pp.84–85) of Althöfer, Das, Dobkin, Joseph and Soares, *On sparse spanners of weighted graphs*, DCG 9 (1993), DOI 10.1007/BF02189308. Here transfer is to 3-spanners per common prime, and the needed extremal bound proved directly by shared-neighbour counting. Related source: Kővári–Sós–Turán, *On a problem of K. Zarankiewicz*, Colloq. Math. 3 (1954), pp.50–57, DOI 10.4064/cm-3-1-50-57 (publisher metadata verified; original download not accessible). The shared-neighbour counting proof and general asymmetric bound was also inspected in J. Verstraëte's course notes, §4.3, Thm 4.7, https://mathweb.ucsd.edu/~jverstra/Course-4-Revised.pdf#page=4; the special-case proof above is self-contained. Unlike a generic spanner theorem the arithmetic argument depends critically on one *actual* matching denominator and the integral product gap; neither abstract factor-vector donor laws nor almost-all h distribution yields that identity. Hughes arXiv:2612.15815 Theorem 12 moving-height reflection not used; its reflection obstacle is unchanged. The distinction between graph compression and complete rank-one components is essential; C4-balance does not force balance on untested long cycles.

## Verification and first remaining lock

Companion script checks exponent margins, PD constants, and exact donor integrals, and on 200 synthetic finite bipartite graphs checks 9773 omitted label reconstructions. Companion script commit d36718ec58b91512a130dbb65485e7165ce90045 also verifies a genuine Dhi C4 with distinct nonconstant cofactors (P=1000003; N=10232359924; q=(3011,2657), r=(45307,75511); row-major ell=(906649,996979,509,90847), v=(75,45,85,51), alternating product 3825). All primes, height and strip constraints verified by integer powers/trial division. This finite C4 crosses r dyads, so it illustrates the arithmetic identity, not omitted-edge reconstruction in one dyad. Synthetic cases are diagnostics only; the genuine C4 is not a positive-density arithmetic realization. Lean/lake not executable. Asymptotic bound is mathematically elementary but the conservative sufficient P≥2^251 is enormous; no finite-bridge claim.

The first unsupported estimate remains genuine V_(16,rest)^+≤.296 (S=1.10, delta=1/3000), Lemma Ω and Wall II open. Need a genuine bound on arithmetic cofactor marks conditioned on shared graph labels, or number of edges permitting these strong relations. Existing bounded-radius rank-one sparsity applies only when longer-cycle identities hold and clusters have controlled overlaps; C4-only compression doesn't certify that hypothesis. Main untouched. No API calls or reruns, no workflow/plafond modification; no new usage claims beyond already audited PM data. Goldbach not solved.
