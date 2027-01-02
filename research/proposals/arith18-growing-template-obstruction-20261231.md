# Mur II — genuine growing equal-entry template obstruction, without saturation

- **Author (lane):** ChatGPT arithmetic/combinatorics, PI Idriss Olivier Bado.
- **Date:** 2026-12-31 UTC, 18 UTC cycle.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; #121 initial a74edae65e03098bf568bc38b745bf9b6d3668db.
- **Task ID:** issue #1 / repeated residual templates, continuing dc9c6b7df05cc05263fa23ae3d5b7c55062c2b61 and a8d90200be26e3e3111c3daf04d5b51d07bb7cb1.
- **Status:** unconditional asymptotic counter-obstruction to a GENERIC same-template multiplicity upper, including polynomially growing residual d; no counterexample to saturation-dependent claim or to Goldbach. No paid calls/reruns/main changes.
- **Assumptions:** only PNT, e.g. A. Selberg, *An elementary proof of the prime-number theorem*, Annals 50 (1949), 305–313, [primary source](https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf), §1 (1.1),(1.2), §4 theorem theta(x)/x→1. Partial summation gives pi(x)~x/log x and sum_{P^a<p≤P^b}1/p→log(b/a), fixed 0<a<b. No short interval, moving AP, PD or joint-deficit hypothesis.
- **Dependencies:** Elementary short-cycle packing from dc9c6b7 §3 re-derived below. Unlike 1612df5 and 4f0a3a2f generic-cohort constructions, this fixes a common POLYNOMIALLY GROWING residual before any row averaging; not just a new unsigned mass bound.

## Statement

Fix any real beta with 4·10^−22 < beta ≤ .001, and let P→∞ through primes. For every sufficiently large P choose prime d=d(P) in (P^beta,2P^beta]. There exists an even integer N∈[P^(5/3),2P^(5/3)] and a family of edge-disjoint genuine labelled cycles of some common length 2j∈{4,6,8,10,12} in the graph from dc9c6b7 r=12, such that:

- Each edge corresponds to a distinct odd prime ell≤P; n=N−ell=q q' v with exactly two distinct high prime factors q,q' in (sqrt(P),P]. Write top12 canonical prime product M_12(v) (with multiplicities) and residual v/M_12(v).
- Each q in (P^.7800,P^.7801], q' in (P^.8200,P^.8201]; .0004≤log_P v≤.147, q'≤P^.9991, d≤v^.025.
- Every edge has the SAME polynomially growing residual d, i.e. the ordered template at the chosen length is (d,d,...,d), balanced, satisfying the new lower cut d>P^(4·10^−22).
- Number of these cycles at this N is ≥ c0 P^(1−beta)/(480 log² P), where
      c0 = 1/(4·20000²·1200^11·12!) >0.
  In particular beta=.001 gives ≥ P^(.999−o(1)) repeated cycles, strictly above P^(.97795−o(1)), which was the saturation-required repetition exponent in dc9c6b7.

All claims concern the actual prime labels at one height, not an independent-prime model; d and N can vary with P. This rules out any uniform generic bound O(P^(.97795+eps)) for eps<.02105 even with the growing-residual exclusion. It does NOT assert that N is saturated or that b≤.31.

## Proof / derivation

### 1. Construct integers with a prespecified residual

Write X=P^(5/3). Fix d prime as above (PNT ensures existence). Select q and q' in the two power ranges of the statement. Independently select 11 ordered small primes z_i in (P^.00550,P^.00551], allowing multiplicities; write U=prod z_i, T=X/(d q q' U). Finally choose a prime s in (T,(2−P/X)T]. Then n=d q q' U s lies in (X,2X−P]. All factors odd eventually.

The limiting exponent bounds for T (factor 2 in d absorbed as o(1)) are

    5/3−.001−.7801−.8201−11*.00551 = .00485666... > .0048,
    5/3−.7800−.8200−11*.00550      = .00616666... < .0063.

Thus T≥P^.0048 and s≤P^.0063 eventually, uniformly in all choices; every z_i and s exceeds d. Further w=log_P v=log_P(n/(q q'))∈[5/3−.7801−.8201,5/3−.7800−.8200+log_P 2]⊂(.0004,.147), and log_P d≤beta+o(1)≤.001+o(1)<.025*(5/3−.7801−.8201)≤.025 w. Hence d≤v^.025, d≤P^.003675, d>P^(4·10^−22). The high distinct factors are exactly q,q'; the canonical top12 factors of v=dUs are the 11 z_i and s, with multiplicities. Residual exactly the predetermined prime d. No smooth-number approximation is used.

For all T in the above uniform range and large P, PNT gives
    # {prime s∈(T,(2−P/X)T]} ≥ T/(4 log P).
Indeed 2−P/X≥1.9 eventually, pi(1.9T)−pi(T)~.9T/log T uniformly for all T≥P^.0048, and log T≤log P. Fixed exponent prime reciprocal sums have limits log(b/a); in the q and q' ranges each is >1/20000 eventually, because log(b/a)≥(b−a)/b and half these lower limits exceed 1/20000. For z range similarly >1/1200. Thus total ordered tuples ≥ X/(4d log P)·(1/20000)²·(1/1200)^11. Each resulting n has unique q,q' by their disjoint prime ranges and fixed d. Its 12 remaining prime factors (including repeated factors) can be ordered in at most 12! ways to label z_1,...,z_11,s. Therefore the set S of DISTINCT n satisfies

    #S ≥ c0 X/(d log P).

Uniformity uses only PNT at a fixed small power of P, not prime counting in submultiplicative short intervals.

### 2. Average genuine prime labels, no Goldbach hypothesis

For each n∈S and every odd prime ell≤P, N=n+ell is even in [X,2X]. All pairs (n,ell) contribute exactly once to a labelled edge at a particular height. Distinct n give distinct prime labels at a fixed N, and for each edge its canonical factorization is unique. Number m=pi(P)−1≥P/(2log P) eventually; there are ≤X integer even heights in [X,2X]. Hence at some such N the number e of actual edges with the selected residual obeys

    e ≥ c0 P/(2d log² P) ≥ c0 P^(1−beta)/(4 log² P).

Note K=log_P N is in [5/3,5/3+log_P 2] inside the original eligible band eventually. Averaging shows existence of an actual height, not a saturation sequence and not a positive-density lower bound on these edges.

### 3. Cycle packing at the same N

Build simple bipartite graph ((a=q*M_12),q') with n=d a q'. No two different ell give same edge. For a given N, all q' in the announced band and a≤N/(d q'). Potential vertex counts bounded by A≤2P^(5/3−beta−.82), B≤P^.8201. Thus AB≤2P^(5/3−beta+.0001). Unlike the general graph bound no dyadic split necessary here because q' band is narrow enough for strict exponent slack.

Remove cycles of length≤12 greedily until remaining graph has girth>12. If e_rem≤4max(A,B), done. Otherwise delete vertices of degree < e_rem/(2A) on left or < e_rem/(2B) on right until minimum degrees achieved: total edges deleted strictly <e_rem (using strict threshold and ≤A,≤B deletions). From a fixed surviving left root, six-step nonbacktracking paths are simple with pairwise distinct endpoints, or else their two paths create a cycle of length≤12. At every left/right step branching ≥e_rem/(4A), ≥e_rem/(4B), respectively since e_rem>4max(A,B). Hence

    (e_rem/(4A))^3(e_rem/(4B))^3 ≤ A,
    e_rem ≤ 4 sqrt(AB) A^(1/6).

This is O(P^gamma) with
    gamma≤(5/3+.0001)/2+(5/3−.82)/6
          = .97449444... < .9745 < 1−beta.
The small-edge case has smaller exponent, so e_rem≤e/2 eventually uniformly by the strict gap. Removed cycles edge-disjoint by construction, each uses ≤12 edges. Some of five possible lengths occurs at least e/120 times; each has d on every edge, so their ordered template is identical and trivially balanced. Product cancellation gives exact equality of alternating products of (N−ell) as well. Inserting e lower proves the stated count.

## First unsupported estimate / quantitative obstruction

The newly imposed condition d>P^(4·10^−22) excludes **fixed bounded integer residuals**, not templates with equal entries which all grow. The latter occur with genuine prime labels at multiplicity as high as P^(.999−o(1)), or P^(1−beta−o(1)) for arbitrary fixed beta in the allowed range. Thus an unconditional same-template power saving below .97795 is false even after the new lower residual cutoff and canonical top12 restriction. No comparison with the saturation necessary .0748 fraction: special edges here can have vanishing relative mass circa P^−beta/log P, and no assumption on b or joint deficits was used.

## Next action

Split equal-entry growing templates from genuine nontrivial residual transitions; seek **saturation-conditioned** upper on overall mass carried by equal-entry templates OR derive from joint distribution that a positive fraction of necessary cycles have different residuals on a common vertex before attacking arithmetic multiplicity. A fixed-template generic rarity bound cannot close the current lock. No effective P0 supplied; Lean/lake absent. Companion checker verifies rational margins/constants and finds an explicit finite toy balanced cycle with actual prime labels: P=1000003, N=10017257300, d=3, q=50021, q'=66749, neighbors q+2 and q'+2, labels [702113, 401987, 1481, 301619]. That toy uses zero instead of twelve canonical marks and only checks graph/label identity; it does NOT test the huge asymptotic exponent slabs.
