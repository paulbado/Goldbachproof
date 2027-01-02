# Mur II — the 660 Janossy capacities arise from the uniform singular harmonic cofactor measure

- **Author (lane):** ChatGPT arithmetic/combinatorics and transfer, PI Idriss Olivier Bado; independent of paid lanes.
- **Date:** 2026-12-31 UTC, 11:07–11:13 cycle.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Task ID:** issue #1 / PR #121 / arithmetic realization of the exact count-event upper bounds of 8b6e24c93e750a103aab13004b6c569dc5771ff7.
- **Status:** proved uniform combinatorial/harmonic limit; combined arithmetic corollary conditional ONLY on the arbitrary-subset switched sieve bound of 546c4e6 (which the independent sieve lane is auditing in this same cycle). Not a proof of the whole Mur II or Goldbach.
- **Assumptions:** ordinary Mertens prime harmonic theorem, in the form sum_(p≤x)1/p=log log x+B+O(1/log x) for x≥3; elementary harmonic series. For the arithmetic corollary, the exact subset cofactor upper sieve (ordinary maximal reduced-residue BV) and the common-row BV/BT factorial inequalities of 8b6e24c. No EH, Maynard, moving shifted prime PD law or assumption of independence of actual divisors.
- **Dependencies:** 8b6e24c and exact verifier c24e6668e3f37f3316b85169e20052a0ef091a15; finite Janossy inversion 6da5c0490af4a9b3e443635603d68a967e76445d. 546c4e6da441d5abd3f2254544c60acfcf23e1c7 (singular harmonic weight), 539a996 (marked cofactor debit; preceding one-mark formula), 919c5493060d11137aaa5b6a784070420e7f9a5d (elementary PD factorial identity).
- **Primary reading:** A. Bharadwaj and B. Rodgers, *Large prime factors of well-distributed sequences*, https://arxiv.org/html/2402.11884v4, Eq. (7), immediately after Remark 9, and §2 proof of Lemma 8. Eq. (7) is the full ordered factorial density of PD(1), with cutoff sum<=1. We scale by w and use the density, NOT the fixed-sequence convergence theorem as an assertion for varying-N primes. Their Remark 10 includes multiplicities; our harmonic insertion counts distinct prime values, with a uniform exact comparison directly proved below. Mertens' reciprocal prime estimate is classical; R. C. Vaughan, *Math 571, Chapter 1*, Theorem 19 p.108, proof pp.110–113, https://personal.science.psu.edu/rcv4/571s25/Class571-01.pdf; no estimate at primes in large residue classes is used in the harmonic lemma.

## Statement

Let P→∞, L=log P, U=1+log L, even N≤P^2. Put

    C2=prod_(p>2) (1-1/(p-1)^2),
    S(N)=2 C2 prod_(p>2,p|N) (p-1)/(p-2),
    μ_N(v)= (S(N)/v) 1_((v,N)=1) prod_(p>2,p|v) (p-1)/(p-2).

Fix finitely many pairwise disjoint half-open bins B_j of exponents in [ε,B] with ε>0 and B finite. Let M_j(v) count DISTINCT prime divisors p|v with log_P p in B_j. For a compact w range [α,β]⊂[0,B] and ANY interval J⊂[α,β], write the harmonic submeasure

    ν_(P,N)(J,n) = (1/L) sum_(log_P v∈J, M(v)=n) μ_N(v).

Let pd_w denote the Poisson–Dirichlet stick of total mass w (pd_0 empty), and p_n(w) its probability of counts n in the same bins. Then

    ν_(P,N)(J,n) = ∫_J p_n(w) dw
                  + O_(ε,B,bins)(U³/L + L P^(-ε)),                 (1)

uniformly in N, J and all count patterns (only finitely many possible). In particular for bounded continuous H(w)=2/(.5−w) on [α,β]⊂(0,.5),

    (1/L) sum_(log_P v∈J, M(v)=n) H(log_P v) μ_N(v)
        = ∫_J H(w) p_n(w) dw + O_(ε,B,bins,β)(U³/L+L P^(-ε)).     (2)

This proves the exact reference-side arithmetic Janossy limit for all 660 cells of 8b6e24c with NO distribution assumption about the actual labels ell. If the switched upper sieve holds for each arbitrary subset v, then each cell of actual selected rows has its required capacity (2), plus o(1). This is sufficient to apply the proof of 8b6e24c unconditionally modulo those standard sieve inputs.

## Proof or derivation

### 1. Uniform harmonic cumulative from a signed but absolutely convergent Euler product

Define a multiplicative squarefree-supported g_N with g_N(p)=-1 if p|N (including 2), g_N(p)=1/(p-2) if p>2 and p∤N. By expanding local factors, exactly for each integer v,

    1_((v,N)=1) prod_(p>2,p|v)(p-1)/(p-2) = sum_(d|v) g_N(d).

The exact local products give S(N) sum_d g_N(d)/d=1: p=2 yields the factor 1/2, good odd p the factor 1+1/[p(p-2)], bad odd p the factor 1-1/p, precisely cancelled by S(N).

We also have uniformly:

    ∑ |g_N(d)|/d ≪ U;
    ∑ |g_N(d)| log d/d ≪ U²;
    S(N) ≪ U.                                                   (3)

Indeed unmarked good factors contribute an absolute constant (including the logarithmic derivative) since ∑ log p/p² converges. Split bad factors at L². Mertens yields ∏_(p≤L²)(1+1/p)≪U, and ∑_(p≤L²) log p/p≪U (by partial summation from reciprocal Mertens or Chebyshev). Above L² use ∑_(p|N)log p≤log N≤2L, so ∑_(p|N,p>L²) log p/p≤2/L. The same splitting bounds S(N), as (p-1)/(p-2)=(1-1/p)^(-1)(1+O(p^-2)). Differentiating the convergent nonnegative product gives the second absolute moment bound in (3).

For every real Y≥1, insert the divisor expansion and the elementary harmonic sum H_floor(Y/d)=log(Y/d)+O(1), valid for d≤Y. Extend its log Y term to the full Euler sum, costing ≤∑_(d>Y)|g_N(d)| log d/d. Both this and the term containing log d are bounded by (3). Thus

    ∑_(v≤Y) μ_N(v) = log Y + O(U³),                              (4)

uniformly including Y=1. Endpoint jumps are O(U³) by taking left limits. This proof does not presume Y≥P^a; that distinction is needed whenever a marked divisor exhausts most of v.

### 2. Uniform harmonic insertion with moving tuple sums

Let p_1,...,p_k be DISTINCT primes coprime to N and ≥P^ε in the selected bins, d=∏ p_i, s=log_P d. Then exactly (dr,N)=1 iff (r,N)=1. For any r coprime N,

    1 ≤ μ_N(dr)/(μ_N(r)/d) ≤ ∏_(i≤k)(p_i-1)/(p_i-2)
                            =1+O_k(P^(-ε)).

This holds even if r contains any of the p_i: if already present, that local factor is not added again. Thus for arbitrary J with endpoints l,h in [0,B],

    (1/L) ∑_(log_P v∈J,d|v) μ_N(v)
     = (1/d) [ (h-max(l,s))_+ + O_(B,k)(U³/L+P^(-ε)) ].          (5)

If h<s the sum is empty. If h=s an endpoint term is allowed; it is uniformly absorbed by (4). Other endpoint conventions also differ only by the (4) error. No large prime powers are implicitly counted as separate prime values, and no squarefree restriction on r or v is needed.

For any tuple multiplicities k=(k_j)_j and k_total=∑k_j, F_k(M)=∏_j(M_j)_(k_j) counts the relevant ordered distinct prime tuples (ordering restricted to each bin). Sum (5) over these tuples. The reciprocal-prime measures on [ε,B] have bounded finite total mass and converge to dt/t with uniform cumulative error O_(ε,B)(1/L): this is exactly the cited Mertens formula with arguments between P^ε and P^B. Omitting primes p|N changes the cumulative by O(L P^(-ε)), since at most O(L) such primes exist. Removing tuple coincidences costs O_(ε,B,k)(P^(-ε)), by a union bound on pairs of equal coordinates and ∑_(p≥P^ε)1/p²≤P^(-ε)∑_(p≥P^ε,log_P p≤B)1/p. Disjoint bins cannot coincide. The function (h-max(l,∑t_i))_+ is bounded by B and is 1-Lipschitz in each variable, uniformly in l,h. Therefore telescoping product measures and one-dimensional Stieltjes integration by parts replace the reciprocal-prime sums by an integral with uniform O_(ε,B,k)(1/L+L P^(-ε)) error. Summing the errors in (5) costs only the bounded reciprocal product mass. We obtain

    (1/L) ∑_(log_P v∈J) μ_N(v) F_k(M(v))
     = ∫_J dw ∫_(box_k) 1_(∑t_i<w) ∏ dt_i/t_i
       + O_(ε,B,k)(U³/L + L P^(-ε)).                            (6)

The case k=0 is (4). By Eq. (7) of Bharadwaj–Rodgers (or the elementary stick recurrence in 919c549), the inner integral is E_pd_w F_k, exactly. Scaling PD(1) to mass w yields the cutoff ∑t_i<w and density ∏dt_i/t_i; equality boundary has zero measure. This uses no PD limit theorem on shifted primes.

### 3. Finite inversion on the reference measure, not on the upper actual measure

As ∑_j M_j ε≤log_P v≤β, all count vectors lie in a finite downward-closed set; the same is true for pd_w, w≤β. Thus an exact finite identity holds pointwise, obtained by expanding ∏_j z_j^(M_j) as ∑_k ∏ binom(M_j,k_j)(z_j−1)^k_j and comparing the coefficient of z^n:

    1_(M=n) = ∑_(k≥n) (-1)^(∑(k_j−n_j)) ∏_j binom(k_j,n_j)
                         F_k(M)/∏_j k_j!.

Apply this identity to each of the two reference measures in (6). The finitely many signed errors are uniformly o(1), proving (1) including the empty pattern. In the actual case ε=.05, β=.371666... so k_total≤7, even though the common-row P polynomial uses higher-order terms. There is no subtraction of separate arithmetic upper bounds: both sides of (6) are identities for the explicit reference measure μ_N. Applying Stieltjes integration by parts in w to (1) yields (2) since H is bounded and of bounded variation uniformly when β≤.5−κ with fixed κ>0. For the 15 bands of 8b6e24c, bounded variation or a fixed Riemann partition suffices. Moving K is allowed as long as W-band endpoints stay in the fixed compact region.

### 4. How it interfaces with the actual selected arithmetic count

Let ell be an odd prime ≤P, q<r distinct high primes >sqrt(P), q,r≤P and s=log_P(qr)∈[1.295,1.414]; selected means an I-pair occurs. For K≤1.68 (indeed K<1.795), no row has a third high prime because s+.5>K. Thus S_i labels are injectively indexed by (ell,v), v=(N−ell)/(qr), and all their low marks in count bins belong to v (q,r>.5). Deleted ell|N contribute O(L)/m and can be ignored. On each exact pattern and W-cell, take the subset of integers v having those counts and interval. The arbitrary-subset switched sieve bound reads

    # actual selected rows in subset / m
        ≤ (1/L) ∑_(v in subset) 2/(.5−log_P v) μ_N(v) + o(1).

Its proof must retain arbitrary-subset validity and uniform weighted BV errors; this is the sieve lane's separate audit. Equation (2) now replaces exactly that nonnegative reference sum by the Janossy capacity. This applies simultaneously to the finitely many cells, with o(1) uniform. The slight discrepancy W=K−s+log_P(1−ell/N) is o(1) uniformly and changes only a vanishing boundary strip by (2). Therefore no genuine arithmetic shape hypothesis is needed beyond that audited arbitrary-subset bound.

There is also an elementary **explicit near-endpoint extension** of the current rational certificate. Its P(N) has no W coefficient and positivity correction η independent of K on an interval: all ten bin lower endpoints are multiples of 1/500, and their total at a common row is ≤K. The 34055 feasible common patterns at K0=5/3 are unchanged for K<834/500=1.668. Hence the same global upper E P, same positivity correction η, and same deficit d(n)=(1−P(n)−η)_+∈[0,1] apply throughout. Set a=379/1500, b=223/600 and δ=K−K0≥0. Translating the selected W band to [a+δ,b+δ] loses only the tail at [b,b+δ] for the weighted reference loss, since d≥0. Its upper bound increases by at most

    ∫_b^(b+δ) H(w) dw ≤ 2δ/(.5−b−δ).

At δ=1/15000 this is 2/1924 < .00104, smaller than the certified .00112 gap. Thus the same polynomial gives the finite-margin bound

    limsup uniform_(5/3≤K≤5/3+1/15000) Pr(S)
          ≤ .86021 + 2/1924 < 1000/1161.                         (7)

All assumptions of the sieve bound retain positive fixed margins. This excludes the fixed critical mass on a nonzero height strip, not merely a limiting exact K0. The companion tests the count inversion and arithmetic margins exactly (see separate commit).

## First unsupported estimate / gaps

The harmonic transfer is fully proved, independent of any arithmetic label distribution. At the time of writing, the independent sieve lane is auditing the prerequisite arbitrary-subset *actual* switch. If it passes, the precise 8b6e24c cap hypothesis is supplied and the critical mass is excluded in actual arithmetic. This remains a localized count bound, not a uniform high-log deficit theorem: one still needs the dictionary from the actual global Mur II objective to this I-strip, including nonuniform W marginals, other high-product bands and K away from 5/3 (and effectivity). It says nothing about general Omega saturation or Goldbach. No Lean or lake executable found.

## Quantitative gain (or quantified obstruction)

The previously hypothetical 660 simultaneous reference capacities are now identified with one explicit arithmetic harmonic limit, including all positive and negative inversion terms evaluated on the same reference measure. No additional analytic distribution theorem is required for this reference-side step. Formula (7) provides a positive width 1/15000 for the original exclusion basis (subject only to the audited switch); it uses a conservative bound d≤1 and may be sharpened by recomputing the tail expectation.

## Next action

Combine with independent switched subset sieve audit; then test the true weighted I-band mass and global cost interface rather than interpreting exclusion of the fixed critical profile as closure. Improve constants in the tail extension and enlarge K range with fresh row pattern enumeration. No paid calls, reruns, workflow or main changes.
