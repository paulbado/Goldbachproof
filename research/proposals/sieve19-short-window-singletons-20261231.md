# Mur II — genuine high-singleton means on every short height window

- Author/lane: ChatGPT sieve/distribution, PI Idriss Olivier Bado; 31 Dec 2026 19 UTC, independent of paid engine.
- Source commits: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; #121 185e49e42e934fd1b166250ec820a0c9cc2f3062; sprint d4b623b7c8edbeaacf474c533542b0cccb97ab25. Read issue #1: latest Claude audit #170/#171 confirms previous checks with inherited F source/cap caveats, no cost change. Continuing #121 actual unique singleton sectors, not generic cycle rarity.
- Status: unconditional uniform local arithmetic means from published prime-count theorem; conditional saturation-fraction consequences inherit the F / switched cofactor assumptions of 58821bd and 185e49e. No pointwise cap, no effective threshold, no closure of Mur II, Ω or Goldbach.
- Primary source: Guth–Maynard, *New large value estimates for Dirichlet polynomials*, Ann. Math. 203 (2026), pp. 623–675, [primary full text](https://arxiv.org/html/2405.20552v2), Cor. 1.4 and §13.2. For any fixed eps>0, any fixed integer y in [X^(2/15+eps), X^.99], except O(X exp(-c(log X)^.25)) integer x in [X,2X], π(x+y)-π(x)=y/log x+O_eps(y exp(-c(log X)^.25)). This is ordinary prime counting, no AP-family or individual-height interpretation. Verified primary statement and explicit-formula argument. PNT, Mertens, summation by parts. Label reversal inherited from omega-short-window-saturation (16 UTC); rederived below. F bound remains independently unresolved where noted in latest Claude audits.

## Statement

Odd primes P→∞; L=log P; actual odd prime labels ell≤P, m=π(P)−1; even heights P^(5/3)≤N≤P^1.68. For n=N−ell define two indicator fields:
- a_M(n)=1 iff n=q r d for q,r prime, P^.932<q≤P, P^.38035<r≤sqrt P. The tuple is unique in this range and q is the exact singleton high prime; d<r.
- a_S(n)=1 iff n=q M with q>P^.96 prime ≤P and M sqrt(P)-smooth. This is exactly the true singleton-high sector q>P^.96.

Put X_M(N)=m^-1 sum_ell a_M(N−ell) and X_S(N)=m^-1 sum_ell a_S(N−ell). For every fixed rho>2/15, uniformly over integer height intervals I inside the allowed range of length |I|≥P^rho, E=I intersect 2Z,

    (1/|E|) sum_E X_M(N) = c_M + O(log L/L),
    c_M = log(1/.932) log(.5/.38035) = .019261686...
    (1/|E|) sum_E X_S(N) = (1/|E|) sum_{N∈E} C_S(K(N)) + O(log L/L),
    C_S(K) = integral_.96^1 [1−log(2(K−t))]/t dt,
    K(N)=log_P N.

In particular C_S(K)≤C_S(5/3)<.0279. This upgrades the previous marked-cohort averaging scale H≫P^1.5/log² P by a polynomial factor. The new exact singleton (smooth denominator) mean is a stronger saturation test.

Conditional on inherited six-deficit cap and switched cofactor inputs, narrow-b saturation Es≥K−.5−o(1), b≤.31+o(1) forces X_M>.0616 (185e49e), X_S>.3183 (58821bd §4) in the strict liminf sense. For any δ(P)→0, define B_P to be heights satisfying Es≥K−.5−δ(P) and b≤.31+δ(P). Every sufficiently large P has these bounds up to o(1) uniformly on B_P (otherwise extract a contradicting sequence); inherited compact-limiting argument also gives K<1.6687+o(1). Thus in EVERY such window

    |B_P∩E|/|E| ≤ min(c_M/.0616, .0279/.3183)+o(1) < .088+o(1).

The Markov comparison concerns actual rows in one fixed P slice. It does not bound simultaneous exceptional P or the unrestricted branch b>.31; it is not a pointwise conclusion.

## Proof

### 1. Compress the field into one prime and an integer denominator

For either T=.932 or .96, and Y in [P^(5/3)−2P, P^1.68+P], consider odd n∈(Y,Y+P]. The q>P^T prime factor is unique since 2T>1.68. Write n=Mq, M odd, q≤P. Here M≤(Y+P)/P^T=P^(1.68−T+o(1))<P^.749. For T=.932, M can have at most one prime factor r>P^.38035 since 2*.38035=.7607>.749. The criterion for a_M is exactly that this r exists in the indicated band; d=M/r≤P^.369<r and all other primes cannot be high. For T=.96 the criterion for a_S is simply M sqrt(P)-smooth (M<P and q not repeated). This identifies the fields with two subsets A of odd integer denominators. In the following estimate any subset A is allowed because the errors are estimated over all integer denominators, not relying on a distribution assumption for A:

    sum_{Y<n≤Y+P, odd} a(n)
      = P sum_{Y/P<M≤Y/P^T, M∈A} 1/[M log(Y/M)] + O(P/L²).       (1)

Here a(n)=1 iff n=Mq satisfying q and A for T in question. There is no multiplicity. The proof estimates the q counts for intervals (Y/M,(Y+P)/M] subject to q∈(P^T,P]. The two boundary regions in M have total length ≤1+P^(1−T); each M can contribute at most P/M+1≪P^(1/3+o(1)), including the reference. Thus discarding the boundary mismatch costs O(P^(.402))=o(P/L²). It suffices to use untruncated q intervals for the denominator range in (1).

### 2. Uniform denominator-thickening lemma from ordinary GM

Take eta=L^-2, multiplicative bins [U,(1+eta)U) of denominators, starting at Y/P; there are O(L³) bins. Let Q=Y/U, h0=P/U. For M in bin, x_M=Y/M∼Q, h_M=P/M∈[h0/(1+eta),h0]. Uniformly h0≥P^(.252−o(1)), h0≤P^(1/3+o(1)), and P^T/2≤Q≤P(1+o(1)). For sufficiently large P, h_+=ceil((1+2eta)h0), h_-=floor((1−3eta)h0) satisfy the hypotheses of GM Cor1.4 with e.g. eps=.05 throughout a fixed number of dyadic Q-ranges covering [Q/2,2Q]. Apply the exceptional-count assertion separately to the two fixed lengths h_± per bin. Their bad start sets have O(Q exp(-c L^.25)) combined cardinality; no common exception over all lengths is needed.

If there exist a good upper-comparison integer start y_-∈[x_M−eta h0,x_M] for h_+, and a good lower-comparison start y_+∈[x_M,x_M+eta h0] for h_-, then (x_M,x_M+h_M] is sandwiched between the latter good interval and the former. These inclusions follow from h_M≥(1−eta)h0, and the chosen 2eta and 3eta slack dominates integer rounding. Hence prime count = h_M/log x_M (1+O(eta)+O(L exp(-c L^.25))) since log(y_±/x_M)=O(P/Y). The constants are uniform.

If one side has no good start, at least eta h0−1 consecutive integer starts are bad. A given integer start belongs to O(1+eta h0 U²/Y) denominator neighborhoods by spacing |x_M−x_(M+1)|≥cY/U². Consequently the number of bad M in the bin is at most

    O(Q exp(-c L^.25) (1/(eta h0)+U²/Y))
     = O(exp(-c L^.25)(Y/(eta P)+U))
     = O(eta^-1 U exp(-cL^.25)),

using U≥Y/P. Their total count and reference cost ≤O(P/U+1) each; total O(eta^-1 P exp(-cL^.25)) per bin, hence o(P/L²) even summed over O(L³) bins. The good relative O(eta) error is O(P eta) because the sum of 1/(M log(Y/M)) over all M in range is O(1). These prove (1). This use of denominator spacing is crucial: using the exceptional set naively at sparsely sampled x_M would not justify uniformity.

### 3. Evaluate the harmonic denominator sums

For marked A, write M=rd with odd d; r unique. With range a=.38035 to .5, partial summation/monotone integral comparison for f(d)=1/[d log(Y/(rd))] gives

    sum_{Y/(Pr)<d≤Y/(P^T r), d odd} f(d)
     = .5 integral_{Y/(Pr)}^{Y/(P^T r)} f(v)dv + O(1/(d_min L))
     = .5 log(1/T)+O(1/(d_min L)).

Indeed d_min≥P^(1/6−o(1)); f decreases since log(Y/(rd))>TL≫1. Summing with 1/r and applying Mertens gives 2/P times the field count = c_M+O(1/L), uniformly in Y.

For smooth A, for x in [Y/P,Y/P^.96] we have P^(.666−o(1))≤x≤P^(.72+o(1)), and any odd M≤x has at most one prime factor r>sqrt P. Thus the smooth cumulative count is exactly odd integer count minus sum_{sqrt P<r≤x prime} number of odd d≤x/r. By PNT and Mertens uniformly,

    S(x) = x/2 (1−sum_r 1/r)+O(1+π(x))
         = x/2 (1−log(2 log_P x))+O(x/L).

To integrate w(x)=1/[x log(Y/x)] against dS(x), the O(x/L) remainder costs O(1/L) by partial summation: boundary w(x)x/L=O(L^-2), and ∫ x|w'(x)|/L dx ≪∫ dx/(x L²)=O(1/L). Differentiating principal term gives .5[1−log(2log_P x)−1/log x]; the final 1/log x costs O(1/L) upon integration. Substitute x=Y/P^t to obtain

    2/P sum_{Y<n≤Y+P, odd} a_S(n)
          = integral_.96^1 [1−log(2(log_P Y−t))]/t dt + O(1/L).

No Dickman theorem needed (exponent ratio lies strictly between 1 and 2). Positivity and uniqueness make these true row-cohort means, not overcounting of divisors.

### 4. Label reversal transfers field means to every much shorter height window

Choose a fixed rho_0 with 2/15<rho_0<min(rho,.9). Partition any I of requested length into integer subintervals [X,X+Y_h) of lengths H≤Y_h≤2H, H=ceil(P^rho_0), which is possible for large P. It suffices to prove the mean on each subinterval. Exact reversal for bounded a supported on odd n is

    sum_{N in block, even} sum_{ell<=P odd prime} a(N−ell)
      = sum_{n odd∈[X−P,X+Y_h)} a(n) #{ell<=P odd prime:X−n≤ell<X+Y_h−n}.

Restrict to starts x=X−n−1 between ceil(P/L³) and P−Y_h−1; excluded n number O(Y_h+P/L³+1), and each label count ≤Y_h+1. After dividing by m*#even block (∼P Y_h/(2L)) this costs O(Y_h L/P+L^-2). For retained n, prime count equals π(x+Y_h)−π(x) (prime 2 absent). Integer x injective in n. With Y_h in the valid range of GM Cor1.4 on dyadic start intervals of bases ≥P/(2L³), exceptional starts total O(P exp(−c L^.25)). Trivial Y_h+1 bounds their normalized cost by O(L exp(−cL^.25)). Good counts equal (Y_h/L)(1+O(log L/L)+O(L exp(−cL^.25))). Since a≤1 and #even=Y_h/2+O(1), mL/P=1+O(1/L) by strong PNT, replacing these counts and restoring omitted n yields

    mean_{even block} X_a(N) = (2/P) sum_{X−P≤n<X, odd} a(n) + O(log L/L).

Exact inclusivity differs from (1) by ≤2 endpoints. Apply §3 with Y=X−P; uniformly K(N)−log_P(X−P)=o(1/L) on block and derivative of C_S bounded. Weighted gluing across blocks gives the asserted uniform means, even for very long I. No a priori prime label distribution at individual N was used.

### 5. Saturation fraction and exact constants

The inherited lower smooth cohort bound uses T=.96, z=.92, Δ<.001333; evaluate 12/(6−K0) log[(6−K0−3T)/(T(3−K0))]−.001333/(T−z) >.3183 (K0=5/3). Smooth reference decreases in K pointwise. At K0 the integrand is increasing in t on [.96,1], because t/(K0−t)>1 and 1−log(2(K0−t))<1. Upper Riemann sum of 80 equal pieces, with rational atanh lower log bounds, gives C_S(K0)<.0279. Companion certificate verifies .0279/.3183<.088, and marked ratio <.313. Numerical finite prime-factor checks compare denominator compression, direct labels and exact reversal for P=503,1009,2003,10007,50021 and H=ceil(P^.2); all passed. Rational lower 0.31836645133900526, smooth reference upper 0.027877027241918387 (ratio to .3183 is .08758098410907442), marked reference upper .01926168602472158. Finite checks do not establish asymptotic prime theorems.

## First remaining lock / literature coverage

The new local mean uses only ordinary GM almost-all counts with thickening and bounded-field reversal: no short AP extension, no reflected Hughes theorem, no high-pair F in the field calculation. The pointwise shifted-prime upper bound remains missing. A rare isolated height may satisfy all necessary singleton bounds, and uniform windows do not imply its absence. Also all saturation conclusions retain conditional F and cofactor caps, not certified by model agreement; b>.31 branch untouched. Future pointwise sieve would need residue-uniform field discrepancy at level beyond the short q interval (h_q=P/M∼P^.25-.33); ordinary GM/BV on q alone cannot supply the necessary level. Existing general cycle obstruction 13b1601 and monochromatic saturation 8ea059b not bypassed. Lean/lake absent; no main change, no paid calls/rerun.
