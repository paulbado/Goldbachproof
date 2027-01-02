# Local first-moment high-factor law across full Wall II band
- **Date:** 2027-01-02 UTC. **Authors/lane:** ChatGPT analytic_next and coordinator.
- **Source:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; a09d78da9426a62b25f0212d32ae35d73a8247c4 §2 terminal sieve; bf78d05a51cc1a0104c22cb758356b5ed4adbff2 signed Ramanujan transfer. Separate from HT3 and joint pair proof e7130832a1235c7ae26d72316934cd8c2d46cc5e.
- **Status:** classical paper proof, unconditional modulo standard PNT/SW/Vaughan and finite Selberg upper sieve as reconstructed in source. No new distribution conjecture, no H++, HT3 or BV needed. Novelty limited to explicit local uniform quantifier/full K-band extension; first-moment heuristic not new. Not pointwise or formal analytic Lean theorem.
- **First lock:** remove individual exceptions. Local law cannot yield Goldbach on its own.

## Statement
For each fixed 0<epsilon≤1/3, eta>0, A>0, all sufficiently large prime P, and every prescribed consecutive integer block I of length B≥P contained in [P^(5/3),P^(2−epsilon)], all but O_{epsilon,eta,A}(B/log^A P) even N in I satisfy
 |Σ_large(N)/P − 1/2|≤eta,
where Σ_large(N)=Σ_{ell odd prime≤P} Σ_{sqrt P<q≤P, q prime, q|N−ell} log q.
Uniform location of I, arbitrary fixed log-power A, constants and threshold depend on epsilon,eta,A. Not zero exceptions.

## 1. Terminal strip uniform in all heights
Fix 0<xi≤epsilon/8 and z=P^(epsilon/8). For q>P^(1−xi) use v=(N−ell)/q between (N−P)/P and N/P^(1−xi). Remove ell≤z or ell|N, at most O(z+log P) labels and at most 3 factors each. Remaining gcd(v,N)=1. Fix v: q and N−vq prime, both >z; q interval length P/v. For odd primes p≤z two forbidden roots except primes |vN (one root; no identically zero form). Finite Selberg upper bound as in source a09d78da §2 at this z:
 #q ≪_epsilon (P/(v log² P))(N/φ(N))(v/φ(v)) + O(z² (1+log P)^10).
Log z=(epsilon/8)log P, constants depend only on epsilon. Summed rounding error O(P^(K−1+xi+epsilon/4)(1+log P)^10)=O(P^(1−5epsilon/8)polylog)=o(P/log P). New explicit band check. q>z since xi≤epsilon/8≤1/24.
With U=(N−P)/P−1 ≥P^(2/3)/2, V=N/P^(1−xi), log(V/U)=xi log P+o(1). Expand v/φ(v)=Σ_{d|v} μ²(d)/φ(d). For d≤sqrt U, coprime harmonic sum on U/d<n≤V/d is (φ(N)/N)log(V/U)+O(2^ω(N)d/U), by inclusion-exclusion and Abel summation. Sum with coefficient μ²(d)/(d φ(d)); for d>sqrt U unrestricted harmonic bound O(log P) times convergent tail O(U^(-1/2+o(1))). Since 2^ω(N)=P^o(1), N/φ(N)=P^o(1),
 (N/φ(N)) Σ_{U<v≤V,(v,N)=1} 1/φ(v) ≪ xi log P + o(1)
uniformly. Hence for every N terminal normalized incidence and logarithmic mass ≪_epsilon xi+o(1). No compact-endpoint H++ assumption.

## 2. Truncated weighted first moment, every P-block
Let F(n)=Σ_{q prime, sqrt P<q≤P^(1−xi)} (log q/log P)1_{q|n} on I−[1,P], zero elsewhere. Since distinct factors' product divides n and n<P², F≤2 (or use 3); support length B+P. For any fixed C and d≤(log P)^C, b mod d, q coprime d for large P. Exact CRT floor count of ell∈[1,P], ell=b mod d with q|N−ell equals P/(dq)+O(1). Thus
 Σ_{ell∈[1,P],ell=b mod d} F(N−ell)=P h_P/d+O(P^(1−xi)),
 h_P=Σ_{sqrt P<q≤P^(1−xi)} log q/(q log P)=1/2−xi+o(1).
Uniform N,b,d, no prime-label cancellation.
Put Q0=floor(log^C P), nu(ell)=1_[1,P]Σ_{d≤Q0} μ(d)c_d(ell)/φ(d). Using Σ_b c_d(b)=0 for d>1 and Σ_b|c_d(b)|≤dφ(d), get (nu*F)(N)=P h_P+O(Q0² P^(1−xi)) pointwise. Sup Fourier difference |Λ_[1,P]^hat−nu^hat|≪P/sqrt(Q0) by SW major arcs with Q1=log^D P (D sufficiently larger than C) and Vaughan minor arcs, as reconstructed in bf78d05. Plancherel gives
 Σ_{N∈I}|(Λ−nu)*F(N)/P|² ≪ (B+P)/Q0 ≤ 2B/Q0 times absolute constants.
For fixed tolerance η/4 Chebyshev and C>A gives exceptions O(B/log^A P). Prime powers total O(sqrt P log²P), PNT implies difference between weighted Λ and log P times odd prime labels o(P) uniformly since F≤2. Truncated Σ_large/P differs from .5−xi by at most η/4 outside those exceptions. Choose ξ≤η/4 small enough (depending on epsilon,eta) to bound terminal contribution ≤η/4 after P large. Combining gives |Σ_large/P−.5|≤η.

## Scope
For η=.01, high mass ≤.51P at locally typical endpoints, far below K−.5≥7/6, but a bad family may lie in the exceptional subset even when latter has small log density in every B≥P block. This result alone does not prove uniform Omega or close Mur II. Independent of stronger full local joint pair law (studies exact multiple-factor rows rather than first moment). No external paid API, reruns or main edits.
