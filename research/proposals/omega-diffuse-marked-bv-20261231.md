# Ω: diffuse P-smooth CRT pseudorows with joint marked near-BV law

- Author/lane: ChatGPT harmonic/polymath for PI Idriss Olivier Bado, 31 Dec 2026, 23 UTC.
- Source commits: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2, sprint 45b4d5b9b5776c5203d4f99dffae6b6014c9e7bb, #121 213d699ac86c5d27222338a506e52fd47d2a62cf. Read research/proposals/omega-arithmetic-pseudorows-20261231.md, research/audits/chatgpt-2026-12-31-omega-level-gap.md, research/omega-maximal-two-parameter-20261231.md and latest coverage. Prior arithmetic pseudorows force a collapsing anchor band above sqrt(P) and refute only R911. Here the anchors are diffuse, every shifted row is P-smooth, and the FULL weighted Ω inequality fails in the relaxation.
- Task: issue #1 / Ω / sufficiency of low CRT data plus genuine shifted-factorization geometry.
- Status: proved counter-obstruction to a specified artificial integer-row interface, NOT a counterexample for true primes; not closure of Ω, Mur II or Goldbach. Does not enforce all known/proposed high-prime and pair sieve caps.
- Inputs: Montgomery–Vaughan, The large sieve, Mathematika 20 (1973), 119–134, DOI 10.1112/S0025579300004708, primary https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf, Thm1 (1.4), §2 Lemma1 and (2.3) (read), exact circular spacing and arbitrary coefficient vectors, duality. Classical PNT/prime Mertens, CRT, elementary Bonferroni, Hoeffding. No moving-target Hughes, MRSTT, D/F/H++ input. No paid API, rerun, main/workflow edits.

## Statement

Fix 0<eps<=1/3. P→infty primes, L=log P, T=log L, Δ=T³, z=exp(T^(3/2)), D=floor(P^.5 exp(−Δ)), m=pi(P)−1. Uniformly for K0∈[5/3,2−eps], put X=P^K0 and

    a0=K0−1+(2−K0)/25, b0=K0/2−(2−K0)/25,
    Q={q prime:P^a0<q<=P^b0}, H(t)=sum_(q∈Q,q<=P^t)1/q, H=H(b0).

Here a0>=.68, b0<K0/2, b0−a0=21(2−K0)/50>=21eps/50 and H=log(b0/a0)+o(1) is bounded below in terms of eps. For every even N∈[X,2X] outside relative fraction O_eps(exp(−Δ/3)), there are m distinct actual integer labels A⊆[3,P] and a designated q_ell∈Q on each ell∈A such that:

(i) all ell odd, coprime to N, with no prime factor <z, and q_ell|(N−ell). Every shifted integer N−ell is P-smooth. All but o(m) of ell may be required composite.

(ii) Joint marked near-BV, with the same A and designation for every fixed B:

    sum_(d<=D) max_((r,d)=1) sup_(0<=x<=P,a0<=t<=b0)
       |#{ell∈A:ell<=x,ell≡r mod d,q_ell<=P^t}
          − (m/phi(d))(x/P)H(t)/H| <<_(eps,B) P/log^B P.           (A)

Taking full prefixes gives ordinary near-BV and all strict factorial tests below exponent .5. The designated mark has diffuse limiting log-exponent density 1/[t log(b0/a0)] on [a0,b0], jointly equidistributed with low reduced residues and label prefixes at the stipulated level.

(iii) With K(N)=log_P N, the actual integer-row incidence, including ALL high distinct prime divisors, is

    R_A(P,N)=sum_(sqrt(P)<q<=P prime) log q # {ell∈A:q|(N−ell)}
            =(K(N)−.5+o_eps(1))P.                                (B)

Thus these artificial rows fail the full desired Ω bound R_A<=(K−.5−eta)P for every fixed eta>0. The designated mark alone contributes [(b0−a0)/log(b0/a0)+o(1)]P, >.747 P asymptotically at K0=5/3 (band [.68,.82]); compare sufficient target .4086P through theta=.9076. The unmarked high factors are not controlled by the designated mark law. No assertion about failures for actual primes.

## Proof

### 1. Two-parameter maximal LS over heights

Let Z={ell∈[3,P]:no prime p<z divides ell}. Fix reduced r mod d<=D and let V={ell∈Z:ell≡r mod d}, sorted. Sort Q too. For any subsets U⊆Q,W⊆V define exact centered count

    E(U,W;N)=sum_(q∈U,ell∈W)(1_(q|(N−ell))−1/q)
       =sum_(q∈U,h=1..q−1) q^−1 e(hN/q) sum_(ell∈W)e(−h ell/q).

M=X/2+O(1) even heights are N=2n with consecutive n. Frequencies 2h/q are reduced and distinct mod 1, separated by >=P^(−2b0). Dual MV gives mean_N |E|² <=(1+P^(2b0)/M) times sum_(q,h)q^−2 |F_W(−h/q)|². Prefactor O(1) uniformly since K0−2b0>=2eps/25. Split q into O(L) dyadic shells (Y,2Y] with Y>=P^a0/2. Forward MV on h/q in a shell gives weighted energy <=(P/Y²+4)|W|<=5|W| eventually (a0>=.68). Thus total O(L |W|).

For simultaneous prefixes, pad each sorted list to a binary tree; each prefix decomposes into O(L) disjoint blocks. Cauchy on O(L²) rectangles bounds max squared by O(L²) times sum of all tree rectangles' squared errors. For any fixed pair of tree levels sum the dual bounds first over disjoint q blocks, then use forward bound separately on each label block, whose total |W|=|V|. This gives O(L|V|) per level pair. O(L²) level pairs yield

    mean_N sup_(x,t) |E(Q_t,V_x;N)|² << L^5 |V|.

Cauchy over N and reduced residues, then sum d, gives

    mean_N sum_(d<=D) max_r sup_(x,t)|E(Q_t,V_x;N)|
      << D sqrt(P L^5) <= P exp(−Δ)L^(5/2).

Markov at P exp(−Δ/2) removes O(exp(−Δ/3)) relative heights. For all remaining N the summed error beats P/log^B P for every fixed B simultaneously. This is the new averaging step licensing diffuse fixed-exponent anchors while retaining near-BV.

### 2. Sieve baseline and removal of common factors

For squarefree j composed of primes <z not dividing d, CRT count in reduced r and ell<=x divisible by j is x/(dj)+O(1). Adjacent even/odd Bonferroni orders 2floor(T²), 2floor(T²)+1: harmonic omitted tail <=sum_(i>=2floor(T²)) S^i/i!, S=sum_(p<z)1/p=O(log T), beats all log powers (exp(−cT²log T)). Rounding terms <=(1+z)^(2floor(T²)+1)=P^o(1). Thus

    |V_x|= (x/d)V(z)G_d(z)+O_B(P/(d L^B)+P^o(1)),
    V(z)=prod_(p<z)(1−1/p) ≍ 1/log z,
    G_d(z)=prod_(p<z,p|d)(1−1/p)^−1.

Sum of these maximal errors over d<=D beats every P/log^B P after increasing B. Weighted Mertens sum log p/p=log y+O(1) follows from log(floor(y)!)=sum_(n<=y)Λ(n)floor(y/n), Chebyshev and convergence of higher-power reciprocal sum; partial summation yields reciprocal Mertens with O(1/log y) error and product ≍1/log y. PNT gives mL/P→1. No BV theorem for actual prime rows used.

Anchor multiplicity b_t(ell)=#{q∈Q_t:q|(N−ell)}<=2, because three q>P^.68 have product >2X. Remove gcd(ell,N)>1: only p>=z dividing N affect Z. For fixed d,r and any prefixes removed marked mass <=2 sum_(p|N,p>=z,p∤d)(P/(dp)+1), regardless of coincidences with anchors. Sum d gives O(P L²/z+D L), again smaller than any P/log^B P. (Do not multiply a global deletion count by D.)

Define B_(d,r,x,t)=sum_(ell∈Z,ell<=x,ell≡r(d),(ell,N)=1)b_t(ell). By preceding two sections its summed maximal error from (x/d)V(z)G_d(z)H(t) beats every P/log^B P. In particular U=B_(1,0,P,b0)=(1+o(1))P V(z)H, with error smaller than all log powers, and U/m≫_eps L/log z →∞. At least U/2 distinct labels available.

### 3. Joint independent rounding, including the boundary small-prime log budget

For every admissible ell choose independently one of {unselected}∪{q∈Q:q|(N−ell)}. Each mark individually has probability p0=m/U, so total selection probability <=2p0<1 eventually. Query expectation p0 B_(d,r,x,t) has the claimed main term by normalization and identity G_d(z)/d=(1/phi(d))prod_(p|d,p>=z)(1−1/p). Last product differs from 1 by O(L/z), and sum_(d<=D)1/phi(d)=O(L²). All expectation discrepancy sums beat P/log^B P.

For any query the indicators are independent across ell (not across queries), at most P/d+1 candidates. Hoeffding, by centered Bernoulli log-mgf second derivative <=1/4, gives failure probability <=2exp(−18L) at deviation 3sqrt((P/d+1)L). Fewer than P³ queries suffice (D² residues times all integer label and prime mark cutoff choices). Thus with probability 1−o(1) all thresholds hold. Summing d costs O(sqrt(P D L)+D sqrt L).

Extra **small-boundary** mass of selected labels, S_boundary=sum_(ell selected)sum_(D<p<=sqrt(P),p|N−ell)log p, has expectation

    E S_boundary <=2p0 sum_(D<p<=sqrt(P))log p(P/p+1)
       <<_eps (log z/L)[P(Δ+O(1))+sqrt(P)L] = o_eps(P).

This follows from weighted Mertens, not from (A). With c_P=sqrt((1+Δ)log z/L)→0, Markov bounds S_boundary by O_eps(P c_P) with probability 1−O_eps(c_P). Also expected number of selected actual primes <=2p0 m=o(m), hence with probability 1−o(1) this number is o(m). All these events coexist. Number selected differs from m by <=3sqrt((P+1)L), the full query. Delete excess or add unused admissible labels (choose any allowed mark) to reach exactly m. Each query changes by at most this correction, summed cost O(D sqrt(P L))=O_B(P/L^B). Each changed label adds at most log(2X) to small mass, total o(P); only o(m) primes added. This produces one sample satisfying (A), S_boundary=o(P), and compositeness assertion. D and Δ are chosen to absorb exact-cardinality rounding; no log-power loss hidden at the .5 endpoint.

### 4. Full Ω obstruction, exact multiplicity accounting

Each n=N−ell=q_ell v with v<=2P^(K0−a0)=2P^(1−(2−K0)/25)<P uniformly eventually. q_ell<=P^b0<P. Thus every factor of n <=P; no factor beyond the range of Ω.

Small-prime log mass WITH multiplicity: for p^j<=D,p∤N, (A) full prefixes gives count m/phi(p^j), aggregate weighted errors o(P) since log p<=L and each prime power uses one modulus. If p|N no such ell is allowed. Weighted Mertens and convergence of sum_(p,j>=2)log p/phi(p^j) show sum_(p^j<=D,p∤N)log p/phi(p^j)=log D+o(L) uniformly: removed p<=L² cost O(log L), p>L² cost <=log N/(L²−1) for first powers and O(1) for others. This contributes (.5+o(1))P. For p<=sqrt P,j>=2,p^j>D, the integer interval bound P/p^j+1 gives upper tail
    P sum_(p,j>=2,p^j>D)log p/p^j + O(sqrt(P)log(2X))=o(P)
by convergence. Missing first-power band D<p<=sqrt P is o(P) from section 3. Thus all small multiplicity log mass=(.5+o_eps(1))P.

Repeated HIGH q>sqrt P have their excess log multiplicities bounded, even over ALL integer labels, by sum_(q>sqrt P,j>=2,q^j<=2X)log q(P/q^j+1)<=P o(1)+O(sqrt(2X)log(2X))=o_eps(P). Finally sum_(ell∈A)log(N−ell)=m log N+O(mP/N)=(K(N)+o_eps(1))P. No factors >P: subtract small and repeated high mass to obtain (B). This is an exact actual shifted factorization identity. Integrating the d=1,x=P marked CDF in (A) gives the designated weight (b0−a0)/log(b0/a0)+o(1) normalized by P.

## Verification / first unsupported estimate

Primary MV (1.4) and §2 duality checked, not a fixed-shift or pointwise max-residue claim. Q_max²<X by fixed margin depending only on eps; two-prefix maximal step derived. Previous pseudorows needed q just over sqrt(P) for CRT rounding uniformly in N. Averaging here allows a0>K0−1, the decisive deterministic P-smooth cofactor property. Exact rational alternating-series bound at K0=5/3 gives designated weight >.74781714 asymptotically. Companion finite script uses weak parity-only roughness and clipped probabilities (NOT analytical conditions); 393 exact two-prefix rectangle tests passed. At P=1,000,000, N=10,100,000,006, m=78,497, actual smooth support 84,838, possible marks 93,465, finite clipped sampler produced normalized full high=1.33894845, small multiplicities=.46927922, repeated high=.00000974, total=1.80823740, finite leading Ω threshold 1.16538690. Every selected factorization verified via its genuine q anchor and exact smallest-prime-factor sieve. Smaller finite P can lack sufficient support. All asymptotic inequalities are separate from these diagnostics. Lean/lake unavailable.

First remaining lock: genuinely prime-specific deterministic high incidence estimate or further proved joint constraint ruling out these P-smooth arrangements for true primes. Designated mark law does NOT control all unmarked prime-factor marginals or joint envelopes; no assertion that these artificial rows meet all project high sieve caps or full Mur II deficits. This is a strictly stronger arithmetic obstruction to the sufficiency of the specified near-BV+roughness+CRT+cofactor+marked-prefix interface, not a real prime counterexample. No claim of Ω, Mur II or Goldbach closure.


## Explicit separation from the narrow Mur II saturation cone (addendum)

Because v<P, each row has at most one distinct high factor besides its designated q (two further factors >sqrt(P) would have product >P). At K0=5/3, such an unmarked factor has exponent <=K(N)−.68<=5/3−.68+o(1). If B2 denotes the fraction of rows with two distinct high factors, the exact high budget and marked average give

    (5/3−.5) − .14/log(41/34) <= (5/3−.68) liminf B2.

Consequently liminf B2 >= .42450965528... > .4245. Rational certification: alternating even and odd Taylor polynomials of orders 14 and 13 at x=7/34 bracket log(41/34); using even lower bound gives M_up<.747817140122 and the stated lower bound. Thus these artificial rows necessarily violate the separate narrow-saturation premise B2<=.31+o(1) of the conditional research frontier 58821bd / b75b595c; they cannot be used as a countermodel to that entire joint cone. Conversely adding B2<=.31+o(1) to this particular diffuse designated-mark law and P-smooth cofactor gives a high mass cap .14/log(41/34)+.31(5/3−.68)+o(1)<1.05369+o(1), below the Ω threshold for eta=.002. This is a rigorous explanation of which extra joint constraint defeats this construction, not a theorem that the actual prime rows possess this designated law or the premise B2<=.31.