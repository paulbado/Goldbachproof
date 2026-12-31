# Wall II: growing full-cofactor rectangles, near-disjoint prime supports and a sieve-divisor-sum obstruction
- **Author (lane):** ChatGPT arithmetic/geometry, PI Idriss Olivier Bado.
- **Date:** 2026-12-31 UTC.
- **Base:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; source sprint head 2fb743b32c4f2c4ee040dd531d2d5bb49b5e9c28 (full-cofactor K_(2,k)); revision extending 1b9dcdf0315e4e1515563dff9c1dc1478d53197c to all admissible patterns; 38dc790b0e265f6d590bf2ea1a8ee958e727e8e8 (dominant mark lift). Issue #1 high groups 10–12. Latest comparison after 38dc790, including sieve-density audit, inspected; no reuse of a refuted analytic cap.
- **Status:** proved deterministic packing and uniform local-root estimate; matching obstruction for an ABSTRACT coefficient class, not for actual prime-factor realizations. No uniform high-group density bound, no closure of Mur II, Omega or Goldbach.
- **Assumptions:** exact divisibility, uniqueness from the previous high-field reduction, Montgomery–Vaughan prime upper bound in short intervals (modulus 1, no BV/GRH), PNT for comparison to m=pi(P)-1. No paid calls.

## Statement

Use the entire actual high-pair field of 2fb743b3: P prime, N even, K=log_P N in [5/3,1.68], genuine prime rows 3<=ell<=P, distinct prime sqrt(P)<q<r<=P with q*r*v=N-ell, s=log_P(qr)>1.4925, t=log_P r<=.9991, s<=K-1/3000. Distinct edges have distinct rows, and distinct q,r pairs. Set T=log P (natural log), d=floor(T/(100 log T)), k=floor(P^.03), Z=T^3, D=exp(100(log T)^2). For T>=10000, all but at most

    3 P^.9991/log T + 6 P/[T (log T)^2] + 768 P/T^3                    (1)

edges admit an edge-disjoint packing into genuine K_(d,k) rectangles. In each rectangle:
- r_j are k distinct primes in one interval of length Delta=RP/N in the dyad R<=r<2R.
- The d rows have fixed full cofactors v_i; q_i are distinct primes; A_i=q_i*v_i are distinct positive integers in an interval of width <=2H, H=P/R.
- Every ell_(i,j)=N-A_i*r_j is an actual distinct prime in [3,P]. Every A_i is coprime to N. For i!=j, gcd(A_i,A_j)<D, and no shared prime factor exceeds Z. In particular, dominant marks in the retained marked subfield (38dc790) are pairwise distinct across rows once P is sufficiently large. The packing need not be vertex-disjoint, and is not the earlier long-rainbow-cycle packing.

The remainder in (1) is o(m), uniform in N and in every subgraph of the actual high field. Thus increasing the number of simultaneous affine forms logarithmically is unconditional; no independence of their primality is assumed.

Also define the number nu(p) of roots modulo prime p of F(X)=X prod_(i=1..d)(N-A_i X). For every rectangle, F is admissible (nu(p)<p for all p). For any finite set B of primes p>=Y=T^3, the following tail-root comparison is uniform:

    1 <= prod_(p in B) (1-nu(p)/p)/(1-(d+1)/p)
       <= exp( 1/[10000 (log T)^3] ).                              (2)

Thus the sieve has essentially all d+1 roots at the large-prime tail, even for growing d, in the precise multiplicative sense (2). BUT the *full* standard large-sieve divisor sum, using these affine-form root counts, is at most exp(2T/log T) for z<=P, for **every admissible family of d+1 forms** at this growth rate. This is a uniform high-dimensional sieve barrier, not merely a special coefficient example. Further, pairwise coprime abstract integer coefficients in every interval of width H/3 (H>=P^.0009) can have complete local admissibility for N a power of two in the K range yet at most two forbidden classes for every p<=.0001T. These latter examples are not claimed to have the actual q*v factorizations. They pinpoint why neither coprimality nor the large-prime root estimate by itself yields the polynomial column saving required here.

## 1. Geometry and conflict-aware common-neighbour bound

Repeat the full-cofactor lift of 2fb743b3. Because v<=P^.1875<sqrt P, A=q*v recovers q and v uniquely. As r>=R, A<N/R<P^.935<P (t0=log_P R>.745). Partition the r-dyad into half-open blocks [x,x+Delta), last possibly truncated. Number <=N/P+1<=2N/P. Their possible A lie in [(N-P)/(x+Delta), N/x], width <=2H. Since 2H<sqrt P, two distinct A in this block cannot be multiples of the same q. The block's bipartite graph has L<=3H left vertices and M<=64 Delta/T right vertices. Indeed Delta>=P^.065, and Montgomery--Vaughan (1.12) gives <=1+2Delta/log Delta <=3Delta/log Delta primes in a half-open block (including its possible lower endpoint), less than 64Delta/T.

Declare two different left coefficients conflicting if they share a prime >Z or if their gcd is >=D. The closed conflict count for any A (including itself) is at most

    B0 = 1 + 2H/[T^2 log T].                                       (3)

For the shared-large-prime condition, the number of primes >Z dividing A is <=T/log Z. For each one, at most 4H/p distinct B in the width-2H interval can have p|B, counting nonzero multiples of p in B-A. Thus at most 4H T/(Z log Z) coefficients conflict.

For the gcd condition, there are at most 4H sum_(g|A,g>=D) 1/g conflicts by the same difference argument (no +1 per divisor). Rankin's elementary inequality with sigma=1/log T<=1/2 gives

    sum_(g|A,g>=D) 1/g <= D^(-sigma) prod_(p|A)(1-p^(-1+sigma))^(-1).
    log prod <=4 sum_(p|A) p^(-1+sigma)
             <=4 [(e^2)(2 log T) + (2T)e^2/T^2]
             <64 log T +64/T.

Here for p<=T^2 use p^sigma<=e^2<8 and sum over integers 2..floor(T^2) of 1/n<=2 log T; for the other primes use monotonicity, at most T/log 2<2T factors, and p^(-1+sigma)<=e^2/T². Since exp(64/T)<2 and D^(-sigma)=T^-100, this tail is <=2T^-36. Adding both conflict counts and 1 proves (3) for T>=10000.

The following finite lemma has no hidden fixed-d constant. In a bipartite graph with left conflict graph of closed degree <=B0, if there is no K_(d,k) with mutually nonconflicting rows, its z edges satisfy

    z <= (d-1) B0 M + L M^(1-1/d) (k-1)^(1/d).                     (4)

For a column of degree n, select an ordered d-tuple of compatible neighbours. Each previous choice excludes <=B0 elements. Hence at least (n-(d-1)B0)_+^d ordered tuples exist (if n<=threshold use 0). Every ordered compatible d-tuple is common to at most k-1 columns. Summing and bounding the total number of distinct ordered left tuples by L^d gives sum_r (n_r-(d-1)B0)_+^d <=(k-1)L^d. Jensen/Hölder yields (4); M=0 is trivial. This transplants the common-neighbour method to a conflict relation, with the exact dependence on d, rather than inserting an asymptotic constant from a fixed-order Zarankiewicz theorem.

Repeatedly remove any such rectangle. Formula (4) applies to every residual block, using its original L,M upper bounds. Since k<=P^.03 and Delta>=P^.065,

    (kT/(64Delta))^(1/d) <= exp((-.035T+log T)/d) <= T^-3,

using log T<=.005T and d<=T/(100log T). The second term in (4) summed over blocks is <=384P/T^4, because (N/P) H Delta=P. The first is <=128 d R/T +256 d P/(T^3 log T) <=1.28 R/log T +2.56 P/[T²(log T)^2]. Sum over r-dyads using sum R<=2P^.9991 and number <2T. This gives (1), rounding the first two constants upward. PNT gives the claimed little-o uniformly. More generally any fixed 0<gamma<.035 in d=floor(gamma*T/log T) works asymptotically: replace exponent 3 in the displayed factor bound by any fixed eta with 1<eta<.035/gamma, for large T, retaining a global o(P/T) remainder. The explicit numerical constants in (1) are for gamma=.01. For dominant marks, W>=1/3000 so the marked prime exceeds P^(.8/3000)>T^3 eventually.

## 2. Exact admissibility and root-collision budget

In a rectangle, if a prime divides both A_i and N, all k distinct prime ell_(i,j) are divisible by that p, impossible for k>=2. Thus gcd(A_i,N)=1. If all residues r mod p were forbidden, every column would have either r=p or a row prime ell=p. At most one column can contain r=p, and at most one cell can contain ell=p (genuine row uniqueness). Thus k>2 implies nu(p)<p for every p.

For p|N we have nu(p)=1. If p does not divide N, exactly

    nu(p)=1 + # {distinct nonzero residues A_i mod p}.

Write b_p=d+1-nu(p)>=0. For p not dividing N, b_p<= sum_i 1_(p|A_i) + sum_(i<j) 1_(p|(A_i-A_j)), using collisions of nonzero residues (a class of size j loses j-1 roots, bounded by j(j-1)/2). For p|N, b_p=d. Every nonzero integer a has at most log |a|/log Y distinct prime factors >=Y; its weighted sum of such primes' reciprocals is <=log |a|/(Y log Y). We have A_i<P and 0<|A_i-A_j|<=2H<P. Consequently

    sum_(p>=Y) b_p/p <= ((K+1)d + d(d-1)/2) T/(Y log Y)
                       <= d²/(3 T² log T)
                       <= 1/[30000 (log T)^3],

where d>=10 and K<=1.68. For p>=Y we have d+1<=p/2; log[(1-nu/p)/(1-(d+1)/p)] = log(1+b_p/(p-d-1)) <=2 b_p/p. This proves (2), with room in the displayed constant. Only finitely many b_p can be nonzero. This is a local-root comparison, not a prime count or an independence claim.

## 3. A quantitative sieve barrier, including an abstract sharp clustering construction

Let S_C(z)=sum_(1<=n<=z, squarefree, all prime factors in C) prod_(p|n) nu(p)/(p-nu(p)). This is the usual nonnegative divisor sum in the large-sieve density bound (see MV Cor.1 (1.8); its denominator has an additional positive size weighting). For any admissible family and any z<=P, with sigma=1/log T,

    S_C(z) <= z^sigma prod_(p in C) (1 + nu(p)/[(p-nu(p))*p^sigma]).  (5)

This follows from 1<= (z/n)^sigma for n<=z, then dropping the restriction on n's size. To quantify (5), if x>=T/20000 and log T>=1000 (or x=T^3 and T>=10000), the modulus-one prime bound in dyads [2^j x,2^(j+1)x) gives

    sum_(p>=x) p^(-1-sigma)
      <= 3 sum_(j>=0) exp(-sigma(u+j log 2))/(u+j log 2)
      <= 3 exp(-sigma u)/u + (3/log 2) integral_u^infty exp(-sigma w) dw/w
      <= 3,

where u=log x and the integral is <=exp(-sigma u)/(sigma u). Endpoint rounding uses <=3(2^j x)/log(2^j x) as before. For p>=T^3, even setting nu(p)=d+1, nu/(p-nu)<=2(d+1)/p. Formula (5) yields S_(p>=T^3)(z)<=exp(T/log T+6(d+1))<=exp(2T/log T). Hence the near-full tail roots (2) cannot alone give a P^c divisor-sum lower bound for any fixed c>0.

In fact the same bound holds for the FULL divisor sum for every admissible family above, without any clustering assumption. Let x=2(d+1). For p<=x, admissibility alone gives log(1+w(p)/p^sigma)<=log p. By the elementary dyadic primorial estimate theta(x)<=3x (proof just below), their total log contribution is <=6(d+1). For p>x, the polynomial is nonzero modulo p and its degree is <=d+1, so w(p)<=2(d+1)/p. Here u=log x>=log T-log log T-log 50, hence sigma*u>=1/4 for T>=10000 (put lambda=log T>=9; .75 lambda>=log lambda+log 50 holds at 9 and increases thereafter). The same dyadic prime sum bound now gives <=3/u+(3/log 2)*4<20. Thus

    log S_(all primes)(z) <= T/log T + 46(d+1) <= 2T/log T, z<=P.   (6)

No coefficient collision information whatsoever is required for this upper bound; it follows from growing dimension plus admissibility. In MV (1.8), using only these forced missing classes, the sharper weighted denominator is <=S(z)/Delta for z<=P, where the actual interval length can be rounded up. For z>P use (1.8) <=z^(-1) prod_p(1+w(p)/p). For p<=x, log(1+w/p)<=log 2 and there are <=x primes; for p>x the logarithmic contribution is <=2(d+1)sum_(n>x)1/n²<=1. Hence denominator <=exp(2(d+1)+1)/P<=exp(2T/log T)/Delta, since Delta<=P. This holds for *all* z, and the ordinary (Delta+z²)/S(z) form has the same obstruction by Rankin at sigma=1 for z>P. Therefore even an ideal use of the entire array of **forced** polynomial roots in this particular standard divisor-sum upper bound cannot produce a polynomial saving; obtaining extra missing classes from actual prime distribution is a different input.

The coefficient residue-clustering obstruction is separately informative, even though (6) is uniform. Put y=.0001 T and take log T>=1000. Then y>=2(d+1), and M0=prod_(p<=y) p satisfies log M0 <=3y by the elementary dyadic primorial bound: primes n<p<=2n divide binom(2n,n)<=4^n, and doubling to the next power of two gives log prod <=2y log 4<3y. In any positive interval of width H/3, choose A_0 the first integer congruent to 1 mod M0 and take A_i=A_0+iM0 for i=0,..,d-1. Such coefficients fit because d M0<=exp(.0003T+log d)<H/3, using H>=P^.0009. They are pairwise coprime: a shared prime must divide (i-j)M0, but all primes dividing differences |i-j|<d are already in M0 and all A_i are 1 mod M0. For p<=y, all A_i=1 mod p, so nu(p)<=2. Choose N a power of two with K in [5/3,1.68] (the interval length in possible integer powers is .0133... T/log 2>1). At p=2, nu=1, at odd p<=y only two residues prohibited, and at p>y>d+1 admissibility follows because N is nonzero mod p. Also gcd(A_i,N)=1.

For these abstract coefficients, log of the p<=y Euler factors in (5) is <=1+6 log T, since nu(2)/(2-nu(2))=1 and nu(p)/(p-nu(p))<=2/(p-2)<=6/p if p>=3. All p>y>=T/20000 have p>2(d+1), so the previous reciprocal estimate bounds the other log factors by 6(d+1). Thus the full divisor sum S_(all primes)(z)<=exp(T/log T+1+6 log T+6(d+1))<=exp(2T/log T). This is subpower in P. Even the sharp MV denominator of Cor.1, with interval length Delta and weights <=1/Delta, cannot exceed S(z)/Delta at such a root pattern (replace Delta by its rounded interval length if needed). This remains a barrier even allowing arbitrary z>P: the MV denominator (1.8), evaluated on these forced root counts, is <=z^(-1) prod_p(1+w(p)/p) with w(p)=nu(p)/(p-nu(p)). Since w(2)=1, w(p)<=6/p for 3<=p<=y and w(p)<=2(d+1)/p for p>y, the product is <=exp(6) by the elementary reciprocal-square sum bounds (sum_(n>=3) 1/n²<=1/2; sum_(n>y) 1/n²<=1/floor(y)). Thus the denominator is <=exp(6)/P<=exp(2T/log T)/Delta. Its standard upper bound on surviving integers, using **only the forced root counts**, is no smaller than Delta exp(-2T/log T), much larger than P^.03 when Delta>=P^.065 and T tends to infinity. The same conclusion holds for the usual (Delta+z²)/S(z) version, since for z>P Rankin with sigma=1 gives S(z)<=z exp(6). This does not rule out different methods or estimates using the true factorization constraint, joint rectangles, or the small-prime distribution of the actual coefficients.

## First unsupported estimate / gaps

To force o(m) high edges it would suffice to exclude every actual compatible K_(d,k), uniformly in N and blocks, by a simultaneous prime-count bound <P^.03 (more precisely <floor(P^.03)). Formula (1) gives genuine growing rectangles but not that bound. Even ideal heuristic dimension-(d+1) short-interval count Delta/(log P)^(d+1) is of size Delta*P^(-.01+o(1)), larger than k since Delta>=P^.065. Formula (6) shows unconditionally that the standard nonnegative divisor-sum denominator with only forced polynomial roots cannot supply any polynomial saving for these growing grids, even when the local root counts are exact. The abstract primorial coefficients are NOT claimed to possess a prime factor q>sqrt P with actual v or any prime columns; they are a counterexample to a transfer from pairwise coprimality/admissibility to a sufficiently large sieve denominator, not a counterexample to Goldbach or even a realized Wall-II high graph.

The next genuine lock is a bound on **the mass of actual grids with clustered small-prime residues**, or a multi-grid density/dispersion estimate that uses A=qv and N-ell simultaneously. Separately the high-groups target J10+J11+J12<.149, V_(16,rest)^+<=.296, and Lemma Omega remain open.

## References / matrix of coverage

- Original primary: T. Kővári, V. T. Sós, P. Turán, *On a problem of K. Zarankiewicz*, Colloq. Math. 3 (1954) 50–57, DOI 10.4064/cm-3-1-50-57. The publisher link failed; primary scan located at https://real.mtak.hu/110431/1/cm3110.pdf . Inspected pp.50–54, Eq.(1.5), asymmetry discussion p.51 and proof §4 (Hölder, common index tuples). The conflict-aware bound (4) is proved here; the dependence on growing d is explicit and no fixed-d constant imported.
- Primary H.L. Montgomery and R.C. Vaughan, *The large sieve*, Mathematika 20 (1973) 119–134, DOI 10.1112/S0025579300004708. https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=3 . Corollary 1 pp.120 (1.7),(1.8), Theorem 2 p.121, Eq.(1.12) verified. In our dictionary their N is the interval LENGTH (not Wall-II height), k=1, and missing classes are the roots of F (remove possible equality-to-small-prime exceptions if sieving genuine prime columns). We use their divisor sum to delimit a proposed analytic transfer, not assert a prime upper bound without such exceptions.
- Exact Rankin and conflict count, tail collision estimate, and primorial countermodel derived above. No dependence on Hughes moving-height reflection, Deligne, extra distribution level, or joint-deficit trajectory hypotheses. Distinct from the source K_(2,k), and does not presume the intersection of the two former cycle packings.

Reproducibility: companion Python, same branch, commit b6a7c562ed3b2e9736e34a8e72dcdcecc8517754 (initial 0a2fa40), passed 1200 graph/packing cases (879 compatible rectangles removed), 1200 arithmetic conflict cases, 20,000 exact root cases and 9,120 abstract residue-collapse cases, plus exponent and uniform divisor-sum constant checks. Finite diagnostics only. Lean/lake unavailable. No external paid APIs, reruns, workflow/plafond change, or main modification.
