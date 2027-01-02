# Mur II: shared terminal pairs and local deficient-row geometry

- **Author (lane):** ChatGPT (sieve, arithmetic, Lean), for PI Idriss Olivier Bado
- **Date:** 2027-01-01 UTC
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR #121 source 63b70935b19c445ece1a38443f0a5ed6bafabde7
- **Task ID:** issue #1, M2/M3, shared vs private row deficits.
- **Status:** paper derivation for independent audit; three new Lean proof candidates, CI pending (Lean/lake absent locally). No closure claim.
- **Assumptions:** classical reciprocal-prime Mertens and PNT for asymptotic comparisons; elementary Selberg upper sieve calculation below (same quadratic form as sieve-m23.md §1). Section 3 additionally uses ordinary maximal-residue BV, BT, previous repeated-power and private-rarity bounds; not the conditional F profile.
- **Dependencies:** Goldbach/M23Incidence.lean (source CI run 53117406774 passed; six declarations' axiom lists standard only); WilliamsonMurIIExtensions, WilliamsonResidual; research/proposals/sieve-m23.md §1 (dimension two); prior terminal incidence estimate. BV: R. C. Vaughan, The Bombieri–Vinogradov Theorem, theorem 1 and eq. (4), https://personal.science.psu.edu/rcv4/Bombieri.pdf; BT: Montgomery–Vaughan, The large sieve (1973), theorem 2, https://doi.org/10.1112/S0025579300004708.

## 1. Shared terminal pairs: a third sifting root, no F input

Fix epsilon>0, B0>=0, and 2<=H<=C(log P)^B0 (C fixed). Uniformly for P prime tending to infinity and even P^(5/3)<=N<=P^(2-epsilon), let E_H count triples (i,j,q) with 3<=i<j<=P prime, q prime in [P/H,P), and q dividing both N-i and N-j. Then

    E_H <<_(epsilon,B0,C) P H/(log P)^3.

In particular the number of deficient rows containing a prime in this terminal band is at most 2 E_H: every such q has another owner, and k<=2 binom(k,2) for k>=2. At H=log P this is O(P/log^2 P), saving log log P relative to the previous all-terminal incidence estimate O(P log log P/log^2 P). It does not bound all private rows to this smaller scale.

Proof. Put L=log P. For large P, q^2>N, so each row has at most one terminal divisor, with at most H+1 candidate partners. Remove labels <=P^(.25) or dividing N: O((P^(.25)+L)(H+1)) pairs. In the remainder write j=N-bq, i=N-(b+d)q, d>=1, d<=H. Set A=(N-P)/P, B=NH/P. Then b in [d A,B], since dq<=P and bq>=N-P. For each b,d q ranges over an interval of length at most X_b=P/b. We have log X_b>=epsilon L-log H and b>=A; hence z=sqrt(X_b)/L^5 grows, and z<P^(.25). All three prime values q,N-bq,N-(b+d)q exceed z. Also gcd(N,b(b+d))=1, because a common prime would divide a retained label and N.

For each prime p, count excluded q residues for the three linear forms. If all residues excluded there are no surviving q (for p<=z). Reduce the root count to 1 at p=2,3, and keep actual counts for p>=5. At p>=5 the count is 3 outside M=N d b(b+d), and between 1 and 3 otherwise. Use baseline nu0=1 at 2,3 and 3 otherwise. In the Selberg quadratic form, g(p)=nu(p)/p, h(p)=g(p)/(1-g(p)), G(z)=sum_{s<=z} mu^2(s)h(s). Choose the square weights as in sieve-m23.md §1, via y_l=mu(l) h(l)/G(z); their absolute values <=1 and the main term is X_b/G(z). The error is O(z^2(1+log z)^4): nu([s,t])<=3^omega(s)3^omega(t)<=tau_3(s)tau_3(t) and sum_{s<=z}tau_3(s)<=z(1+log z)^2 (expand ordered triples). This is O(X_b/L^6).

For baseline, G0(z)=c0 log^3(z)/6+O(1+log^2 z), c0>0: convolve tau_3(n)/n with multiplicative coefficients of local (1+h0(p)X)(1-X/p)^3. Away from 2,3 their nonconstant coefficients are O(1/p^2), with convergent absolute logarithmic moments; harmonic triple convolution gives the stated cubic leading term. Bernoulli coupling with means nu(p)/p and nu0(p)/p as in sieve-m23.md shows G(z)/G0(z)>=prod_{p>=5}(p-3)/(p-nu(p)), where factors differing from 1 are finite. This follows by comparing the normalizing products and observing that lowering means increases the probability of a squarefree product <=z. Thus the count is <= C_epsilon X_b W(b,d)/L^3 + O(X_b/L^6), where W=prod_{p>=5}(p-nu(p))/(p-3). Here and below the bound on W is only for admissible gcd(N,b(b+d))=1; define W=0 on the other b.

Crucial averaging (rather than worst-case loglog factors). Primes p>L in M contribute at most O(1), uniformly, since M<=P^O(1), so there are O(L/log L) such primes. For p<=L, p>=5, put R_p=(p-1)/(p-3). If p|d, upper bound the local weight by R_p regardless of b. If p|N and p does not divide d, the local factor, including admissibility, is R_p times 1_{b(b+d) not congruent 0 mod p}. Otherwise (p not dividing Nd), the local factor is 1+1_{b(b+d) congruent 0 mod p}/(p-3). This is exact because exactly one slope vanishes at the two forbidden b residues, and the remaining nonzero root is distinct from zero. Dropping gcd restrictions for p=2,3 or p>L only enlarges the count. Set C(d)=prod_{p|d,p>=5}R_p. For fixed d the remaining finite product has local averages 1+2/[p(p-3)] in both cases: R_p(1-2/p)=1+2/[p(p-3)]. Their product is bounded by an absolute convergent Euler product.

To justify uniform harmonic averaging expand the finite product over squarefree divisors s of the product of primes <=L not dividing d; factors for p|N have coefficient -1 on b(b+d)=0, others 1/(p-3), with outside factor prod_{p|N,p<=L,p not dividing d} R_p. CRT gives 2^omega(s) residue classes. On [dA,B] each residue has harmonic sum log(B/(dA))/s+O(1/(dA)), by interval discrepancy <=1 and partial summation (only use dA<=B). The total absolute coefficient error including the outside factor is O(P^o(1)/(dA)), since 3^pi(L)=P^o(1) by PNT, and all remaining products are at most a power of log L by Mertens. Hence

    sum_{dA<=b<=B} W(b,d)/b
      << C(d) [log(B/(dA)) + P^o(1)/(dA)].

The same inequality holds if endpoint integer rounding is necessary; the harmonic discrepancy absorbs it. Divisor expansion yields sum_{d<=x} C(d)<=x prod_{p>=5}(1+2/[p(p-3)]). Since B/A=H N/(N-P), summing log(B/(dA)) over d<=H with these weights costs O(H) by partial summation, including the O(P/N) term. Errors are O(H P^o(1)/A)=o(H) even by the crude weighted bound. Thus sum_{b,d} X_b W(b,d) << PH. The sieve errors sum to O(PH/L^6) by the same range with W replaced by 1. Removed labels are negligible. This proves the asserted upper estimate; it is an asymptotic with no explicit effective threshold supplied here. The gain comes from three roots, exact admissibility cancellation, and the coupling b>=dA. No new assertion about Hughes Theorem 12 or the unavailable recent preprint is needed.

## 2. Exact local geometry, Lean-first

For deficient i and a prime power t|N-i, t is shared with some j≠i. Since both labels and t are odd, the positive gap is a positive even multiple of t. Consequently

    2t <= max(i-3,P-i).

For a finite set Q of such powers t>=T with gcd(t,u)=1 and 2tu>P-3 for different t,u, choose one other witness j(t). Coincident witnesses imply tu divides both odd complements, contradicting the global gap bound. Therefore

    |Q| <= #{prime j in [3,P]: |i-j|>=2T}.

The added module M23LocalDeficits.lean formalizes both, plus exact pair-gap lemma; no new axioms or sorry/admit in source, but compilation and transitive axiom audit pending. Local cap is strictly stronger than the global cap for central rows. Independent exact finite diagnostics (not bad-family existence tests): P primes <150, even N within 999 of P, 32,182 deficient rows, 77,042 maximal-power caps, 20,340 pairwise disjointness checks, no failures. Sharp example P=13,N=18,i=13,t=5 shared with j=3 (not asserted BadFamily). Additional independent terminal switching check: 615 (P,N,H) cases on P=101,251,509,1009,2003 (H=3,4,8), 1,406 shared pairs; verified d even, bq=N-j and d(N-P)<=Pb; no failures. Finite checks are not analytic proofs.

## 3. Quantified necessary internal wedges (separate structural lane)

Use earlier private-row rarity o(m), m=pi(P)-1, and repeated-power total mass o(P), uniformly in the same compact sector. For cutoff Q=sqrt(P/2), the total low-prime mass S=sum_i sum_{q<=Q,e>=1:q^e|N-i} log q <=(1/2+o(1))P: apply maximal-residue BV at sqrt(P)/log^B P with log q weights (choose BV log saving >=3), reciprocal Mertens main sum log q/(q-1)=(1/2+o(1))log P, and BT on the remaining logarithmic strip (O(P loglog P/log P)). Primes q|N contribute <=log N for first-power terms. Higher powers are covered by the earlier repeated-power estimate. All are uniform in the moving residue N.

If deficient i has <=1 prime q>Q, its high prime power is <=(P-3)/2, hence low mass at least M=log(N-P)-log((P-3)/2). Thus >=|D|-S/M deficient rows have at least two distinct high prime bases, where D is the deficient set. Each has <=3 high primes for fixed epsilon and sufficiently large P. Remove centers with a high prime whose only other owners are private: every such high prime charges a private incidence, and there are <=3|private|. This gives at least [1-1/(2(K-1))+o(1)]m >=(1/4-o(1))m centers having two distinct internal high-prime witnesses. Terminal q>=P/log P can be removed at o(m) cost by section 1.

For each q with >=2 deficient owners cyclically order those owners and send each to its successor. The two successors for a good center are unequal by 2qr>P-3, and each vertex is successor for <=3 incident q. Choose two high primes per center, obtaining one triple each. Every vertex occurs in at most four triples (including its own centered triple). A triple conflicts with at most nine other triples, so greedy extraction yields >=G/10 vertex-disjoint triples, G count of good centers. Consequently at least (1/40-o(1))m disjoint wedges must exist, of the form

    N-i=bqr,   j=i+2u q,   k=i+2v r,
    q != r primes in (sqrt(P/2), P/log P), i,j,k distinct deficient prime labels,
    0<|u|<=P/(2q), 0<|v|<=P/(2r).

This is a necessary condition, not a contradiction, and not the analytic M3 bound. Structural diagnostic: 600 even N, six P up to 1009, 36,700 rows, 299 internal double-high centers checked, no violation.

## First unsupported estimate / gaps

Need a uniform upper estimate for simultaneous shared witnesses in the nonterminal band, strong enough to contradict the necessary wedge density (or another sufficient criterion). One-prime incidence, upper moment M3 from the earlier lane, and this terminal saving do not yet close M2/M3. Do not infer independence of q,r or assume the joint distribution in moving residue N. Effective thresholds for section 1 remain to be extracted. Section 3 is contingent on the stated earlier uniform mass estimates; no new transitive Lean formalization of these analytic inputs. Source Lean compilation and axiom logs must be checked before saying kernel verified.

## Quantitative gain

Terminal shared pair bound O(PH/log^3 P), local geometry and distinct witnesses, and sparse disjoint internal wedge certificate. No change to main or API workflow; no additional paid calls.

## Next action

Compile new module using existing branch CI. Seek joint bound for the internal wedges via common center and determinant q,r, respecting large moving residues. Formalize the finite mass-to-wedge transfer before replacing its analytic hypotheses, maintaining separate lanes.
