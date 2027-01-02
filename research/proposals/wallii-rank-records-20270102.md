# High prefix records: exact rank-cover compression and cofactor staircase

- **Author (lane):** ChatGPT Lean-first coordinator, PI Idriss Olivier Bado
- **Date:** 2027-01-02 UTC
- **Base main:** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2
- **Source research:** ef1efa5beda8281d19b568fa9dd79fc4650d6299, PR #121
- **Task:** issue #1; extend the late-terminal result to the whole high rank system
- **Status:** proved elementary implications under actual FirstFailure and BadFamily, nine Lean statements submitted to existing CI, pending at initial commit. No closure.
- **Assumptions/dependencies:** exact definitions in WilliamsonMurII.lean, firstFailure_rank_cut and shared_odd_bound, M23RankTerminal.lean. No analytic input for the formal statements.

## Statement and proof

At fixed P,N define a high record (i,r,b) by i an odd prime label <=P, r prime, i<=r<P, P-3<2r, b odd and N=i+rb; further r is a maximum prime divisor over all complements N-j for odd-prime j<=i. This maximum condition includes j=i. For any prime q<P, q>=3 with P-3<2q, actual FirstFailure and BadFamily (N>=6) give a witness i0<=q<=r0<P. Maximize the prime r dividing any N-i with prime i<=q; smoothness bounds r<P, and r>=r0>=q. An owner i<=q of that maximum is a high record. Thus the intervals [i,r] of genuine records cover EVERY high prime rank, not simply a single preceding rank. The maximal prime in a prefix is a finite selection, not a hypothesis.

For two records with i<j, prefix maximality implies r<=s. Equality would give a shared odd divisor r of distinct labels whose distance <=P-3; the even difference requires >=2r, impossible. So r<s. Since rb=N-i>N-j=sc and r<s, b>c. Both cofactors are odd, hence b>=c+2. If the same cofactor occurs twice, the strict order disallows different owners; at a common owner the two inclusive maxima coincide. This proves injection into the cofactor (at fixed height, not independent heights). For arbitrary finite collections F and cofactor sets H containing their third coordinates, |F|<=|H|.

The terminal owner j of previous prime p, N=j+ph, is a record since every prime divisor of every complement is <P and hence <=p. Any record lies at i<=j (otherwise strict order forces r>p), with r<=p and b>=h. As a consequence the entire high staircase, restricted to r>=R>(P-3)/2, has cardinal at most

    1 + floor(((N-3)/R - h)/2)

if nonempty, since h is odd, b>=h and Rb<=N-3. More generally the exact cofactor window without previous-prime data is N-P <= (P-1)b and Rb <= N-3; this is formalized. In the balanced region, for R>= (1-delta)p (0<delta<=1/2), h=(N-j)/p and p>=P/2,

    #records <= 1+ (N delta/(p(1-delta)) + j/p)/2
              <= 3/2 + 2 delta P^(K-1),   N<=P^K.

Thus for a relative divisor band width delta, cofactor compression is proportional to delta, with constant independent of N. In the full high band the record set has O(P^(K-1)) size. The interval-cover property allows aggregation of high rank constraints through this compressed set rather than independent per-prime witnesses. The asymptotic/cardinality corollary is written proof, not itself a Lean theorem.

Finally for an arbitrary record (i,r,b) and prime q<i, use the rank witness j<=q<=s. Prefix maximality gives s<=r and equality contradicts high shared-odd bound. Thus c=(N-j)/s>b is odd, and q(b+2)+3<=N. This extends the previous terminal exclusion to every record. The theorem applies only to actual FirstFailure, not arbitrary WallIIAt / PreviousRankConditions.

## Numerical checks

Companion script factors actual N-i at balanced scale and targeted small examples (including large factors, never truncates them in the record definition); verifies record order/uniqueness/interval coverage whenever its antecedent holds. Such sparse diagnostics are not a search establishing BadFamily. See output from script, not a closure claim.

## First remaining lock

Compression does NOT show that every high witness is a record, nor that the low owner of each record must be near its divisor. A far-early owner may cover a long rank interval, so a record-count cap alone cannot exclude FirstFailure. Need a positive mass debit on compatible actual high records or a bound coupling them with simultaneous deficient lines. The sieve and arithmetic lanes will test this precise limitation; no moving-target Hughes estimate assumed.

Referee update: the additional theorem highRecord_jump proves 2r <= c(s-r)+(j-i) for i<j, by subtracting the common-height identities and using b>=c+2. This is the exact algebraic core of the prime-gap transfer of the arithmetic lane. Initial run 53271087464 compiled seven of the eight original theorems and failed on Lean's tokenization of j<i in terminal_record_dominates; fixed by whitespace and generic multiplication lemma, with the jump theorem added in the next commit. No new axiom or placeholder source. Numerical result: 432 heights, 83 actual high records, 14 conditional gap checks, 36 covered ranks, plus 12 targeted prefix-cover antecedents and 25 record pairs satisfying the jump inequality; example P=7,N=30,(i,r,b)=(3,3,9),(5,5,5). These are not first failures.
