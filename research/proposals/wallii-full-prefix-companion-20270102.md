# Full prefix staircase and the exact shared-record companion

- PI Idriss Olivier Bado, ChatGPT Lean-first, 2027-01-02 10 UTC.
- Base main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; source PR121 1d6bac8bf284b619db8f5d7afba3d8b1303a947f.
- Status: exact finite theorems, compiler and no-new-axiom gate successful at 0ef494d; full axiom audit status in ledger. No closure. Dependencies M23RankCuts, M23RankOwnerGaps, M23LocalDeficits; ordinary PNT used only in paper corollary (Zagier 1997 pp.705–708).

## Statement and proof

FullRankRecord removes the P/2 restriction from HighRankRecord, retaining actual N=i+rb, odd b, prime i<=r<P and inclusive prefix maximum r over ALL factors of complements of labels <=i. Under actual FirstFailure and BadFamily, every prime rank q<P has a full record i<=q<=r (maximize the prime factor over the nonempty prefix). Two records at i<k have r<s and c+2<=b: equality r=s is impossible since 2r<=k-i and k<=s=r. Therefore q(b+2)+3<=N for any prime q<i, even when r is small.

For any companion j!=i sharing r, 2r<=|j-i| and i<=r force j>=i+2r. Thus the record is private when P<i+2r. If P<i+4r, at most one companion can exist, and (j-i)/r is positive even and <4: j=i+2r, N-j=r(b-2). These implications do not need FirstFailure. If the owner is deficient, a companion must exist by shared_power. For a prime q satisfying r<q<=j, q<P, N-j<rq, a cut at q produces a record (k,s,c) with k<=q<=s; s>r gives k>i. If k=j then r*s divides N-j and is larger than N-j, contradiction. Hence i<k<j, c+2<=b. If 2q>P-3, s is private and k is nondeficient.

## Quantitative sector corollary

For P sufficiently large and P^(5/3)<=N<=P^1.68, every deficient record r>P/3 satisfies r<= (P-i)/2<P/2. Take a prime q in (.51P,.60P), which exists by PNT. Then r<q<=i+2r<=j, 2q>P-3, and rq>.17P²>N uniformly eventually. Thus a unique companion j=i+2r and a third private record k strictly between i,j are forced, even if j=P. If r>=R>P/3 (integer R), distinct such moduli cannot share the companion since R²>N eventually; none of their companions can itself be a full record (its modulus >=j>2R would similarly create excessive product). Count <=min(pi(P-2R), pi(P)-pi(2R-1)). More generally R0-robust deficient records have R0 companions for r all to the right spaced by >=2r, implying i+2R0*r<=P by sorting.

## First gap

A private third record can serve many earlier deficient records. No injection into third records is asserted. Singleton owner 3 rank-only counterexamples can have zero deficient records. Need a separate all-row or codegree estimate. No M2/M3 or Omega closure.

## Diagnostics

Companion wallii-full-prefix-companion-20270102-check.py: 14,349 heights, 5,234 records, 3,160 shared companions, 864 exact gaps, 1,692 third-cut tests, 915 ordered record pairs and 2,292 private-right cases passed. Actual factors and chosen cuts covered by an actual full record were used, not actual FirstFailure. No finite-to-infinite inference.
