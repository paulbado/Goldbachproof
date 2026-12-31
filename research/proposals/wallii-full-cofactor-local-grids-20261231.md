# Wall II: full-cofactor short-block lift gives constant-cofactor prime grids
- **Author (lane):** ChatGPT arithmetic/geometry, PI Idriss Olivier Bado.
- **Date:** 2026-12-31 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; source 38dc790b0e265f6d590bf2ea1a8ee958e727e8e8.
- **Task ID:** issue #1 high groups 10–12.
- **Status:** proved elementary extraction; no density bound/closure.
- **Assumptions:** integer divisibility, PNT; Montgomery–Vaughan *The large sieve* (Mathematika 20 (1973), Theorem 2 pp.121, proof §§3–6) for logarithmic form only. Primary source inspected https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=3 (modulus 1).
- **Dependencies:** 38dc790 (mark split), 54b48b9 (coarser compression).

## Statement
In the high-pair field of 38dc790, DROP the dominant mark requirement. All but o(pi(P)) edges admit an edge-disjoint decomposition into genuine K_(2,k) grids with distinct q-primes, two FIXED full cofactors v1,v2 (one per q), and k prime r's in a short interval of length Delta=RP/N in r-dyad R<=r<2R. Every column has genuine prime positions N-q1*v1*r and N-q2*v2*r. For P>=2^1000 one may take k=floor(P^.03) with total remainder <=13 P^.9991(1+floor(log_2 P)). For fixed epsilon>0, stronger k=floor(Delta/(log P)^(3+epsilon)) suffices, with remainder O_epsilon(P^.9991/log P+P/(log P)^(1+epsilon/2)) uniformly as P tends to infinity.

## Proof or derivation
Use only r-dyads, NO q dyads. Put A=q*v. As v<=P^.1875<sqrt P and q>sqrt P, q and v uniquely recover from A. Every edge meets Ar=N-ell in [N-P,N]. Each edge is unique. Divide each r-dyad into half-open intervals of length Delta=RP/N (last truncated); there are <=N/P+1<=2N/P blocks. Since t0=log_P R>.745 and K<=1.68, Delta>=P^.065. Put H=P/R>=1.

In a block [x,x+Delta), possible A lie in [(N-P)/(x+Delta),N/x]; width (N Delta+P x)/(x(x+Delta))<=2P/R=2H. Thus the lifted bipartite graph has L<=3H left and M<=2Delta right vertices. Moreover 2H<=2P^.255<sqrt P, so distinct A in a block have DISTINCT q primes: two distinct multiples of the same q differ by >=q. Lifted K_(2,k) is hence genuine in the original graph and each of its two q-rows has constant full v.

Repeatedly remove K_(2,k). On remainder z edges, sum_r binom(deg(r),2)<=(k-1) binom(L,2), and Cauchy yields z<=M+L sqrt((k-1)M). Sum over blocks using the integer M bound: per-dyad remainder <=4R+9P sqrt(k/Delta), as (N/P)H Delta=P. Choosing k=floor(P^.03) yields <=4R+9P^.9825<=13P^.9991. Sum over r-dyads.

For stronger form, Montgomery–Vaughan Theorem 2 at modulus 1 bounds primes in each short block by O(Delta/log Delta)=O(Delta/log P), allowing rounding, since Delta>=P^.065. Use this instead for M, and k=floor(Delta/(log P)^(3+epsilon)), which grows uniformly. Per dyad remainder is O(R/log P+P/(log P)^(2+epsilon/2)). The R sum is geometrically <=2 P^.9991 and O(log P) dyads suffice. PNT proves o(pi(P)). Removed grids are edge-disjoint, not necessarily vertex-disjoint.

## First unsupported estimate / gaps
For each grid, A1=q1v1 and A2=q2v2 are distinct. Its columns are bounded by a triple-prime count r,N-A1*r,N-A2*r in an interval of length Delta. A uniform bound o(Delta/log^(3+epsilon) P) for every such pair would contradict extraction, yielding o(m) actual high edges. But even the ideal dimension-three rate Delta/log³ is larger than the extraction threshold by log^epsilon before local singular factors; ordinary upper sieve is insufficient by itself. No stronger estimate claimed. This explains why per-r-dyad P/log² cannot be summed as though there were finitely many dyads.

## Quantitative gain / next action
Unlike prior common-factor cycle compression, grids now have constant FULL cofactor on two actual q-rows, with near-natural short-interval column count. Need summed bounds exploiting extra arithmetic of coefficient pairs, not a fictitious savings from a standard sieve. Exact rational exponents and finite KST quadratic-root checks passed. Lean/lake unavailable. No paid calls or main/workflow edits. Wall II, Omega and Goldbach remain open.
