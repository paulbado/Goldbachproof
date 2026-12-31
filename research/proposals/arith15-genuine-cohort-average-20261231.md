# Mur II — actual marked-double cycle packing is abundant without saturation

- **Author (lane):** ChatGPT arithmetic/combinatorics for PI Idriss Olivier Bado.
- **Date:** 2026-12-31 UTC 15:14.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; #121 at start 928c4c89bade6d8b8fa6cd81457f221982afc153; issue #1 discussion through 8254188506.
- **Task ID:** #1 / #121 / arithmetic inverse of forced marked exact-double cohort.
- **Status:** proved obstruction to the proposed **saturation-free** packing upper bound <.004m; actual prime-label cohort, not a PD or LP field. No claim about simultaneous saturation.
- **Assumptions:** elementary integer counting; Mertens reciprocal-prime sum (Montgomery–Vaughan, *Multiplicative Number Theory I*, Theorem 2.7(d), p.50 and its proof p.51, https://ndl.ethernet.edu.et/bitstream/123456789/23715/1/Hugh%20L.%20Montgomery.pdf, source opened and checked); Chebyshev lower estimate (same book Corollary 2.6), sufficient for packing remainder o(m). No PNT in short intervals, no BV/BT, no probabilistic model.
- **Dependencies:** 6fbbfa2ad9bfcd6ffcb05c3267d58e8a523a86e5 (forced cohort and lifted balance/girth argument), 928c4c89 (first unsupported estimate); checker dad289d253a7a68398ed1a1ff802684eeaad9cee. The geometric part is rederived for the present non-saturation hypotheses.

## Statement

For every prime P sufficiently large put X=P^(5/3), m=pi(P)-1, E_P={even N: X≤N≤2X}. For each genuine odd-prime label ell≤P let D be product of all distinct prime factors q in (sqrt(P),P] of N−ell, v=(N−ell)/D, w=log_P v. Let Q(N) be the fraction of labels with exactly two high primes q<r, .0004≤w≤.145, max(log_P q,log_P r)≤.9971 and largest prime factor p of v satisfying p>v^(1/3). These are precisely the restrictions of 6fbbfa2 (without its saturation and b hypotheses).

Then

    liminf_{P→∞ along primes} (1/|E_P|) Σ_{N∈E_P} Q(N) > .0281.

The same lower bound holds for the averaged fraction of edges covered by an edge-disjoint packing of balanced lifted cycles of length ≤12, in the sense of 6fbbfa2: graph with left vertex (q,p) and right vertex r, residual d=v/p. In particular the liminf fraction of even heights in E_P admitting a packing covering strictly more than .004 m edges is >.024. The cap <.004m uniformly in N is therefore false if imposed independently of saturation. This does NOT refute a cap conditional on the simultaneous saturation constraints B≥K−.5−o(1), limsup b≤.31.

## Proof or derivation

### 1. A positive genuine integer-density box union

Write u=log_P q, t=log_P r. Use grid boxes (i/200,(i+1)/200]×(j/200,(j+1)/200] for integers i≥100, j>i, j+1≤199, (i+j)/200≥61/40=1.525, (i+j+2)/200≤333/200=1.665. There are 1060 boxes, disjoint. In every such box q,r are distinct odd primes >sqrt(P), q<r≤P^.995. Set V=X/(qr), so uniformly P^(1/600)≤V≤P^(17/120).

Count odd integers v in [V,(2X−P)/(qr)) having a prime p in (V^.51,V^.99]. For large P, p>sqrt(2V), so two distinct p cannot divide the same v and p is the unique largest prime factor of v. For each p the number of odd multiples of p in the stated interval is

    ((1−P/X)V)/(2p) + O(1),

with absolute O(1), since the interval length is (1−P/X)V. Summing over p, the total is

    (V/2)(log(.99/.51) + o(1)),

uniform in q,r: Mertens' theorem yields Σ_{V^.51<p≤V^.99} 1/p = log(.99/.51)+O(1/log V), and the elementary number of possible p is ≤V^.99, an O(V^(-.01)) relative error, uniform because V≥P^(1/600). The omitted P/X part is o(1). This proof needs only reciprocal-prime Mertens, not distribution of primes in short intervals. The factor 1/2 is for odd v.

Every resulting n=qrv lies in [X,2X−P), and v<2P^(17/120)<P^.145 eventually. It has exactly two distinct high prime factors, since all factors of v <sqrt(P). Also v≥P^(1/600)>P^.0004, and p>sqrt(v)>v^(1/3). Hence n determines q,r,v,p uniquely, no overcount between boxes or p. Let A_P be the set of these *actual odd integers* n. We obtain

    (2/X)|A_P| = (log(.99/.51)+o(1)) Σ_{q,r in box union} 1/(qr).

Another application of Mertens, now on the finitely many fixed q,r boxes, gives limiting geometric mass

    G = Σ_{(i,j)} log((i+1)/i) log((j+1)/j)
      ≥ Σ_{(i,j)} 1/((i+1)(j+1)) > .0426199.

The integral lower bound log((i+1)/i)≥1/(i+1) is elementary. For log(.99/.51)=log(33/17), atanh series gives lower bound 2(z+z³/3+z⁵/5) with z=8/25, exceeding .66. The exact rational certificate gives .66 times the rational sum = .028129177715158... > .0281. Thus liminf (2/X)|A_P|>.0281 (strict slack in the rational certificate).

### 2. Transfer to genuine prime labels at even heights

For each actual n∈A_P and each odd prime ell≤P, N=n+ell is even, X≤N≤2X and n=N−ell. Thus at (N,ell) the genuine row lies in Q(N). The map (n,ell)→(N,ell) is injective. There are exactly m labels per n. Hence

    Σ_{N∈E_P} m Q(N) ≥ m |A_P|,
    (1/|E_P|)Σ Q(N) ≥ |A_P|/|E_P| = (2/X)|A_P|(1+o(1)).

No independence, no claim that all the labels at a fixed N are in a specified residue class. No finite prime-distribution statement for the moving reflected target.

### 3. Actual balanced cycle packing, without saturation

For such N we have K=log_P N∈[5/3,5/3+log_P2]⊂[5/3,1.67] eventually. In the full Q(N) cohort, d=v/p<v^(2/3)≤P^(29/300). The graph with left (q,p) and right r is simple: qr>P so any pair q,r fixes at most one ell, hence at most one edge. On a simple cycle of length 2j≤12 the two matchings use the same product M of qp and r, giving residual products U,V. Each factor N−ell is in [N−P,N], so

    |U−V| ≤ [1−(1−P/N)^j] max(U,V)
            ≤ j P/N * P^(29j/300) ≤ 6 P^(-13/150)<1

for P≥6^12. Residual products are integers, hence equal. Both v and d products balance since the p factors match on the left.

For each dyad R≤r<2R, let L,M_R be counts of left/right vertices of any surviving subgraph. Left labels qp inject into integers ≤N/R (q high, p low), M_R≤2R and L M_R≤2N. Also r≥sqrt(qr)=sqrt((N−ell)/v)≥.5 P^((K−.145)/2); hence R≥.25 P^((K−.145)/2), giving L≤4P^(.9075)≤4P^.91. And M_R≤2P^.9971. These estimates need only K≤1.67, no saturation. If subgraph has no cycle ≤12, prune low degrees and count nonbacktracking paths of length six from one left vertex: if z edges >8(L+M_R), after pruning to left degrees ≥z/(4L) and right ≥z/(4M_R), each path has at least z/(8L) or z/(8M_R) choices on alternating steps; distinct length-six paths have distinct left endpoints. Thus z≤8 sqrt(L M_R) L^(1/6); together z≤8(L+M_R+sqrt(L M_R)L^(1/6))≤64P^.9971 (since K/2+.91/6≤.986667). This is the same elementary Moore bound as in 6fbbfa2, with its non-saturation range made explicit. Compare Hoory, JCTB 86 (2002), pp.215–220, Thm 1, but no regularity hypotheses from that theorem are imported.

Greedily delete simple cycles of length ≤12 until none remains, inside each dyad. All deleted cycles balance exactly and are edge-disjoint. Total uncovered edges ≤64P^.9971(1+floor(log_2 P))=o(m) by Chebyshev, uniformly over E_P. Denote packed fraction by Q_pack(N)≤Q(N)≤1. We have Q_pack(N)≥Q(N)−o(1). Averaging and using 0≤Q_pack≤1, the fraction of heights with Q_pack>.004 is at least (mean Q_pack−.004)/(1−.004) in the limit inferior; .0281 gives >.024. This is a theorem of actual positive-density arithmetic realization across even heights, not merely a synthetic spacetime field. In particular the generic standalone packing cap needed in the previous note cannot hold globally.

## First unsupported estimate / gaps

A packing bound <.004m may still be possible **under the joint near-saturation restrictions** from 85f8ebc and 6fbbfa2. We have not shown any of the many packed heights to be saturated; average abundance alone does not imply near-saturation. Thus the necessary condition forced by saturation is not itself an obstruction. Any useful upper cap must distinguish the saturated distribution from these many genuine unspecific heights, e.g. couple cycle measures to the exact common deficits D_w,D_tail,D_H, rather than asserting generic arithmetic rarity. No stronger pointwise Goldbach estimate from this proof.

## Quantitative gain (or quantified obstruction)

The previous .004m target is separated from a genuine height-average packing mass >.0281m by a factor >7. This excludes a substantial class of potential uniform arithmetic proofs, even though it gives no lower bound for each N. Companion script dad289d253a7a68398ed1a1ff802684eeaad9cee verifies the 1060 rational boxes and strict constants; finite exact arithmetic verifies injection of full sqrt(v)-marked grid integers at P=503,1009,2003,3001 and the prime-label reversal sum. At P=2003, N=350350 has 32/303≈.10561 grid fraction; at P=3001, N=647570 has 44/430≈.10233. The stricter analytic p-window was empty at these modest P, so finite checks of the enlarged grid are only arithmetic diagnostics, not evidence of the stated asymptotic or of finite cycle packing. Lean executable unavailable.

## Next action

Seek a saturation-coupled cycle-weight estimate rather than a saturation-free bound, or abandon this sector as an exclusion target. The same reversal idea with local mean intervals could use Guth–Maynard but requires new moving-product control at interval length P (not used here). No paid API or rerun, no main/workflow merge or modification. Mur II, Lemma Ω, Goldbach open.
