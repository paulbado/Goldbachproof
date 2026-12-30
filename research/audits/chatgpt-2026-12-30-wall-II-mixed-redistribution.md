# Wall II: adaptive diffuse redistribution survives the *previous three* MIX rectangles jointly with BV

- **Author / lane:** ChatGPT for PI Idriss Olivier Bado, combinatorial/referee synthesis.
- **Date:** 2026-12-30 UTC, 22:07 cycle.
- **Base:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; source sprint ccec1f211376527ca3217c7f5e9034e735f60140; PR #121 4061d4d570f9a741e49938c3ba5c45f67f9ff771; #154 Addenda 8,13,16; issue #1.
- **Status:** exact rational density certificate, conditional transfer to inherited residue-preserving donor surgery. Not genuine divisibility, arithmetic counterexample, global cost improvement or Goldbach closure. Applies ONLY to the three MIX rectangles on source sprint commit, not the contemporaneous new polygon extension.
- **Dependencies:** 3c2f248 (donor surgery §§1–4), 4e5b206 (typical core cells), 06834b7 (BV slab), bff8da6 (asymmetric cap), #154 comments 8197521679, 8202138357 (Claude reviews 8c6b40e, a3aa596); previous MIX proposal eqs. (1)–(6). Inherited Burgess prime modulus bound arbitrary fixed r (Trevino, intro pp.1–2, https://campus.lakeforest.edu/trevino/Burgess.pdf), PNT/Mertens and exponential concentration.

## Statement and exact proof certificate
At K0=log_P N0=5/3+o(1), m=pi(P)-1, L=log P, p previous prime, Delta=log 2/L, use sorted high-prime exponents u<t=s-u. Unordered pair density normalized by m. Define g on the rectangles below, *trimming each nonzero cell on all four sides by e=10^-6*; g=0 elsewhere.

| u / s | 1.295–1.315 | 1.315–1.335 | 1.335–1.350 | 1.350–1.365 | 1.365–1.380 | 1.380–1.397 | 1.397–1.414 |
|---|---:|---:|---:|---:|---:|---:|---:|
| .501–.545 |30|56|55|54|53|52|45|
| .545–.580 |48|55|54|53|52|33|47|
| .580–.610 |26|25|25|53|52|51|49|
| .610–.627 |34|55|54|52|51|50|49|
| .627–.640 |56|55|53|24|23|23|22|
| .640–.647 |56|55|53|24|23|23|22|
| .647–.665 |0|0|53|24|23|23|22|
| .665–.680 |0|0|0|0|51|50|22|
| .680–.690 |0|0|0|0|0|50|22|

Companion .py checks with Fraction:
- f=integral g=.869705448660, less than old .875.
- integral s g=2951042976267/2500000000000=1.1804171905068; exceeds 7/6 by 103128928801/7500000000000>.0137505.
- For a trimmed cell [a,b] x [c,d], density h, worst local ratio <=1+h b(d-b) since 2b<c; the 1 charges original typical-field upper ratio (3c2f248 eq. (5)), not a lower bound. Maximum <=25.483529863<26; on all cells intersecting previous MIX rectangles, strictly below 2000/159. Third rectangle begins at u=.628; charge cap conservatively to whole .627–.640 row in that column. Old bff8da6 lambda<1+K0-2s<=23/300+o(1), so 2/lambda>=600/23+o(1)>26 where applicable. Prior stronger low-strip caps end below 1.295.
- The first/second exponent bands now overlap, so check their SUM marginal M(x)=integral g(x,s)ds+integral g(u,u+x)du. Cell contribution is h(d-c) 1_[a,b](x) + h max(0,min(b,d-x)-max(a,c-x)). Piecewise affine, with knots a,b,c-a,c-b,d-a,d-b; check both one-sided values at every knot. Maximum 5.81731, plus original aligned 1/x<=1/.501 gives <7.813318<8, meeting MV/H++ envelopes.
- Original typical unordered core product density <=rho(s)=log(2s-1)/s<3/5 on support via log(1+x)<=x. On each column ending at d, minimum BV envelope is 2/(d+1/2-5/3)+o(1). Charge all trimmed u widths times entries and original 3/5, giving exact minimum margin 9451361/69100000>.13677. This is full measure domination; bounded density, uniform cell errors and O(Delta) lower-edge/actual exponent differences give uniform endpoint error o(1). Outside insertion support at N0 retain or decrease original BV field. Fixed nonnegative continuous tests follow by approximation. Margins persist K0=5/3+o(1).
- .5<u<t<.93, s>1.29, s<K0-.2 with positive fixed margins. Inserted pairs do not touch low strip or final incomplete dyad.

## Transfer to donor surgery (inherited arithmetic inputs explicitly required)
Choose the same previous-prime-rank-eligible typical N0 in [1.01X,1.04X], X=P^(5/3) as 3c2f248 and #154 Addendum 8. More than .94m eligible rows after excluding low pairs, incomplete marks, residue zero and donor-abundance exceptions. Residues mod p distinct. For each eligible dyad cell entirely inside a trimmed rectangle, use donor q r v as §2 of 3c2f248: q,r in the respective lower fixed-multiple prime subintervals, v odd in (1.15V,1.4V], V=X/(Q_i Q_j). Distinct dyads WITHIN each cell follow from strict t>u, even though union of first and second bands overlaps. Donors have exactly two high factors since cofactor exponent <=5/3-1.295<.5; sorted type unique. Minimum cofactor exponent >.252, and inherited Burgess r=250, epsilon=10^-6 saving .252/250-251/(4*250^2)-10^-6=3*10^-6>2*10^-6. The same multiplicative Parseval and Markov gives >=c X/(p L^2) donors in every needed cell for all but o(m) target residues, simultaneously over O(L^2) cells. Different residues have disjoint pools; donor height [1.15X,1.694X] disjoint from targets.

Choose floor(f*m) surviving targets. Independently choose cells with probability proportional to h Delta^2, normalized by f+o(1), and choose donor uniformly in its residue-specific pool. Jacobian (u,t)->(u,s) is 1. Each nonzero eligible cell has probability Theta(Delta^2); by same exponential-moment concentration §4, counts simultaneously m Delta^2(h+o(1)), and high-log moment above plus o(1). Uniform dyad-marginal Riemann bounds follow from explicit piecewise-affine formula (boundary exclusions only decrease totals) and marginal concentration. Thus all checked margins persist. Use only cells whose entire exponent boxes are contained in trimmed rectangles to avoid boundary leakage.

For every other height, shifted prime label overlap R(N-N0)=o(m) uniformly for nonzero shifts <=P (§3), expected insertion in a cell O(R Delta^2); same exponential-tail union bound gives simultaneous o(m Delta^2) cell increments and o(m Delta) dyad increments. At donor windows the inherited rich-pool bound and distinct residues give O(P^(1/2)) changed donor rows in ANY length-P interval, each at most six ordered pairs, hence o(m Delta^2) per full cell. No incomplete dyad changes. This gives cap and measure preservation off N0 conditional on genuine inequalities. As in original surgery, <=m transpositions, same separation and residue multisets imply prior-residue mean, low-strip and height energy preservation. One deterministic assignment exists by simultaneous positive-probability events. Injected product <=1.21 P^1.414 fits smaller targets; removed product fits larger donor. **Moved marks need not divide new positions.** Thus this is a relaxed witness only. Inserted ordered mass 2f, total reciprocal model <=.49, hence inherited grouped Cauchy lower bound (2f-.49)^2/.49>3.18577+o(1) in affected unclipped groups; not a genuine arithmetic lower bound. Joint deficit constraints not checked.

## First unsupported estimate and next step
A stronger caps union may defeat this field; the new contemporaneous polygon estimate must be tested separately. Do not rerun the excluded old uniform field without such a quantitative change. The signed pointwise V_(16,rest)^+(N)<=.296 at S=1.10, delta=1/3000, or genuine alternative bound, remains unproved. The exact certificate is not a Lean proof (Lean/lake unavailable). Numerical optimization found entries; Fraction validates without floating feasibility. Coverage: BV measure and local hybrid LS caps are distinct from reflected Hughes and Lemma Omega; donor geometry exploits row constraints but loses divisibility; independent joint-deficit lane studies residual/common-bin constraints.

## Review of campaign
Main 715bb7a, sprint ccec1f2, #121 4061d4d at cycle start; issue #1 and scientific PR comments unchanged. PM sprint 52826546130 artifact 18273780470 unchanged; AM+PM reviewed previously: six calls, 210814 tokens, USD 3.371804 estimated (not invoice/balance), no observed new error. No external paid call/rerun, workflow/cap/main modification/merge. Overall cost 3.244 (3.121 conditional), proposed F=3.008 and budget 7/6 unchanged; Goldbach open.
