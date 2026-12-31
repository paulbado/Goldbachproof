# Mur II — upper sieve uniform for growing prime grids: determinant exclusion and inventory gap

- Author lane ChatGPT sieve; PI Idriss Olivier Bado; 31 Dec 2026, 20 UTC.
- Source main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; #121 growing-grid source 243a8f8b8e0b60e5c09e8dd693b1adaa562c8c90, branch head at cycle start b74d11f22aea960f2602e9b7a8a5db04d1786959.
- Status: proved uniform subpower upper bound for each fixed repeated template; precise quantitative mismatch with the existing pattern inventory. NO Mur II or Goldbach closure. Does not assume PD for actual rows. No calls to paid API, reruns, or edits to main.
- Dependencies: arith19-polylog-prime-grids-20261231.md for necessity, canonical grid and intervals; elementary CRT, Bonferroni, prime reciprocal Mertens estimate. Literature pointer from source note: Tao–Teräväinen, JEMS 27 (2025), Lemma 5.1 pp. 1338–39, https://content.ems.press/assets/public/full-texts/serials/jems/27/4/13625437/online/10.4171-jems-1404.pdf (beta sieve; source note applies only dimension one to rough left candidates). We do NOT apply fixed-dimension constants uniformly in growing dimension. Current proof derives the remainder directly; no dependence on Lemma 5.1 for our upper bound. See appended primary-source audit of this specific lemma; no dependence on its validity for our elementary proof.

## Exact statement and quantifiers

L=log P, r=s=floor(L^(1/3)), k=rs, alpha=.003675, T in {.995,.950,.945}, delta=1−T−alpha. Let integer N even with N<=P^1.67, d<=P^alpha, distinct right primes q'_j in [R,2R) with R<=P^T; distinct offsets h_i in [0,A0], A0=ceil(L^(2s+1)), and gcd(N,d prod_j q'_j)=1. Set F_ij(x)=N−d q'_j(x+h_i). Let I be ANY integer interval of length at most 2U+1, U=P/(dR)>=P^delta. For P sufficiently large uniformly in all listed variables,

  # {x in I : all F_ij(x) positive primes} <= (2U+O(1)) exp(−(1/3+o(1)) k log L).

Here o(1) uniform; no local admissibility hypothesis beyond the explicit gcd is needed (if inadmissible, easier). Equivalent safe bound <= 6U exp(−(1/3+o(1))k log L). The effective lower cutoff for P from this elementary proof is extremely large; no estimate for the finite frontier or Goldbach.

## Proof

Write forms B_l−A_l x, A_l=d q'_j, B_l=N−A_l h_i. A_l!=0; integer cross determinants A_l B_m−A_m B_l nonzero: within a column because offsets differ; across columns because vanishing would imply q'_j divides N, after dividing by d and reducing modulo q'_j. Since h_i<=P^o(1), A_l<=2P^(alpha+1), B_l=O(P^(1.67+o(1))), so every determinant <P^4 eventually. Let Delta be the absolute product of all A_l and determinants over l<m. Then Delta>=1 and log Delta <=5 k^2 L eventually, uniformly. This bound also guards the primes that divide leading coefficients.

Choose y=L^4, z=exp(delta L/(100 k log L)). Eventually y<z and k<y. Sieve only good primes p with y<p<=z and p not dividing Delta. Each forbids EXACTLY k distinct residues of x modulo p because all coefficients invertible and cross determinants nonzero. With mu=sum_good k/p, the Mertens prime reciprocal estimate gives

  mu=k(log log z−log log y+O(1))−O(k^3 L/(y log y))
    =(1/3+o(1)) k log L.

Indeed # prime divisors of Delta greater than y <= log Delta/log y, and k^3 L/(y log y) = O(1/(L log L)); log log z=(1/3)log L−log log L+O_delta(1), log log y=log log L+log 4. Thus large collision singular-series factors cannot spoil this restricted sieve. We intentionally discard all smaller primes, not assert their admissibility or approximate their actual singular series.

Let J=2ceil(5 mu). For any anchor, upper Bonferroni truncated at even J bounds the indicator of avoiding all good residues by sum through |S|<=J of (−1)^|S| times intersection indicators. By CRT a subset S forbids jointly k^|S| residues mod prod S, so count in I differs from |I| k^|S|/prod S by at most k^|S|. Let t_j=sum_{|S|=j} prod_{p in S} (k/p). t_j<=mu^j/j!; full alternating sum prod_good (1−k/p)<=exp(−mu); the truncation differs by at most sum_{j>J} mu^j/j! <=2(e mu/(J+1))^(J+1) <=exp(−2mu) eventually (J+1>=10mu). Total absolute CRT errors <=(J+1)(1+kz)^J. Eventually J<=11 k log L; log(error bound)<=.11 delta L+o(L)<delta L/2. If F_l equals a good sieving prime, the prime-anchor survives despite failing avoidance, but each such exceptional x is counted by one (l,p) and each form injective, at most kz=P^o(1) anchors. Thus prime-anchor count <=|I| (exp(−mu)+exp(−2mu))+P^(delta/2)+kz. Since U>=P^delta and mu=o(L), additive errors absorb into O(U exp(−2mu)), proving stated upper. All constants independent of moving N,d, q', offsets. Positivity not used for residues; only to interpret prime exceptions.

## Why this does not close #121

The grid packing yields at least c P/(k L) edge-disjoint grids for some c>0 under inherited hypotheses. Its current inventory upper is P^(T+alpha)(B0+1)^(s−1)(A0+1)^(r−1) with B0=ceil(L^3), hence the unconditional guarantee from that pigeonhole is at least c P^delta/(k L (B0+1)^(s−1)(A0+1)^(r−1)) = P^delta exp(−(2+o(1))k log L). At T=.950 delta=.046325. Even the smallest possible interval scale U≈P^delta gives our upper P^delta exp(−(1/3+o(1))k log L), separated in the WRONG direction by exp((5/3+o(1))k log L), and general U can be polynomially larger. A count with growing dimension is therefore a genuine saving, not a contradiction. This only diagnoses this proof/inventory combination; no lower-bound construction of saturated rows and no impossibility result for all sieves.

First remaining lock: obtain an upper count conditional on canonical marks/roughness and joint pattern frequencies, or a substantially different inventory/sampling argument, not merely an iteration of generic fixed-template sieves. Direct beta-sieve substitution without controlling dimension is not justified. Increasing k to order L/log L also breaks the present z>>L^4 construction.

## Numerical diagnostic (executed)

Checked 50 toy even N=2000,...,2098, d=1, h=(0,2,6), q'=(31,37,41): across all primes p<=101, 542 instances passing determinant and leading coefficient conditions had exactly k distinct forbidden residues. For each N and x=0,...,99 verified avoidance count <= degree-two Bonferroni sum over p=11,13,17,19,23, including collisions. These are toy identities only, not tests of asymptotic threshold or actual saturation. Lean/lake not installed; no formalization claimed.

Reproduction (Python):
```python
from math import isqrt
ps=[p for p in range(2,102) if all(p%t for t in range(2,isqrt(p)+1))]
good_cases=0
for N in range(2000,2100,2):
    f=[(b,N-b*h) for h in [0,2,6] for b in [31,37,41]]
    for p in ps:
        if all(a%p for a,b in f) and all((a*e-c*b)%p for i,(a,b) in enumerate(f) for c,e in f[i+1:]):
            roots={x for x in range(p) if any((b-a*x)%p==0 for a,b in f)}
            assert len(roots)==len(f)
            good_cases+=1
    hit=[sum(any((b-a*x)%p==0 for a,b in f) for p in [11,13,17,19,23]) for x in range(100)]
    assert sum(n==0 for n in hit)<=sum(1-n+n*(n-1)//2 for n in hit)
assert good_cases==542
```

## Primary literature audit (same cycle, after first commit)

Opened the actual Tao–Teräväinen primary PDF, p.1338, Lemma 5.1, Eq.(5.1) and (5.2), https://content.ems.press/assets/public/full-texts/serials/jems/27/4/13625437/online/10.4171-jems-1404.pdf#page=18 . Its dimension parameter kappa>0 and cutoff z>=2 require D>=z^(2^(kappa+1)); axiom product_{w<=p<z}(1-g(p))^-1 <= K(log z/log w)^kappa (2<=w<=z); divisor counts Xg(d)+r_d for d<=D dividing the primorial. Relative error O(exp(9 kappa - log D/log z) K^10), additive error O(sum |r_d|). Source attributes proof to [11, Thm 6.9]. Proposition 5.2 in the same section explicitly assumes pairwise linearly independent linear coefficient vectors, impossible for our nonzero one-dimensional slopes; its constants may also depend on number of forms.

Dictionary: index the squarefree divisibility sequence by product of F_ij(x); X=|I|, g(p)=k/p for selected primes and 0 for the rest (equivalently sieve selected prime set only), CRT errors <=k^omega(d) for selected d. Direct substitution kappa=k=L^(2/3)(1+o(1)) in the lemma with any polynomial cutoff D<=P^C is **impossible** even for z>=2: log D>=2^(k+1) log 2≫L. Using smaller kappa trades this obstruction for a large K: at w=y, product over selected primes >=exp(mu), so log K>=mu−kappa(log log z−log log y). Under polynomial D the precondition forces kappa=O(log L); in our z range log K>=mu−O((log L)^2)=(1/3+o(1))k log L. Thus relative error control demands log D/log z on the scale k log L unless an improved axiom is obtained. This does not forbid a smaller-dimension large-K implementation, but explains why a naive dimensional transplant of Lemma 5.1/Prop.5.2 is not a closure. The direct Bonferroni calculation above needs no such precondition.
