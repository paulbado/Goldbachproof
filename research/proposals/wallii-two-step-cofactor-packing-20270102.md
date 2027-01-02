# Mur II — exact two-step cofactor packing across roots

- **Author/lane:** ChatGPT coordinator / Lean-first; PI Idriss Olivier Bado.
- **Date:** 2027-01-02 UTC, 06 cycle.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; #121 source 94618112561936b4662fad04e4d80754df4493e7.
- **Task:** issue #1, pointwise cross-root concentration of actual high-label paths.
- **Status:** proved elementary integer lemmas in paper; Lean module submitted for compilation (not yet certified at initial commit). No saturation theorem or M2/M3 analytic closure.
- **Assumptions:** P prime, N even, P^5/3 <= N <= P^1.68, P>64 for the size consequences; no prime distribution input except PNT when interpreting o(pi(P)). For the abstract integer lemmas only the displayed inequalities are needed.
- **Dependencies:** preceding terminal-child-gcd note; M23RoughCollision.terminal_interval_unique (audited standard axioms at 9461811); elementary divisor bound with explicit C_e from terminal-child-gcd note (Tao 254A Notes 1 §3 Lemma 30, proof https://terrytao.wordpress.com/2014/11/23/254a-notes-1-elementary-multiplicative-number-theory/). Distinct from earlier directed cycle/template results (which constrain repeated labels or alternating residuals, not all directed two-step paths).

## Statement

For i,q,s actual odd prime labels <=P with q,s>sqrt(P), let i -> q -> s mean q | N-i, s | N-q. Write a=(N-i)/q and b=(N-q)/s. These are positive integers. Then each of the following three projections is injective on ALL ordered two-edge paths, including across roots and without any exceptional rows:

  (i,q,s) -> (a,b),    (i,q,s) -> (a,s),    (i,q,s) -> (ab,s).

For the last projection P<N alone suffices. The first two follow if ab>P and as>P respectively; these hold uniformly for P>64 in the stated Wall II band. Thus if A,B,C,U are arbitrary sets of positive integers, the path masses with (a,b) in A×B, (a,s) in A×U, (ab,s) in C×U are at most |A||B|, |A||U|, |C||U|. More sharply total paths with ab in C are at most sum_{n in C} tau(n), and paths to fixed sink s with a in A are at most |A|. These statements hold for any subset of actual paths, even adaptively chosen at N.

## Proof

From aq+i=N and bs+q=N,

  i = N(1-a)+ab s.                                               (1)

If a,b agree on two paths then i-j=ab(s-t). Since |i-j|<=P<ab, s=t and then q=r and i=j. If a,s agree then q-r=s(c-b), so j-i=a(q-r)=as(c-b). The condition as>P forces c=b, then q=r and i=j. Finally if A=ab=cd and s agrees, i-j=N(c-a), hence P<N forces a=c, then b=d (a>0), then q=r and i=j. These arguments require neither coprimality with N nor exclusion of self-loops.

For actual high labels a,b >= (N-P)/P >= P^(2/3)/2. Hence ab >= P^(4/3)/4 > P, as >= P^(7/6)/2 > P. Upper bound ab < N²/P <= P^2.36. The first injectivity implies at most tau(n) paths of product n since each positive divisor a gives at most one path with b=n/a. For any fixed zeta>0, tau(n)<=C_(zeta/3) P^zeta with explicit C_e from the referenced elementary divisor argument: n<P³. Consequently if a set of cofactor products C has size O(P^(1-delta)), delta>0, paths it carries are O_delta(P^(1-delta/2))=o(pi(P)) uniformly at every height (take zeta=delta/2). Any family of >=c*pi(P) paths with fixed c>0 needs P^(1-o(1)) distinct products; this excludes collapse onto a subpower-size collection of common products even when paths end at different sinks. This restriction is independent of the earlier same-root tree injectivity result.

The dyadic sink arithmetic lemma also recorded in Lean: z<=4x and z² x<=4y² imply z³<=16 y² (multiply first by z²), supporting specialist's cross-root bound. It is the scalar optimization only, not formalization of the analytic or combinatorial sums.

## Numerical diagnostics

Companion Python script enumerated 32,403 actual paths in 105 randomly sampled even heights at 7 prime endpoints 101..20011 (lower height exact integer). All three injections and size conditions hold in the sample. Product projection alone is NOT injective: 15 repeated products across distinct sinks. Witness P=101,N=2252, ab=9009, paths (i,q,s,a,b)=(19,29,19,77,117) and (29,19,29,117,77). This is an explicit obstruction to removing the terminal label from the third projection without a divisor multiplicity factor. No finite check proves an infinite claim.

## First unsupported estimate / quantitative gain / next

Cross-root packing now rules out concentration on o(P) powersaving-size cofactor product support, or many paths in rectangles with product of side cardinalities o(pi(P)); no hypothesis of random high graphs. To obtain a Wall II contradiction, need a saturation-dependent restriction forcing this limited support (or a larger independent lower bound than the exact packing capacity). Nothing here implies such concentration merely from BadFamily. Need further bounds on product distribution or joint sink deficits. No paid call, workflow rerun/change, main edit. Lean proof source has no placeholders or axioms; actual CI and axiom output to be checked separately.
