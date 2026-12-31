# Lemma Ω: positive sub-threshold high-pair mass

- **Author (lane):** ChatGPT coordinator for PI Idriss Olivier Bado.
- **Date:** 2026-12-31 UTC.
- **Base:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; research a34197046a248dc80f67abe679416f5fb7d208c0.
- **Task:** issue #1 / Ω / discriminator at end of a341970.
- **Status:** proved limiting partition countermodel, not an arithmetic refutation.
- **Dependencies:** 919c5493060d11137aaa5b6a784070420e7f9a5d (PD factorial identity), a341970 (marked transfer), 8cdaa30 (balanced bound). Only actual BV simplex sum<1/2 required, not incidental sum<K−1 identity.
- **Reference:** Bharadwaj–Rodgers, Large prime factors of well-distributed sequences, DOI 10.4153/S0008439526101982, §1.1, Lemma 8 and Eqs. (6)–(7); no fixed-sequence theorem imported for moving N.

## Statement
For K in [5/3,42/25], a full partition law satisfies the previous BV factorial, high-single, high-pair and marked envelopes of a341970 and has expected high log K−1/2, yet probability of two high marks both <K−1 exceeds .02181818, and exceeds .00074 in s∈[1.295,1.414]. All parts ≤1, at most two >1/2.

## Proof
Law A is the old PD law, with relative single density 1 below K−1 and 1/(2−K) otherwise, relative pair cap 21/4, sum-density cap 35/16.
Law B: T uniform [.55,.65] (density g=10 there), PD stick of mass C=K−T∈[61/60,1.13]. If one stick mark >1 or two stick marks >.5 (disjoint cases), replace all high parts including T by a random pair u,t with same sum S: u uniform [S−1,S/2], t=S−u. Here 1.55<S≤1.68, split length≥.16. Otherwise no edit. All resulting high marks are in (.5,1], at most two. Equalities of parts have probability zero. All small parts unchanged, so full factorial densities on sum<.5 are 1/prod x_i. Expected small log .5 by monotone convergence, hence high log K−.5. Mix A and B with weights 11/20 and 9/20.

### Pair and cofactor constraints

Unedited sorted high-pair density in B is ≤[u g(u)+t g(t)]/(ut). Relative cap ≤13 when both coordinates in T interval, otherwise ≤6.5. If s=u+t>1.55 only one can belong to T interval.

Conditional on T, the S-density in replacement case (i) is 1/v≤1 for v=S−T>1 (no other high stick part). In case (ii) the unordered sum W=S−T of two high stick marks lies in (1,C) and has density
    integral_(.5)^(W/2) dx/[x(W−x)] ≤2(W−1)≤.26.
Use the factorial formula on sorted marks; no extra factor two. Thus together the S-density is ≤1.26 after integrating T. Splitting gives absolute pair density ≤1.26/.16=63/8 (Jacobian (u,t)↔(u,S) equals 1 in absolute value). Relative cap ≤(63/8)*(K/2)^2≤5.5566, supported s>1.55. Adding the unedited cap there gives ≤6.5+5.5566<13, and elsewhere ≤13. The mixed relative cap is (11/20)*(21/4)+(9/20)*13=699/80=8.7375<10000/799.

Unedited pair product density ≤2 by integrating g(T)/(s−T) with s−T>.5. Replacement contributes ≤1.26, so mixed product density ≤(11/20)*(35/16)+(9/20)*3.26<2.671, below switched BV envelope 2/(s+.5−K)≥4 on K−.5<s<K.

For an unedited pair T,v use the joint PD factorial density for v and further marks. The no-edit restriction only reduces the UNRESTRICTED joint density (pair density times 1_(sum b_i<w)/prod b_i, w=K−s). For w<.5 the no-edit condition is automatic. In replacement case (i) or (ii), given T and the original high stick mark(s), the residual law is PD(w) by the same joint-factorial formula; w<.13, so no further high factors. Independent splitting given S preserves this law. Hence joint marked density of mixture has relative upper 699/80 for any fixed number of residual low marks. For s>K−.5 the conditional cofactor shape is exactly PD(w) (bounded factorial-count generating polynomials above positive cutoffs determine it, as in 919c549). This implies domination for every nonnegative cofactor-shape test covered by the switched BV envelope. The new balanced aggregate cap E(K−s)−1.9683 on [1.295,1.364] is >8.16, so also holds.

### Single constraints

Before edits relative high-single B density ≤x g(x)+1. Deletion only reduces it. Added replacement singles have absolute density ≤(63/8)(1.68−1.55)=819/800=1.02375: at fixed x integrate S, the roles u=x and t=x correspond to disjoint S intervals above/below 2x. Same bound for relative density since x≤1. On [.55,.65], A's relative density is 1; mixed ≤11/20+(9/20)(7.5+1.02375)=4.3856875<40/9≤2/(1−x). Off that band mixed ≤(11/20)(25/8)+(9/20)(1+1.02375)<4≤2/(1−x). Both <36/7≤12/(5−K−2x), as required.

### Positive mass below K−1

In B choose T∈[.57,.65], v∈[.62,.66] a stick mark. Then s≥1.19>K−.5, remainder ≤.49, and both marks <2/3≤K−1. At most one such stick mark, no replacement. Conditional probability equals first factorial integral log(33/31), since v<C always. Mixture probability ≥(9/20)(.08/.10)log(33/31)>(9/25)(2/33)=6/275 by log(b/a)>(b−a)/b. With T∈[.64,.65], v∈[.655,.666], s∈[1.295,1.316] and both below K−1: mixture probability >(9/20)(.01/.10)(.011/.666)=33/44400. Exact uniform lower bounds.

## Gaps
The earlier incidental factorial identity on sum<K−1 is NOT asserted for the new law; only actual BV sum<.5. No common arithmetic prime labels, low-product CRT or all extra deficit/conditional constraints are asserted. The old suggestion that positive sub-threshold pair mass separates the SPECIFIC old law is true; it does not separate this interface. A sufficiently large quantitative lower bound or a coupled condition may still help. New constraints from other concurrent lanes are not assessed here. Ω and Goldbach remain open.

## Quantitative obstruction and next action
Second full partition saturation witness with >2.18% sub-threshold-pair rows and >0.074% in the I slab, rather than zero. Seek arithmetic constraints or stronger coupled lower bounds. Separate Wall II first unsupported estimate V_(16,rest)^+≤.296 unchanged. Companion exact Fraction checks; no Lean/lake, main edits, paid calls or reruns.
