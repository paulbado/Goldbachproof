# Mur II. The .492 gap holds for every step

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, uniform deterministic progressions, low moduli
- **Status:** proposed proof for audit. A run-length bound, with no individual-height exclusion or numerical P0.
- **Assumptions:** those of the [short-steps note](https://github.com/paulbado/Goldbachproof/blob/dd251e5108a0b0f3505552d0c48b35d9c3b84074/research/proposals/chatgpt-2026-12-23-short-steps.md). Dirichlet approximation by pigeonhole. The prime exponential sum bound (3) is derived in that note.
- **Dependencies:** short-steps §§1,2,4,5, including the restricted Selberg square, the [#77 §1](https://github.com/paulbado/Goldbachproof/blob/638990b3e0fb23d77a4887353e685fc28301f0c3/research/proposals/chatgpt-2026-12-23-prime-grid.md) switched tail and the rational budget in short-steps.py. No use of a result on generic height sets or AP2.

## Statement

Fix 0<epsilon<1/3. For every sufficiently large prime P and **every** progression N_i=n+iD of H>=ceil(P^.492) even integers in [P^(5/3),P^(2-epsilon)] with any positive even step D,

    (1/H) sum_i V(N_i) >= .0014 P/log P,                               (1)

where V(N) counts odd prime labels l<=P for which N-l has a prime factor strictly above P. In particular no progression of this length in the band can consist entirely of heights with V(N)<.0014 P/log P. The bound gives at least .00035 H terms with V(N)>=.0007 P/log P. For a step near P the existing .329 exponent at a smaller witness threshold remains stronger.

## Proof or derivation

It suffices to prove the low prime log-mass cutoff a=.692 at h=.492 uniformly in D. The proof of short-steps §§4–5 already treats the full range of steps D<=P² at these parameters. In particular it is essential there to remove the zero determinant by smoothing the label with a restriction on the gcd of the sieve indices. This note treats a different determinant involving a rational approximation to a **prime-label frequency**.

Fix 0<s<.001, xi=s/10, L=log P. Use the notation of short-steps §§1–2, in particular G(x)=sum_(odd prime l<=P) e(-l x) and H comparable to P^h after partitioning. Use the smooth majorant on the height variable in (2) there. It reduces each clipped dyad Q<q<=2Q through P^(.692-s), q not dividing D, to the signed residues

    1<=|y|<=q P^xi/H,     Dr=mq+y,     1<=r<q.

For each q,y there is just one r. In particular q>=P^(h-xi). The model and the removal of prime divisors of D are unchanged since D<=P². We have to save a fixed power against P in

    (L/Q) sum_(q,y) |G(r/q)|.                                         (2)

Take T=ceil(P^.6) and approximate r/q by a reduced b/j with 1<=j<=T, |r/q-b/j|<=1/(jT). Fix one such choice per sample. Put k=jr-bq, so |k|<=q/T and

    q divides D k - j y.                                                (3)

**Middle denominators.** If j>=P^.4, short-steps (3) gives |G|<=P^(.8+o(1)). Their contribution to (2) is at most P^(.8+xi+o(1)) Q/H. This includes k=0, since in that case j=q.

**Small denominators with nonzero determinant.** For j<P^.4 we have k nonzero. If D k-j y is nonzero, enumerate j, k and y first. There are O(P^.4 (Q/T) (Q P^xi/H)) choices, with zero choices when an integer range is empty. Each nonzero determinant has only O(1) prime divisors q>=P^(h-xi) because D<=P². Then r is fixed. Even |G|<=P suffices, giving for (2)

    P^(1+.4+xi+o(1)) Q/(T H) <= P^(1-s+xi+o(1)).

**Small denominators with zero determinant.** If Dk=jy, the fractions b/j and m/D coincide, so j divides D by reducedness. Fix j|D, q and nonzero k with |k|<=q/T. The congruence jr=k modulo q fixes r and then y is fixed. There are only P^o(1) choices of j. The trivial prime estimate would lose a power here. Instead approximate r/q a second time with denominator limit

    T_1=ceil(3q/|k|).

Take a reduced b_1/j_1 with 1<=j_1<=T_1 and |r/q-b_1/j_1|<=1/(j_1 T_1). This cannot equal b/j because |k|/(jq)>1/(jT_1). Separation of the two fractions gives

    1<=|b j_1-b_1 j|<=j_1 |k|/q+j/T_1,
    q/(2|k|)<=j_1<=4q/|k|,

since j/T_1<=P^.4/(3T). Thus j_1>=T/2. The prime estimate of short-steps (3) now gives

    |G(r/q)| <= P^o(1) [P^.8 + sqrt(P Q/|k|)].

Summing over k for each q and including all j|D, the cost in (2) is at most

    P^o(1) [P^.8 Q/T + sqrt(P Q) sqrt(Q/T)] << P^(.2+o(1)) Q.

This too saves a power. These three cases bound (2) by P^(1-s+xi+o(1)). The number of dyads is logarithmic. No prime exponential sum with a growing character modulus was used.

This establishes the claimed low cutoff. For the remaining prime dyads t in [.692-s,1-tau], the label sieve has level exponent 1+.492-t-3s, strictly between zero and one. Combining with the endpoint estimate as in short-steps §5 gives

    C=.692+2 log(.8/.492)<1.664267,
    1-3C/5>.0014403.

This proves (1), including varying actual heights in a progression.

## First unsupported estimate / gaps

The proof requires independent review of the two determinant arguments, especially their different treatments of zeros. The bound on consecutive bad terms permits isolated bad heights. There is no assertion at epsilon=0. In the middle-denominator case the cost P^.8 Q/H still reaches P at the unslacked cutoff.

## Quantitative gain (or quantified obstruction)

The previous universal-step exponent .531 in short-steps falls to .492. The positive gap below 1/2 applies even if the step and starting point are chosen adversarially. The companion checks 5,071 nonzero small-denominator cases, a random zero and 2,479 designed zeros. It scans all 2,363,159 progressions of the prescribed minimal length with arbitrary even step in the critical blocks for seven small P. The smallest normalized average observed is about .54186 at P=29, n=356, D=6, H=6. This is a finite consistency test only. No formalization of the analytic estimates is claimed.

## Next action

Test a shorter run length by improving the bound for the actual middle-denominator samples. A proof at a specified height would still require control beyond the run-length statistic.
