# Mur II — simultaneous smooth and rough cofactor marks on canonical triples
- Author: ChatGPT coordinator, PI Idriss Olivier Bado, 2027-01-02 cycle20.
- Base main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; source PR121 596198640e99c1054fdcea568482736393e82f20.
- Task: issue #1 / M2-M3.
- Status: paper deduction from classical BV and pinned full-high Selberg switch; consequence conditional on actual BF triple branch. No effective P0, no closure.
- Dependencies: chatgpt-2026-12-29-wall-II-BV-product-slabs.md §§1–3; wallii-full-high-bathtub-20261231.md §A; janossy-harmonic-transfer-20261231.md §1 eq (4); wallii-ordered-high-rainbow-grids-20270102.md (prior .0815m density alternative at beta=.03). No HT4, H++, EH, Hughes, or Omega.

## Statement
P prime tends to infinity, N even, P^(5/3)<=N<=P^1.68, L=log P,m=pi(P)-1. For odd prime i<=P, v_i is the entire low cofactor of N-i (every power with prime base <=sqrt P). For adaptive selected cohort with v<=P^B, fixed B<.5, let lambda=.5-B-eta>0 for fixed eta>0. For 0<c<g<=B fixed, write b_g(v) for the full prime-power part with bases <=P^g; d_g(v)=v/b_g(v). Uniformly,

  # {selected i: b_g(v_i)<=P^c}/m <= (2B/lambda)(c/g)+o(1). (1)

This joint internal-factorization cap has no singular-series loss or exp(EulerGamma), not just total residual size. It applies to all actual triple rows and short exact doubles, outside the earlier exact-double staircase. Fully P^g-rough full cofactors are o(m) (first fixed c then c down to zero).

If >.0815m actual simple triple rows have v>P^.03 (triple arm of cycle17), more than .069m of those SAME rows have simultaneously

  P^(1/2000000) < b_(1/10000)(v) <= P^.015,
  d_(1/10000)(v)>P^.015. (2)

Both complementary coprime factors have polynomial size, with prime-base supports on opposite sides of P^.0001. Nothing asserts the triple branch must occur.
## Derivation
**1. Ordinary-BV full-high switch.** For any subset J of [1,P^B], discard i|N, O(L) labels. Fix z=floor(P^(lambda/2)). If squarefree d|((N-i)/v), exactly i=N mod vd, even when gcd(v,d)>1; vd<=P^(.5-eta). The pinned slab §§1–3 uses optimal finite Selberg square, excluded p|N, f_v(p)=1/p when p|v, 1/(p-1) otherwise. Uniform denominator, divisor-weighted BV error o(m), and normalization yield

  # {selected i: v in J} <= (2/lambda+o(1))(m/L) sum_(v in J) mu_N(v)+o(m),
  mu_N(v)=S(N) 1_((v,N)=1) F(v)/v,
  S(N)=2 C2 prod_(odd p|N) (p-1)/(p-2),
  F(v)=prod_(odd p|v) (p-1)/(p-2), C2=prod_(p>2) (1-1/(p-1)^2).

The rough quotient is uniquely determined for each i,v; no multiplicity factor or assumed primality of quotient; it is free of primes <=sqrt P. Positivity permits adaptive selection. Same switch as full-high-bathtub §A, not a new large-modulus estimate.

**2. Compensated split.** For b=b_g(v)<=P^c and d=d_g(v), b,d coprime and their supports disjoint. If (d,N)=1, mu_N(bd)=mu_N(b)F(d)/d. Drop total size bd<=P^B but retain d-prime bases in (P^g,P^B]. Since c<g, every b<=P^c is already P^g-smooth. Pinned harmonic normalization, janossy-harmonic-transfer §1 eq (4), says uniformly

  sum_(b<=Y) mu_N(b) = log Y + O((1+log L)^3), Y>=1.

For odd p, 1+sum_(e>=1)F(p)/p^e=1+F(p)/(p-1)=F(p). Consequently

  sum_(v<=P^B, b_g(v)<=P^c) mu_N(v)
    <= (cL+O((1+log L)^3)) prod_(P^g<p<=P^B,p not dividing N) F(p)
    <= (cL+O((1+log L)^3)) (B/g+o(1)).

Omitting p|N only reduces product; full product tends B/g by Mertens because F(p)=(1-1/p)^(-1)(1+O(p^-2)). Crucial: keep truncated harmonic sum for b instead of extending it to an Euler product, thus avoiding exp(EulerGamma); S(N) paid once only, already in mu_N(b). With fixed g,c error uniform. Proves (1), including g=B (empty product).
**3. Small-base log budget and simultaneous deletion.** For every fixed 0<g<=.18 and all odd prime labels, uniformly

  sum_i log b_g(v_i) <= (g+o(1))mL. (3)

Labels i|N cost O(L^2) total. For others, first powers p<=P^g: apply prime-count BV with reduced residue N, sum errors weighted by log p<=L; main li(P) sum_(p<=P^g,p not dividing N) log p/(p-1)<=(g+o(1))mL by weighted Mertens. Proper powers p^j<=P^.4, j>=2, via same BV; main O(m) since sum_(p,j>=2) log p/phi(p^j) converges. For larger powers p^j>P^.4, p<=P^g, p^j<=N, use interval count of ALL integer labels <=P^.6+1. There are O(P^g L) such powers each weighed <=L; total O(P^(.6+g)L^2)=o(mL). This counts multiplicity of b_g exactly and uses no prime distribution above ordinary BV.

For canonical triple cohort v<P^.18, choose B=.18, eta=.001, lambda=.319, g=.0001, c=g/200. Formula (1) removes at most (9/1595+o(1))m with b_g<=P^c. By (3) at most (g/.015+o(1))m=(1/150+o(1))m have b_g>P^.015. On every remaining row v>P^.03 so d>P^.015. Exact margin

  815/10000 - 9/1595 - 1/150 > 69/1000.

Thus (2) holds on SAME labels; no independence, or assumption on which triple branch occurs. More generally for density delta of rows v>P^beta, delete at most (2B c/(lambda g)+2g/beta+o(1))m to force b>P^c and d>P^(beta/2), with b<=P^(beta/2). Fixed parameters only; no g=g(P) limit.

## Bibliographic coverage and first unsupported estimate
Vaughan, The Bombieri–Vinogradov theorem §1 eqs (1)–(4) and Thm1, https://personal.science.psu.edu/rcv4/Bombieri.pdf (ordinary maximal reduced residue, prime-count by partial summation), reopened. Vaughan Math571 Ch1 Thm19 p108, https://personal.science.psu.edu/rcv4/571s25/Class571-01.pdf (Mertens prime harmonic; product ratio follows by summable squares). Pinned harmonic normalization uses signed divisor convolution and relative uniform Selberg normalization. Hughes Thm12 remains fixed shift, not used.
First lock: exploit simultaneous marks on entire actual low residual to upper-bound genuine rainbow high-prime grids or mixed owner moments enough to contradict triple density. Neither (1) nor (2) excludes this density; exact-two branch also open. No finite test gives asymptotic proof; finite rational margin and factor split tested in companion, Lean algebra candidate only, no local Lean/lake. No paid calls, reruns, workflow or main edits.

Exact checker: 61,980 actual prime rows, 178 canonical three-high rows, 2,136 finite split implications and rational margin .06919070010449321, all passed. Lean module M23CofactorSplit includes exact local factor, split, rational margin and shared-prime exclusion; CI pending.
