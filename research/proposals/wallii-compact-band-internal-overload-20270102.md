# Mur II — compact-band overfull owner classes with polynomial internal robustness
- PI Idriss Olivier Bado, ChatGPT coordinator / referee, 2027-01-02 13 UTC.
- Source: PR #121 778bec841c8a00008e13bce86cd096621d59171b; main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- Status: paper necessary conditions on hypothetical actual BadFamily only, with inherited prior low-mass/terminal cap. No H++, no F, no analytic Lean certification, no effective P0. Not a uniform exclusion.
- Novelty: localize many overfull internal fibers to a compact exponent band *away from both endpoints*, including a fixed polynomial lower multiplicity and simultaneous robustness of the core. Previous cycle localized only above a lower cutoff.

Let P prime, K=log_P N∈[5/3,42/25], m=pi(P)-1, L=log P, actual BF. Prior wallii-internal-peeling-core-20270102 §5 gives internally robust C with |C|=(1-o(1))m and all powers ≤P/L^5; or C with robustness floor(P^.0005), all prime powers ≤P^(1-.0005)/L² and |C|/m≥1−e−o(1) where e=(500/29)(−log(1−.0005)). In either case every high prime q>sqrt P is squarefree in each retained row and has >1 owner if active. Let n_q=#owners inside C; t=log_P q. Low mass over all original rows is ≤(.5+o(1))mL (sieve11 §6, extra fixed-factor strip sqrt(P/2) to sqrt P via BT o(P)). Unique factorization yields high mass T≥(K(1−e)−.5−o(1))m, with e=0 in polylog core.

Fix .5<h<1−δ and c≥1. Put A(h,δ,c)=Σ_{P^h<q≤P^(1−δ)} t(n_q−cm/q)_+.
MV Brun–Titchmarsh Thm 2 (1.10), Mathematika 20 (1973), p.121, gives upper mass in [sqrt P,P^h] ≤m∫_.5^h 2/(1−t)dt+o(m) because coprime residue (nonreduced only label q, forbidden by >1 owners). Terminal cap from wallii-unweighted-reciprocal-terminal-20270102 §§1,5 over q>P^(1−δ), δ≤.015: mass ≤m(500/29)(−log(1−δ))+o(m); t≤1. Use n−cm/q≤(n−cm/q)_+ (also for inactive q with n=0); weighted Mertens on the middle band Σ t/q=(1−δ−h)+o(1). Uniformly,
 A/m ≥ 7/6 − (42/25)e − [−2log(2(1−h))] − (500/29)(−log(1−δ)) − c(1−δ−h) − o(1).       (1)
No terminal cap extension beyond previously audited δ=.015 is used. BT source primary https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf, hypotheses as audited cycle11; PNT Mertens usual fixed exponents.

For rational certification use U16(v)=Σ_{k=1}^{16}v^k/k+v^17/[17(1−v)] ≥ −log(1−v) (series positive). For terminal cap and e use v+v²/[2(1−v)]. Evaluations in checker yield:
- h=.63,δ=.009,c=1.02: lower margin >.04035 with e=0, >.02586 with polynomial core.
- h=.57,δ=.01,c=1.5: lower margin >.06173 with e=0, >.04724 with polynomial core.
- h=.55,δ=.002,c=2: lower margin >.02542 with e=0, >.01093 with polynomial core.
These are simultaneous at one actual N.

BT maximum contribution of a single active q>P^h is ≤(2h/(1−h)+o(1))P^(1−h)/L: t/[q(1−t)] decreasing on [P^h,P^(1−δ)] for sufficiently large P (derivative w.r.t log q has sign −1+1/log q+1/log(P/q)<0). Hence dividing the strict margin by the maximum with m~P/L gives **on the same polynomial core with R=floor(P^.0005)**:
- >.007 P^.63 distinct q in (P^.63,P^.991] with n_q>1.02m/q;
- >.017 P^.57 distinct q in (P^.57,P^.99] with n_q>1.5m/q;
- >.004 P^.55 distinct q in (P^.55,P^.998] with n_q>2m/q.
Each fiber has actual polynomially many internal prime labels, at least (c-o(1))P^δ/L, as well as the internal power witnesses of all rows; this is not just the candidate AP capacity. The q sets may overlap; no disjointness is asserted. A_c includes all owner rows, not only multi-high.

First remaining pointwise lock: use simultaneous abundance of these genuinely overfull smooth fibers and low-cofactor constraints, not an averaged exceptional-set estimate. The nonlinear sparse collision from cycle12 bounds exceptional sets, but cannot rule out isolated heights. No claim of effective threshold, Goldbach or Omega. Exact constants tested; no external paid call.
