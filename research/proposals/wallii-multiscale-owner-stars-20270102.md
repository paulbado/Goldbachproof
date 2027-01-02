# Mur II — seven-arm stars with four occupied low-prime scales
- Author: ChatGPT coordinator, PI Idriss Olivier Bado, 2027-01-02 cycle21.
- Base main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR121 3a8f96275981a9b48dd6ff72e4f7f5e2b23076d7.
- Task: issue #1 / M2-M3.
- Status: uniform paper deduction from ordinary BV, Mertens and inherited canonical full-high sieve; conditional on actual BF triple-density branch. No effective P0 or closure.
- Dependencies: cycle20 wallii-canonical-cofactor-split-20270102 §1,§3; cycle17 wallii-mixed-high-star-moment-20270102 (core, high reciprocal reservoir and triple density); cycle18 ordered-high-rainbow-grids. No HT4, H++, EH, Hughes or Omega.

## Statement
Same BF sector, P prime, P^(5/3)<=N<=P^1.68 even, L=log P,m=pi(P)-1, near-full robust C. For N-i=qrs v simple triple, q<r<s high (>sqrt P), v<P^.18 entire low cofactor. Assume triple branch >.0815m centers have v>P^.03. Fix R=10000, g_j=10^(-4j), j=1,...,4; consecutive disjoint prime-base bands (P^(g_j/R),P^g_j]. Then eventually >.073m SAME centers have a prime factor of v in each band, plus P^.0001-rough part >P^.015. Band primes can be selected canonically with C owner degrees >=.99 m/(p-1). Ordered genuine seven-arm stars with pairwise distinct other C labels (3 high arms and 4 low arms, selection canonical per center) have count W7 > .040 m^8 P^(.02989)/N. Conditional, not exclusion. Low-low and high-low owner intersections are allowed: distinct leaves chosen greedily.
## Proof
1. Missing-band cap. Put B=.18, eta=.001, lambda=.319, X=P^B. In the arbitrary-subset full-high sieve (cycle20 §1), any adaptive J subset [1,X] has count <= (2/lambda+o(1))(m/L) sum_(v in J) mu_N(v)+o(m), with mu_N(v)=S(N)1_((v,N)=1)F(v)/v, F(p)=(p-1)/(p-2) for odd p, S(N)=2 C2 prod_(p|N,p>2)F(p), C2=prod_(p>2)(1-1/(p-1)^2). N even. Exact modulus vd in ordinary BV and canonical quotient (no multiplicities).

For fixed 0<a<g<=B, let J omit all v having a prime base in (P^a,P^g]. Extend exponents independently to infinity, retaining p<=X, p not dividing N and omitting this band. Local factor 1+sum_(e>=1)F(p)/p^e=F(p). Before omission, enlarged sum is exactly
 S(N) prod_(2<p<=X,p not dividing N)F(p)
 = prod_(p<=X)(1-1/p)^(-1) prod_(p>X,p>2)(1-1/(p-1)^2) prod_(p|N,p>X)F(p).
All local cancellations exact; last two factors tend 1 uniformly since sum_(p|N,p>X)1/p<=log N/(X log X). Mertens product gives (exp(EulerGamma)+o(1)) B L. Dividing out the omitted band supplies (a/g+o(1)): F(p)/(1-1/p)^(-1)=1+O(p^-2); factors p|N above P^a cost 1+o(1) uniformly by same divisor bound. Thus missing-band fraction <= (2 exp(EulerGamma) B/lambda)(a/g)+o(1). Since exp(EulerGamma)<2, upper 4B/(lambda R)=9/39875 for each chosen band. For gamma<log2 use gamma<=H_5-log5<log2 (log10>137/60 by first 10 atanh-series terms, checker). All exponents fixed, no moving a,g.

Union of four missing bands costs <=4*9/39875+o(1). Cycle20 §3 proves all-label small-base log mass <=(g_1+o(1))m L including proper powers. Delete those with P^g_1-smooth part >P^.015 at cost <=g_1/.015+o(1)=1/150+o(1). Since v>P^.03, remaining P^g_1-rough part exceeds P^.015. Margin .0815-4*(9/39875)-1/150=.073930512...>.073. More generally any fixed k disjoint bands with sufficiently large fixed ratios have arbitrarily small union cost, not uniform as k grows.
2. Internal owner degrees for the selected low primes. Write A_p full odd-prime-label count with p|N-i and n_p core count. Drop i|N (O(L)). For p in union of four fixed bands, p not dividing N, ordinary BV yields sum_p |A_p-m/(p-1)|=o(m); moduli <=P^g_1<sqrt P, weighted endpoint omitted prime 2 costs O(P^g_1), and replacing li(P) by m costs o(m) since reciprocal prime mass of these fixed bands is O(1). Also sum_p(A_p-n_p)=o(m): each removed label outside C has at most 1.68/a_min distinct prime divisors >=P^a_min, a_min=10^-20 fixed, whereas |I minus C|=o(m). A prime with n_p<.99m/(p-1) obeys .01m/(p-1) <= |A_p-m/(p-1)|+(A_p-n_p). Summing shows total core incidences for these deficient primes is o(m). Discard all such centers, still >.073m. Each remaining band contains a prime p not dividing N with n_p>=.99m/(p-1). Choose least such p per band.

3. Seven-arm stars. On marked cohort T of size >.073m use X_iq=q(n_q-1)/m for each of the three high q. Robustness gives n_q/(n_q-1)=1+o(1), and high q<=P^.65 because qrs<N/P^.03 and other two >sqrt P. Therefore
 sum_(i in T) sum_high 1/X_iq <= (1+o(1))m sum_(sqrt P<q<=P^.65)1/q < .263m
eventually by reciprocal Mertens (log1.3<.263). AMGM and Jensen give sum_(i in T) prod_high X_iq >= 27 |T|^4/(sum_(i,q)1/X_iq)^3 > [27(.073)^4/.263^3]m. (This is the previously verified finite star inequality applied to a new common cohort, not double-spending the high reservoir.)

At each center, the three high other-owner sets are pairwise disjoint: a common other label would have difference divisible by two high primes, impossible with difference <P. Choose their leaves first (prod_high(n_q-1) choices), then the 4 low leaves in band order. Each low step forbids at most 7 labels including center and earlier leaves; n_p-7 >=(.99-o(1))m/p uniformly as p<=P^.0001. Every vector counted once with canonical center factor selection. Using qrs<N/P^.03 and prod_j p_j<=P^(sum g_j), sum g_j<.000101, yields
 W7 >= ((.99)^4-o(1)) m^7 P^(.03-sum g_j)/N * sum_(i in T) prod_high X_iq.
Exact margin 27(.073)^4/.263^3 * (.99)^4 > .040 (approx .0404882), and .03-sum g_j>.02989. This proves the statement.

## References, tests and first lock
Vaughan, The Bombieri–Vinogradov theorem §1 eqs(1)-(4), Thm1, https://personal.science.psu.edu/rcv4/Bombieri.pdf (ordinary maximal reduced residue); Tao 254A Notes1, Thm15 (Mertens reciprocal sum), third Mertens product theorem in same notes, https://terrytao.wordpress.com/2014/11/23/254a-notes-1-elementary-multiplicative-number-theory/ (reopened). The ratio and Euler correction are proved above; no model law for actual labels. PNT as in inherited cycle17. No new result at modulus above sqrt(P).
First remaining lock: uniform arithmetic upper bound for these SAME marked stars or common-cofactor grids incompatible with requisite density; trivial population bounds permit the stars. Exact-two branch still open. No effective P0; exponents down to 10^-20 mean this is asymptotic, not a usable finite computational onset. No paid calls, reruns, workflow or main edits. Lean local unavailable; exact finite inequalities candidate and checker separate.


## Quantitative gain and next action
Four occupied scales and >.073m marked centers improve the earlier two-factor cofactor marking; seven-arm bound is a necessary condition only. Develop an arithmetic upper count on the same centers and nonrepeated owners.
