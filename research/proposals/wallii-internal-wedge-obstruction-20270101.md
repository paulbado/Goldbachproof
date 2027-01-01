# Mur II — local low-part cut, polynomial high-band collisions, and a real-row obstruction

- **Author (lane):** ChatGPT (arithmetic/Lean, sieve, harmonic/transfer), for PI Idriss Olivier Bado
- **Date:** 2027-01-01 UTC
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR #121 ff436e777f33a6a736b64095d7ceb7542b6307a7
- **Task ID:** issue #1, M2/M3 / jointly deficient witnesses
- **Status:** new exact finite transfer with Lean candidate; new uniform asymptotic upper estimate and unconditional averaged counter-obstruction, paper derivations for independent referee. No closure of M2/M3, Ω, or Goldbach. 
- **Assumptions:** classical PNT (reciprocal-prime Mertens follows by partial summation on fixed power intervals); elementary CRT and Selberg square. No BV, Proposition F, Hughes or unpublished estimate required for the new claims. 
- **Dependencies:** wallii-shared-terminal-local-deficits-20270101.md §§1–3 (three-root sieve and wedge geometry); M23LocalDeficits, M23Sweep, WilliamsonMurII. The source commit's [CI 53122325445](https://github.com/paulbado/Goldbachproof/actions/runs/53122325445) completed successfully: shared_odd_gap depends on propext, Quot.sound; deficient_local_power_cap and deficient_far_neighbor_budget on propext, Classical.choice, Quot.sound, no sorryAx. New module CI pending.

## 1. Exact row-local cutoff (Lean-first lane)

Write n=N-i, R_i=max(2,i-3,P-i), l=low y n (all prime powers with base <= y, with multiplicity). Under BadFamily and Deficient i, for y<P and 2(y+1)^2>P-3,

    l R_i < 2n  =>  ∃ distinct primes q,r>y dividing n
                     and distinct other prime rows j,k sharing q and r, respectively.

Proof: topPart P n is empty by BadFamily. Thus l * mid.prod=n. If mid is empty then 2 mid.prod=2<=R_i; if exactly one factor q then 2q<=R_i by deficient_local_power_cap. Both contradict the cut. If the first two factors coincide, q² divides n; deficiency implies 2q²<=P-3, contradicting 2(y+1)²>P-3. Choose shared witnesses by shared_power. Equality of the witnesses would imply qr divides both rows; then 2qr<=P-3, impossible. This uses actual divisibility, no probabilistic independence or analytic assumptions. The cut is row-dependent and uses the threshold sqrt((P-3)/2), not sqrt P.

In M23LocalCut.lean also formalize singleton_owner_card: for finite modulus set Q, row sets D⊆C, if every i in D has a divisor t in Q of N-i with no other owner in C, then |D|<=|Q| by injection. This theorem does not assume BadFamily and is usable both for private powers and for deletion of singleton owners in a selected cohort. It is an exact finite step used in §3.

These three new declarations are candidate source, not yet kernel-certified. No added axioms, admits, or finite-to-infinite transfer.

## 2. Sieve lane: extend the shared-pair bound beyond polylog terminal H

Fix epsilon,eta>0, K=log_P N in [5/3,2-epsilon] and 2<=H<=P^(2-K-eta). Let k_q be the number of odd prime labels <=P with q|N-i. Then uniformly for even N,

    sum_{P/H<=q<P, q prime} binom(k_q,2) <<_(epsilon,eta) PH/(log P)^3.  (1)

This extends ff436e7, where H was fixed or polylogarithmic. Review of the previous proof with H polynomial is necessary; here are the changes, including the only former q²>N use.

For each pair i<j use j=N-bq, i=N-(b+d)q, 1<=d<=H and dA<=b<=B, A=(N-P)/P, B=NH/P. Then X_b=P/b>=P^eta, b>=A; the same z=sqrt(X_b)/(log P)^5 grows and is <P^(.25). The removed labels <=P^(.25) or dividing N still cost O((P^(.25)+log P)(H+1)): q>=P^(K-1+eta)>sqrt P, and each complement <=N<P² has at most three such distinct prime factors (not necessarily one). Each q has at most H+1 possible partners. Thus q²>N is no longer needed. Admissible retained labels exceed z and gcd(N,b(b+d))=1.

All three local roots and their degeneracies are exactly as in source §1. The same Selberg quadratic main term and error give <= C_eta (P/b) W(b,d)/(log P)^3 + O((P/b)/(log P)^6), because log z is bounded below by eta log P/3 for sufficiently large P. Here W is the product of (p-nu(p))/(p-3) at p>=5 on admissible (b,d), zero otherwise. The local p=2,3 baseline (one removed residue) is valid when no total local obstruction; total obstruction gives zero survivors. The factor polynomial N d b(b+d) remains P^O(1) uniformly. Primes >log P in this product contribute O(1); expand smaller factors as before. For fixed d the harmonic average over [dA,B] is at most

    C(d) [C_abs log(B/(dA)) + O(P^o(1)/(dA))],
    C(d)=prod_{p|d,p>=5}(p-1)/(p-3),

where C_abs is bounded by the convergent product of (1+2/[p(p-3)]). The same CRT error count 3^pi(log P) and outside products are P^o(1), independent of H,d. Divisor expansion gives sum_{d<=u} C(d)<<u, thus sum_{d<=H} C(d)log(B/(dA))<<H, because B/A=HN/(N-P), even for this polynomial H. Total CRT error O(H P^o(1)/A)=o(H). Likewise sum (P/b) over (b,d)<<PH. All error terms are negligible relative to the right side of (1), with fixed eta. This proves (1) using the established elementary proof in the parent, not a new distribution theorem.

Dyadically sum (1) to get

    sum_{P^(K-1+eta)<=q<P} q k_q(k_q-1) <<_(epsilon,eta) P²/(log P)^2. (2)

For a block [Q,2Q), Q>=P^(K-1+eta), use H=P/Q and q<=2Q, bounding that block by O(P²/log³ P). The top q>=P/2 have no pairs (odd gap), and O(log P) blocks suffice. In particular for any T>0,

    sum_{q in this band : k_q-1 >= T P/(q log P)} k_q
      <<_(epsilon,eta) P/(T log P).                                (3)

This removes high-degree incidences at a uniform O(1/T) fraction of the number of labels, including the near-terminal range where the elementary per-q BT coefficient diverges. It does not give a small count of shared centers in the lower bands. No effective constants/threshold have been extracted in this cycle.

## 3. Harmonic/transfer lane: actual smooth deficient rows DO support many internal wedges

Here the global BadFamily hypothesis is *not* imposed. Fix 5/3<=K<2, X=P^K, m=pi(P)-1, U=P/log P. Average over even N in [X,2X]. Define high band B_P={q prime: sqrt(P/2)<q<=U}. For each label i write k_i=number of distinct band primes dividing N-i. For large P, k_i<=3 since four such primes have product >P²/4>2X. A wedge consists of three distinct labels i,j,k, all Deficient P N, and distinct band primes q,r shared by i,j and i,k respectively. All three complements in the construction below are P-smooth (indeed their prime powers <=U).

Define C_s(K)=1/s! times the integral over [1/2,1]^s intersect {sum t_j<=K} of prod dt_j/t_j. For s=2,3,

    E_N [ sum_i binom(k_i,s) ] = (C_s(K)+o(1))m.                   (4)

Proof: for an unordered tuple of distinct band primes with product Q<=2X, the number of even N with Q|N-i is X/(2Q)+O(1), uniformly in i,Q. Q>2X cannot divide a positive N-i. Number of tuples Q<=2X is O_K(X/log P): order the primes, count the last prime <=2X/(product of first s-1) by PNT upper bound, with upper limit >=sqrt(P/2); sum previous reciprocals, bounded by reciprocal Mertens. Divide floor error by #even heights=X/2+O(1): O(m/log P). For main term, PNT partial summation yields weak convergence of prime reciprocal mass in variable log_P q to dt/t on [1/2,1]; lower endpoint tends to 1/2 and upper log_P U tends to 1. The product constraint tends to sum t<=K; its boundary has zero limiting product measure. Repeated indices contribute o(1) because sum_{q>sqrt(P/2)} 1/q²=o(1). Divide by s! for unordered tuples. This proves (4) for actual prime labels, without any distribution of these labels in progressions: the average is over N, not over i.

Identity 1_{k_i>=2}=binom(k_i,2)-2binom(k_i,3) gives average (C2-2C3+o(1))m multi-band centers. Remove rows with any squared band prime divisor; average count <= m sum_{q in B_P}(1/q²+O(1/X))=o(m), by the same even-height count. For remaining centers choose q,r in the band. The residual n/(qr)<=4P^(K-1)<U; q,r occur only to exponent one. Thus every maximal prime power of n is <=U. A nondeficient center then owns a private prime power t<=U; different owners cannot choose the same t by uniqueness (finite singleton_owner_card). The number of prime powers <=U is <=pi(U)+O(sqrt U log U)=o(m), uniformly per N. Deleting these leaves G_N of genuinely deficient smooth centers. No analytic input on private-row rarity under BadFamily is needed here.

For each N, cyclically order the owners of each band prime inside G_N. Delete from the *center list only* any row owning a band prime with exactly one owner in G_N. This loses at most pi(U)=o(m), by singleton_owner_card. Each remaining center can choose two band primes and their cyclic successor in original G_N. Both successors are distinct from the center and from each other, because 2qr>P-3. Every selected triple is entirely in G_N, hence genuinely deficient and smooth. Each vertex is a successor at most three times (one per band prime) and a center at most once, so greedy extraction in the conflict graph of triples (degree <=9) gives at least one tenth as many vertex-disjoint wedges.

At K=5/3 an exact rational lower certificate is

    C3<= (1/6) * 8 * (1/6)^3 / 6 =1/972,
    C2>= (1/2) sum_{301<=i,j<=600, i+j<=1000} 1/(ij)
       >= 407848111127/(2*10^12).
    C2-2C3 >= .2018664423947 > 1/5.

For C3 use the simplex with coordinates t_j-1/2>=0 and sum<=1/6, density <=8. For C2 use cells of side 1/600 lying entirely underneath the two-variable boundary and lower integrand at upper-right corners, rounded down termwise to 10^-12. Companion script checks the certificate exactly with Fraction.

Consequently for all sufficiently large P, a positive fraction of even N in [P^(5/3),2P^(5/3)] have >m/5 genuine internal wedge centers and >m/50 pairwise vertex-disjoint internal wedges. In fact the mean is at least (.20186644+o(1))m, so eventually at least .00125 of heights have >m/5 centers (use bound m for every height and mean >=.201m). Chosen height sector is within P^(2-epsilon) for any fixed epsilon<1/3 and large P.

**Counter-obstruction:** a uniform o(m) upper bound for genuine deficient internal wedge centers, even with P-smoothness and all prime powers <=P/log P on their three rows, is false without *global* BadFamily. Also an upper bound <.02m on vertex-disjoint wedges is false on these ordinary heights. A proposed contradiction against the earlier necessary (1/40-o(1))m disjoint wedges would therefore have to distinguish global BadFamily (or obtain a tight bound between .02 and .025); this lower bound does not refute .025m and does not construct a bad family. It does not address Ω. The count is asymptotic, not a finite certificate of such heights for a particular P.

## 4. Tests and coverage matrix

Companion wallii-internal-wedges-check.py: 140 sampled even heights, P=509,1009,2003,5003; true factorization, actual private maximal powers, singleton deletion and cyclic successors. Totals respectively (initial multi-band centers, deficient retained, internal centers, disjoint triples): (211,147,34,16), (341,258,69,38), (663,530,157,65), (1850,1563,837,291). Checked exact factorial identity and disjoint extraction at each sample. Small P fractions are not used as asymptotic evidence. Additional local-cut diagnostic on smooth deficient rows (not requiring global bad family): 2946 rows, 1827 strict cuts, no violation. Lean executable absent locally.

| Lane | Primary source or proof location | Transfer / limitation |
|---|---|---|
| Sieve | parent ff436e7 §1, sieve-m23.md §1 Selberg quadratic weights | polynomial H extension (1)-(3); stops at q=P^(K-1+eta), not balanced sector |
| Arithmetic | WilliamsonMurIIExtensions, M23LocalDeficits, M23Sweep | exact local cut forces distinct witnesses, new module pending CI |
| Harmonic/transfer | CRT on actual labels and PNT/partial summation, §3 | explicit density obstruction; not a proof of BadFamily |
| Hughes | arXiv:2612.15815v1 §2 Theorem 12 and §8 Proposition (see https://arxiv.org/html/2612.15815v1) | fixed nonzero nu, x<ah-nu<=2x, constant and threshold depending on nu; band products x^o(1); source explicitly notes non-refereed consequences. No uniform mobile nu=N, reflected positive target N-ah, or balanced-polynomial A_T follows. No use of this claim in (1)-(4). |
| Referee | #178/#179, issue #1 | no newer Claude audit at this snapshot; hmass in M23Density remains Wall-II-strength, F conditional. |

Campaign checkpoint: run 53106682036 failed as already audited at sprint head ac531633a96d56cd7d3f58f3794d6e1d6861cbe5; no new slot or cost JSON on current main snapshot. Archive ID 18387753985 previously audited (two unavailable responses, no new proposals, memory unchanged); no new adjudication or retries. Previous estimated $7.075790 plus two conservative guards $3.232, <=14/42 planned attempts counted; actual failed-slot billing unknown. No paid calls or workflow changes in this cycle.

## First unsupported estimate / next action

The new lower obstruction rules out a naive purely local o(m) wedge bound. Need a joint analytic estimate keyed to the absence of *all* nonsmooth rows, or an alternative sufficient inequality using actual row/cofactor constraints (rather than raw wedge counts). For the broad high band, (1) needs a new short-interval/dispersion gain when q<=P^(K-1+eta); near the balanced range X_b can cease to grow. The finite local cut strengthens the necessary condition, but its global quantitative mass remains unproved. Verify new Lean compilation and axiom logs; extend the exact finite deletion/charge transfer to weighted moment interfaces without inserting conclusion-equivalent analytic hypotheses.
