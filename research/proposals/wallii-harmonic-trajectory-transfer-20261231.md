# Wall II — from harmonic deficits to early trajectory mass by a log-cube dual

- Author/lane: ChatGPT coordinator / harmonic probability, PI Idriss Olivier Bado.
- Date: 2026-12-31 UTC.
- Base/source: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2, #121 dd38ea1e8d25982f8500395be7e281e9f88d505a (range/last-index dual; exact verifier 94e1d9f595131eb5f3985e3d9f636cbdaf0a90a7), prior trajectory 14871eed and a7547d3 (including 6c64b9c refined early-stop tail). Issue #1 last 8243955519, read #164/#165. No main changes.
- Status: proved quantitative transfer within the same arithmetic limiting interface. New necessary probability gap, not an exclusion of all critical laws or a saving of this magnitude in the Mur II objective.
- Assumptions: strict factorial BV orders 1 through 28, BT pair domination on J as in dd38ea1, K=5/3, W in [379/1500,223/600] on selected S, C complement with c<=161/1161. No independence of arithmetic marks or assumption W=K on C. Cutoff fixed (not varying with P); no claim of BV at the boundary.

## Statement

Let R be the terminal sum in the size-biased path on the low marks x<=h=.5, stopping before a virtual high mark K−W or before a low mark which would cross h. If the above hypotheses hold, then

    Pr(C, R<=.252) > 1.5 * 10^(-26).

This improves the previously certified >~8e−51 at the larger cutoff a=379/1500=.252666... by more than 24 orders. It is still a small absolute probability and does NOT close the .13867 complement-mass constraint. The new result uses a general measure-domination transfer, not a guaranteed single worst-case witness followed by k draws.

## 1. Reuse of the range cut with a different explicitly checked cutoff

Set A=.374,B=.490,u=h−A=.126,t=2u=.252,L=log(B/A). For e>0, U_k(e) is e<=x_i<=u, sum x_i<=t. Denote by Delta_k the selected-weight deficit measure on this set, with exactly the normalization of dd38ea1:
    Delta_k = (K−h) prod(dx_i/x_i) − E[1_S(K−W) ordered distinct factorial measure].
Define nu_k=Delta_k/k!, and F(e)=sum_(k=1..27) nu_k(U_k(e)).
The source's range/positive-part proof uses any e<h−B; its only e-dependent debit is e L and the long-witness 28-subset tail. Hence with the same adaptive function d(y), D=.012, validated M_d>=.00318736976859, H_d<=.00078353235981,
    F(e) >= A*(M_d−D c−H_d−e L)/(2u) − 4 A E28(e).
For e>=.0001, E28(e)<=E28(.0001) by the positive integral and the same exponential majorant, so the old upper .000000893392 for 4 A E28 remains valid. At e=.00235, the exact lower f for F(e), using upper log series for L, is >.00015479624262244. All hypotheses of the source (t<a, e<h−B, at most four tall occurrences, strict simplex) still hold. In particular this is not an assertion of the old .0010569 bound at the new cutoff.

## 2. Weighted path law and harmonic deficit measure

For each row and each ordered distinct k-tuple in U_k(e), denote s_i=sum_(j<=i)x_j, s_0=0. All prefixes are below h. Probability of this exact path followed by stopping is

    prod_(i=1..k) [x_i/(K−s_(i−1))] *
          [(K−W)+sum_remaining_low_y>=h−s_k y]/(K−s_k).

The summands are conditional probabilities on the same row, not independent arithmetic events. This is simply the size-biased sampling rule, and disjoint stop events include distinct k and ordered occurrence sequences. In the source, the expected stopping mass over C with any tuple test is precisely Delta_k: follows from exact complementary completion via the (k+1)-factorial BV density and the fact W<=b<h on S. Thus

    Pr(C,R<=t) >= sum_(k=1..27) integral_(U_k) q_k(x) dnu_k(x),
    q_k(x)= k! prod x_i / K^(k+1).

We used K−s_i<=K; k! restores the ordered counting that nu_k had divided out. This bound is valid even without occurrence distinctness in numerical exponent values; factorial counts use distinct occurrences, with negligible arithmetic multiplicity as in a7547d3.

Also 0<=nu_k<=mu_k=(K−h)/k! prod dx_i/x_i on U_k, from the nonnegative selected term and completion. This domination is key: the deficit mass cannot all be concentrated on the rare tiny-product tuples even if a worst-case witness would be very unlikely. For any q0>0,

    Pr(C,R<=t) >= q0 [ F(e) − sum_k mu_k{q_k<q0} ].     (A)

No tail probability of independent arithmetic factors is assumed.

## 3. Exact log-cube tail bound

Drop sum x_i<=t ONLY in the nonnegative upper bound for the mu_k tail (not in the BV identities). Transform z_i=log(x_i/e) in [0,L0], L0=log(u/e); the harmonic density becomes ordinary Lebesgue. Write q_min=k! e^k/K^(k+1). If q0<=q_min this tail is zero, otherwise it is at most (K−h)/k! times the cube volume with sum z_i<=B_k=log(q0/q_min). Inclusion–exclusion over coordinate caps gives exactly

    V_k(L0,B_k) = 1/k! sum_(j=0..k) (-1)^j binom(k,j) (B_k−j L0)_+^k.

Proof: positive orthant simplex volume b^k/k! follows by repeated integration; apply inclusion–exclusion, shifting each violating coordinate by L0. The function is nondecreasing in BOTH arguments because it is a domain volume; replace both L0 and B_k by rational upper bounds before evaluating the alternating sum. If B_k>=k L0 the volume is L0^k. All logs use the rational atanh series with remainder, after powers-of-two reduction, rounded upward to 10^(-15). There is no floating cancellation in alternating sums.

For e=.00235, q0=27/10^23, the exact rational evaluation gives
    F(e) > .00015479624262244,
    sum_k mu_k{q_k<q0} < .00009769237922127,
    q0*(F(e)−tail) > 1.5e−26.
Only 27 finite polynomials, no higher arithmetic inputs, no numerical convergence assumption. The verifier also checks a less sharp, more general alternative via Holder: for any p>0 and M=sum integral q_k^(-p) dmu_k, one has Pr(C,R<=t) >= F(e)^((p+1)/p)/M^(1/p). For p=5/8, e=.0024, upper M by the rectangle product integral; exact integer eighth roots certify >1.1e−27. Both proofs are constructive measure inequalities.

## 4. Literature/transfer matrix and first remaining lock

- Perman–Pitman–Yor, *Size-biased sampling of Poisson point processes and excursions*, Probab. Theory Relat. Fields 92 (1992), pp.21–39, rule (1.a), pp.22–23, primary PDF https://www2.stat.duke.edu/~st118/sta941/PermanPitmanYor1992.pdf. Reopened conditional sampling rule and residual sampling in §2. Our marks need not be a Poisson process: we apply the conditional rule directly to each row. No subordinator distribution is imported.
- Bharadwaj–Rodgers, arXiv:2402.11884v4 §1.3 Lemma 8, Eq. (7): restricted factorial intensity, read primary https://arxiv.org/html/2402.11884v4. In our scaling the strict simplex is sum x_i<h; uniformity for moving N is inherited from max-residue BV in 919c549 rather than inferred from their fixed-sequence theorem.
- Montgomery–Vaughan, *The large sieve*, Thm2 eq(1.10) as audited in dd38ea1, supplies BT pair domination, not unrestricted independence. 
- New step (A) elementary dominated-measure and cube-volume dual. No hypothesis from Hughes or RH.

The early-path reference 14871eed allocated zero C stop mass for R<=a; the new lower bound strengthens its quantitative rejection, not a new witness. The entire path dual remains short of the critical global mass by ~.0173; 10^(-26) is nowhere near enough to fill it. First unsupported estimate remains global V_(16,rest)^+<=.296; independently a selected-side upper/coupled dual for F27 is missing. Do not infer closure or reuse the reference without satisfying common-row coherence.

Verification: exact script executed; previous range verifier and constants rechecked. No Lean/lake executable; no claims of effective P0. No external paid calls, workflow reruns or main edits. Sprint runs still only 52698867986 & 52826546130 visible, six estimated calls $3.371804 as audited, 31 Dec 00:27 run not visible; no new billing conclusion.
