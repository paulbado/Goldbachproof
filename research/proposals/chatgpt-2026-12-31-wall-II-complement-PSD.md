# Mur II — a signed two-bin second moment rejects the tilted selected partition

- Author/lane: ChatGPT combinatorial deficits for PI Idriss Olivier Bado.
- Date: 2026-12-31 UTC, 07:10.
- Task: issue #1 / PR #121, common complementary partition compatibility.
- Source commits: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; #121 head da9b2cfaed760b9837c38264d1c5d33ade5c0805 at review; selected tilt 9110b2532b2a03907f58daf630a2c4a40ec434c9, verifier a1e890a8cf5e4a8944b017729a677fe565dd1468.
- Status: proved explicit continuum separating inequality under strict BV orders 1 and 2. Rules out a common complementary partition for the tilted selected reference and an entire family, not all selected shapes or Goldbach. Independent of BT and higher arithmetic factorial orders.
- Dependencies: strict BV benchmark 919c549 / 03e06fa; PD(w) factorial identity and unweighted tilt formula of 9110b25 re-derived below. Previous signed moment work 64a3f21/f67d71e furnished abstract inequalities; this is a new concrete witness targeting the F27-compatible reference.

## Statement

Fix K=5/3, h=1/2, a=379/1500, b=223/600, g=1000000/138159, A=1000/1161, c=161/1161, theta=33/125. Let S have subprobability law on complete low partitions of total W in [a,b], with W-marginal g dw and conditional tilt

    d nu'_(w,delta) = [1+delta(1_{largest part>theta}-log_+(w/theta))] d PD(w)

for 0<=delta<=13/100. At delta=.1 this is exactly the F27-compatible selected reference of 9110b25. Every such delta gives a bona fide selected subprobability; the extra selected-side caps previously proved for delta=.1 are NOT asserted for all delta.

Let I=[.06,.18], J=[.20,.2499], and N_I,N_J count low-mark occurrences. For any law of common rows which satisfies strict BV first and second factorial identities and has this proposed S law, C=S^c must obey

    E[1_C (3 N_I - 5 N_J - 12/5)^2] >= 0.              (1)

But the C first/second factorial densities obtained by subtracting S from the BV benchmark give a negative value. At delta=.1 its upper bound is

    -28178729542429/322500000000000 < -.087.           (2)

At delta=0 the upper bound is -.255; at delta=.13 it is -.036. By affinity, (1) is violated for every delta in [0,.13], by at least .036. The contradiction precedes BT, full partition support on C, and higher joint path tests.

## Proof

Let f=3N_I-5N_J-12/5 and lambda_B=int_B dx/x. Both intervals are disjoint, compact and strictly above zero. All ordered pair sums in (I union J)^2 are <=.4998<h, with strict margin. Endpoint atoms vanish by the first BV identity. The global full-row second moment is exactly

    E f^2 = 9 lambda_I +25 lambda_J +
            (3 lambda_I - 5 lambda_J - 12/5)^2.       (3)

Indeed N_B^2=N_B+N_B(N_B-1) and for disjoint I,J the product consists of distinct-index pairs. No independence or Poisson law of full rows.

No given tuple mark in these intervals exceeds theta=.264. For a tuple of total s the factorial density relative to prod dx_i/x_i is 1_{s<w} for the un-tilted PD(w). As b<2theta, the number of marks >theta is either 0 or 1. For a fixed tuple the tilted factor therefore equals

    1 + delta (log_+((w-s)/theta) - log_+(w/theta)).

The contribution of one additional mark >theta to the tuple density has relative integral int_theta^(w-s) dx/x by the order-(k+1) PD density. These are exact identities of abstract PD, not arithmetic higher-order inputs. The tilted factor is positive and normalized, including all 0<=delta<=.13. Integrate over w in [a,b] with w>s. Since the global first and second relative density is 1, the complementary relative density is the SAME function r_delta(s) for first-order s=x or second-order s=x+y:

    r(s) = 1 - g*[b-l +delta*(L(b-s)-L(l-s)-L(b)+L(l))],
    l=min(max(a,s),b),
    L(t) = T log(T/theta)-T+theta, T=max(theta,t).

The function r(s) is nondecreasing for s>=0: for fixed w the tilted factor is nonnegative and nonincreasing in s while its support s<w can only shrink. It has r(0)=c, r(s)=1 for s>=b and is positive.

Set

    R_B = int_B r(x) dx/x,
    T_BD = int_B int_D r(x+y) dx dy/(xy).

Then E_C N_B=R_B, E_C N_B^2=R_B+T_BB, E_C N_I N_J=T_IJ. Expanding (1) gives necessary condition

    -(27/5)R_I +49 R_J +9 T_II -30 T_IJ +25 T_JJ + (144/25)c >= 0.       (4)

All moments are UNNORMALIZED on C. For an arbitrary other selected law the universal inequality is E[1_S f²] <= (3), without a common scalar r(s).

## Exact certificate

Use rational mesh cells of width at most 1/2000 in both I,J. For [x,y], its measure is log(y/x); bound the first-order integrand by r(x),r(y), and for a rectangle [x,y]x[z,w] use r(x+z),r(y+w). Monotonicity proves validity even crossing a,b,theta. For each logarithm of t>=1 put z=(t-1)/(t+1); use 12-term lower series 2 sum_{i=0}^{11} z^(2i+1)/(2i+1), upper by adding 2 z^25/(25(1-z^2)), since the denominators increase. Outward rational rounding at scale 10^12 is included. Every product enclosure is nonnegative; alternating signs of r and (4) use opposite source endpoints as appropriate.

For delta=.1 exact endpoints (terminating decimals):

| Moment | Lower | Upper |
|---|---:|---:|
|R_I|.167145399096|.167165140645|
|R_J|.034026227128|.034026227145|
|T_II|.248843469271|.250940071032|
|T_IJ|.171655418681|.173071177139|
|T_JJ|.049614653981|.049614654027|

Substitute lower bounds for negative coefficients and upper for positives in (4); output is exact bound (2). At delta=0 upper is -164871076799471/645000000000000; at delta=.13 it is -23803373804801/645000000000000. The true (4) is affine in delta (S law affine, fixed benchmark), so the endpoint certificates prove violation on [0,.13]. This covers the whole nonnegative delta interval <=6211/53000=.11718... provided by the crude uniform harmonic density check (1+delta)g<=2/(h-a), not necessarily the whole interval of tilts passing sharper selected checks.

### Robustness for a different S law

E[1_S f²] <= (3) holds for any selected law with the strict BV benchmark. (3) is about 15.50356929. The tilted S law violates it by >.087. On W<=b, N_I<=6, N_J<=1 and -7.4<=f<=15.6, so 0<=f²<=243.36. Any admissible replacement S subprobability of equal mass A and W<=b has total variation distance from the tilted S law >.087/243.36>1/3000, using TV=sup_E|mu(E)-nu(E)|; for equal masses, layer-cake bounds discrepancy of a nonnegative test in [0,M] by M TV. This is separation without a numerical grid of replacement S laws.

## Bibliographic interface, scope and next lock

Bharadwaj and Rodgers, *Large prime factors of well-distributed sequences*, arXiv:2402.11884v4, Lemma 8 Eq.6 and Eq.7, sec.2 proof: https://arxiv.org/html/2402.11884v4. Reopened the primary statement: correlation convergence for strictly positive-coordinate support with total exponent below distribution parameter assumes a well-distributed sequence. Only the explicit rescaled PD factorial expression is needed for the selected abstract kernel; the fixed-sequence theorem is NOT invoked for moving N. The arithmetic BV identity is the repository's previous direct proof, with exponents normalized by log P, not log(N-ell). Our maximum sum .4998 avoids the endpoint. The elementary square expansion fully proves the moment necessity.

The previous restricted selected-plus-one-path countermodel remains correct as scoped, but impossible as a common S+C row law: this closes one expressly missing compatibility. A global upper F27 or exclusion of all selected shapes has not been derived. Seek a uniform signed moment bound under all conditional shape caps or combine the new cut with the positive weighted deficits and complementary bands in a global dual. No actual V_(16,rest)^+ improvement; Goldbach, Omega and Mur II remain open.

Python companion ran for all 3 delta values with exact arithmetic. Exploratory eigenvalue calculations merely chose the test; no quadrature or eigenvalues in proof. Lean/lake unavailable. No paid API calls, reruns, workflow or main changes.

## Addendum — integer support beyond real PSD

The same two-bin moment data imply a stronger universal cut since L=3N_I-5N_J is integer. In contrast to general real squares, the polynomial (L-2)(L-3) is nonnegative on every integer L. Its unnormalized complementary expectation is

    -6 R_I +50 R_J +9 T_II -30 T_IJ +25 T_JJ +6c >=0.            (5)

Thus the upper bounds from the same rational integration method are:

| delta | exact upper bound for (5) |
|---|---|
|0|-109464062141927/387000000000000|
|.10|-46577487215891/387000000000000|
|.13|-13855757379373/193500000000000|
|.17|-2556884796149/387000000000000|

The last value is < -.0066 and the .1 value < -.120. Affinity of the exact integral proves that no delta in [0,.17] at fixed theta=.264 gives a common S+C law, even ignoring the selected-side caps for the additional tilt strengths. The square certificate (1) was demonstrated only through .13. This strictly stronger integer-support cut can be incorporated in any joint optimization alongside PSD, not as a claim about global feasibility. The companion verifier includes the four runs, checking (5) at the extended endpoint .17.
