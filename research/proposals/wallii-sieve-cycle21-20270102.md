# Mur II — shared-column BT–HT4 hinge and new cap-26 budget (cycle 21)

- **Author/lane:** ChatGPT sieve specialist, PI Idriss Olivier Bado, 2027-01-02.
- **Base:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR121 source 3a8f96275981a9b48dd6ff72e4f7f5e2b23076d7; issue #1.
- **Status:** proved paper transfer using the pinned cycle20 dynamic smooth HT4 theorem as analytical dependency and classical Brun–Titchmarsh. Conditional on that HT4 chain (not independently formalized); no switched-BV slab dependency in this new estimate, no closure or effective onset.
- **Dependencies:** wallii-sieve-cycle20-20270102.md §1 (dynamic HT4); wallii-transfer-cycle19-20270102.md §§1–5 (smooth positive incidence and zero-density inputs).

## Statement
Same P,N,m,L,K as cycle20, P prime →∞, N even, 5/3≤K=log_P N≤1.68, m=π(P)−1,L=log P. In support D26 put a=log_P q, b=log_P r for actual distinct high primes q<r and s=a+b. Write l=1.295, u=1.414, A=.501, B=.647, h=K−1, a0=l−h and c=2/(1−K/2). D26 imposes A≤a≤B, l≤s≤u. Let W26 count (i,q,r) with odd prime i≤P, qr|(N−i), normalized weight s/m (i.e. log(qr)/(mL)).
Then uniformly
    W26 ≤ F(K)+o(1),
    F=U+H+V,
    U=2∫_[a0,B] (a+h)/(a(1−a)) da,
    H=c∫_[A,a0] [log((u−a)/(l−a))+(u−l)/a] da,
    V=c∫_[a0,B] [u−a−h−h log((u−a)/h)]/a da.
Exact rational checker gives F(5/3)<.769, F(1.68)<.884; F increasing uniformly in K.
This replaces cycle20 .887 and 1.123 (for its BV slab plus HT4 mixed cap) respectively. Informative approximations to the integral, not used for proof, are .768216 and .883716. At K=5/3, the required total mass 7/6 implies >.397666 outside D26, as opposed to >.279666 in cycle20. Do not interpret missing mass as a contradiction; redistribution outside D26 remains possible.

## Proof, including joint column bound and uniform cutoff
There is *at most one* qualifying pair per i, even without a BF hypothesis: q,r>P^.5 and qr≥P^l; a third distinct high prime would force N−i>P^(l+.5)>P^1.68≥N. Therefore for a fixed q the qualifying pair count is ≤ the count of prime labels i≡N mod q. Summing q|N costs O(log N) rows, since each coprime-obstructed residue can contain only i=q. For all remaining q, ordinary BT implies
    π(P;q,N)≤(2+o(1)) m/[q(1−a)]
uniformly on [A,B]. Primary source Montgomery–Vaughan, The large sieve, Mathematika 20 (1973), theorem 2 eq.(1.10), p.121, https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf ; coprime residue, length y>q (here y=P−1) and PNT give the asserted bound. Reciprocal-prime integration uses ordinary Mertens (Vaughan, Math571 chapter 1, theorem 19 p.108, https://personal.science.psu.edu/rcv4/571s25/Class571-01.pdf): ∑_{p≤X}1/p=log log X+B+O(1/log X). Partial summation with continuous bounded functions on fixed exponent intervals is uniform in interval endpoints.

Fix δ>0 sufficiently small, set hδ=h+δ, aδ=l−hδ. Then A<aδ<B uniformly. All D26 columns with a≤aδ have b≥hδ so covered by dynamic HT4, coefficient c. Its positive envelope integrates bounded nonnegative weights w(a,b) under density c/(ab) on this region. Normalize using m~P/L, prime reciprocal sums; dyadic grid error O(L²)o(P/L³)/m=o(1) by uniformity. To justify cut boundaries use exponent thresholds aδ−O(1/L), hδ+O(1/L) or run HT4 at δ/2 on all crossing cells; the limiting continuous integrals change by o(1). Thus their weighted count ≤Hδ+o(1) with Hδ as H replacing a0 by aδ. The b integral of (a+b)/(ab) from l−a to u−a is log((u−a)/(l−a))+(u−l)/a.

For larger a>aδ use the *same BT column budget* once rather than bounding uncovered and covered portions independently. The pointwise hinge
    s ≤ a+hδ + (b−hδ)_+
holds on all these rows irrespective of whether they are HT4-covered. First term yields Uδ+o(1), with hδ,aδ in U, by BT and reciprocal Mertens. Premium activates only for b>hδ, hence is HT4-covered, and has weighted upper integral
    c ∫_[aδ,B]∫_[hδ,u−a] (b−hδ)/(ab) db da = Vδ
since l−a<hδ in this region and u−B=.767>hδ.
This proves W26≤Uδ+Hδ+Vδ+oδ(1), with the asymptotics uniform for each fixed δ. All integrals are uniformly continuous in δ down to zero because denominators stay bounded away from zero on the compact domain. Taking limsup of the positive error then δ↓0 proves the displayed uniform o(1), without a moving δ(P) inside the analytic theorem. No signed discrepancy or lower bound inferred. This is the new estimate: cycle20 split the *whole product* at s0=h+B, thereby failed to use the shared BT count within each q-column, and discarded HT4 admissible q-columns at low s.

## Uniformity and numerical certification
Differentiate the displayed F with a0=l−h and c increasing in K.
- U'≥2l/[a0(1−a0)]≥8l=10.36, since the boundary integrand and the interior derivative are nonnegative.
- H'≥−c[log((u−a0)/(l−a0))+(u−l)/a0]>−5; indeed c≤12.5,a0≥.615, ratio≤1.2, log≤.2, .119/.615 plus .2 times 12.5 is <5.
- V' has nonnegative lower-boundary and c'-terms, and derivative of the integrand in h is −log((u−a)/h)/a. Thus V'≥−12.5*.032*.2/.615>−1, using interval width ≤.032 and ratio ≤1.2.
Hence F'>4.36 uniformly. The exact checker evaluates U by its log antiderivative; H by 256 interval upper rectangles using increasing log-ratio part and decreasing reciprocal part separately; V by decreasing integrand, upper left rectangles. For x≥1 it uses t=(x−1)/(x+1) and exact lower 2∑_{j=0}^{19} t^(2j+1)/(2j+1); upper adds 2 t^41/[41(1−t²)]. The upper outputs are .7684351914963174 and .8839043179917421 respectively. This is an exact rational certificate (floats only printed). First remaining lock: complementary mass outside D26 must be bounded jointly by actual row constraints. Balanced analytic band b≤K−1 remains unresolved; this new transfer avoids requiring it, not a proof of it. Local Lean/lake not available; no API paid calls, reruns or direct repository edits.

## Joint deficit strengthening (same upper cap, no additional hypothesis)
Let I_out be the set of odd prime labels i≤P for which no D26 pair of distinct prime divisors of N−i exists. Define
    C_out = (1/m) ∑_[i∈I_out] ∑_[q prime, q|N−i, a0<log_P q≤B] (log_P q+h).
Then
    W26 + C_out ≤ F(K)+o(1)
uniformly over the same K-range. In the high-column baseline proof, BT counted *all* prime labels in the column, not just those supporting D26. For fixed δ>0 the rows in I_out can therefore be charged the baseline a+hδ for each q with aδ<a≤B. Their incidences and the qualifying D26 incidences are disjoint. For D26 rows the larger prime r has b≥l−B=.648>B, and no third high exists; hence a D26 label is charged at most once by the high-column baseline. Multiple q incidences in an outside row are legitimate since BT counts separately in each column before summation. Since aδ<a0 and hδ≥h, this outside-row charge dominates C_out for every δ. The same limsup and cutoff argument proves the joint inequality. This does not estimate C_out from below; its value is to constrain redistributions that consume the same q-column capacities.
