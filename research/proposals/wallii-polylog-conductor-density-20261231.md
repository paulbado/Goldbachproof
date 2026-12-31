# Mur II — polylog conductor transfer of the large-values proof; shorter genuine high-pair variance

- Author/lane: ChatGPT harmonic/transfer, PI Idriss Olivier Bado, 31 December 2026, 18 UTC.
- Source: 77ad19fb6a0159711fd4b30f9a4e8a290b2ec254 (17 UTC polynomial-short J variance), e0605386642948cfa760ad3ed247dac1d4bafa0c (16 UTC AP thickening), main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint branch source 084aac5ce58a33962d4815ec2f24b3cceeab604d. Latest issue #1 discussion (Claude #170/#171) identifies the unverified MV III Cor.28.2 dependency.
- Status: new proof proposal, pending independent referee, for a small-conductor density lemma obtained from the general large-values theorem (NOT a published character-family statement of Guth–Maynard). Removes dependency on MV III Cor.28.2 for the AP input, improves the J window scale strictly. Inherits edge cap (D) for full-J consequence. Ineffective Siegel threshold remains. Not pointwise or Goldbach closure.
- No main or workflow change; zero paid calls or reruns.

## 1. Analytic claim and primary-source coverage

For each fixed B,nu>0, all T sufficiently large and primitive chi of conductor q<=log^B T, all .5<=sigma<=1,

    N_chi(sigma,T) <<_(B,nu) T^((30/13+nu)(1-sigma)) log^C T.          (ZD)

Count both signs of ordinate, with multiplicities. C may be fixed independently of sigma; near one there is no additive fixed epsilon in the power. This is not a hybrid theorem for q polynomial in T.

Sources: Guth–Maynard, New large value estimates for Dirichlet polynomials, Ann. Math. (2026), arXiv:2405.20552v2 https://arxiv.org/html/2405.20552v2, §1 Thm1.1 (general bounded complex coefficients), §13.1 (13.1), (13.2) and subsequent algebra. Read exact proof. Montgomery, Zeros of L-functions, Invent. Math. 8 (1969) 346–354, Thm1 equations (4),(5), published translation https://www.mathnet.ru/eng/mat564 first scanned page, previously read and recorded in sieve-high-group-small-cofactor-20261231.md. Topaçoğulları, The fourth moment of individual Dirichlet L-functions on the critical line, Math. Z. (2021), https://link.springer.com/article/10.1007/s00209-020-02610-9, Thm1.1 Eq.(1.8) (primary text checked). Khale arXiv:2210.06457 Eq.(3.3), classical Siegel, explicit formula (as e060); keep those inputs unchanged. No Hughes reflected-target or claimed Langlands reciprocity result used.

## 2. Proof proposal for (ZD)

Montgomery (4) bounds the sum over primitive chi of moduli <=Q by (Q²T)^[3(1-sigma)/(2-sigma)] times log^13(QT), enough for sigma<=.7 since 3/(2-.7)=30/13. Eq.(5) similarly has exponent 2(1-sigma)/sigma, with pure log loss (use sigma>=7/8, where 2/sigma<=16/7<30/13). Use Q=log^B T. Thus only sigma∈[.7,7/8] needs a new argument; loss T^epsilon here is absorbable multiplicatively in the exponent since 1-sigma>=1/8.

We prove the central estimate on dyadic ordinates [V,2V] with q<=log^(2B) V (for V>=sqrt(T), or more generally V>=T^.01 with a changed constant/exponent). Ordinates below T^.01 have trivial total count O(T^.01 log(qT)) which fits (ZD) centrally. Negative ordinates follow by conjugation. Put X=V^(1/200), Y=V^.5 and M_X(s)=sum_{d<=X} mu(d)chi(d)d^(-s). The coefficients of L(s,chi)M_X(s) are chi(n)b(n), b(n)=sum_{d|n,d<=X}mu(d), vanish for 1<n<=X and b(1)=1. We choose floor X. For a zero z=beta+i gamma, beta>=sigma, gamma∈[V,2V], Mellin inversion and contour shift give

    S = sum_n chi(n)b(n)n^(-z) exp(-n/Y)
      = (1/2pi i) ∫_{Re w=.5-beta} L(z+w,chi) M_X(z+w) Gamma(w) Y^w dw
         + exponentially small pole residue if q=1.

The residue at w=0 vanishes at the zero; for q=1 the residue at 1-z is exponentially small by Stirling (polynomial mollifier growth); no other Gamma poles crossed. Truncate at |Im w|<=log² V using Stirling and polynomial vertical growth uniformly for polylog q. The tail n>Y log²V is negligible by |b|<=tau(n). Split X<n<=Y log²V into O(log V) dyadic blocks (allow incomplete endpoint); either a block has absolute value >=1/(100 log V), or |S|>=1/2 for large V by the n=1 term.

Type II (no large block). Gamma bounded uniformly for -.5<=Re w<=-.2; hence

    ∫_{|v|<=log² V} |L(.5+i(gamma+v),chi) M_X(.5+i(gamma+v))| dv
        >> Y^(beta-.5).

Using |M_X|<=2sqrt(X) and Holder gives integral of |L|^4 over the same interval >= const X^(-2)Y^(4beta-2)/log^6 V. Overlap among intervals centered at zero ordinates, including multiplicities, is O(log³ V), by the standard unit-interval zero count O(log(qV)). Fourth moment over [V/2,3V] is O_(epsilon,B)(V^(1+epsilon)) for each epsilon>0. To make this uniform from Topaçoğulları Thm1.1, its polynomial P_chi(log t) has degree 4, and error O_e(q^(2-3theta)T^(1/2+theta+e)+q T^(2/3+e)), theta=7/64. Evaluate the formula at T=2,3,4,5,6. The five linear functionals f→∫_1^T f(log t)dt on degree-4 polynomials are independent: a zero at all five T and at 1 forces five derivative zeros by Rolle. At fixed heights, crude polynomial-in-q bounds for primitive L(.5+it) follow by periodic partial sums (bounded by q); q=1 separately. Hence each coefficient of P_chi is O(q^C) for absolute C, and formula gives desired moment for q polylog V. Thus Type II count <= V^(2-2sigma+1/100+epsilon), which is beaten by target exponent since (30/13-2)/8=1/26>1/100.

Type I. Apply GM §13.1 real-part removal to each dyadic block twisted by chi(n); smooth Fourier cutoff on log n, rapid decay, and unit-interval zero counts yield a 1-separated set W with cardinality >= count/V^epsilon and values >= N^sigma/V^epsilon for normalized polynomial sum_{n~N} (N/n)^sigma chi(n)b(n)exp(-n/Y)n^(-it). Coefficient bounds are divisor bounds, independent of q. The shift is bounded by V^epsilon and absorbed by enlarging the time interval by a constant. Choose fixed integer k with

    V^(10/(6+10sigma)) <= N^k <= V^(15/(6+10sigma)).

For N<=V^(5/(6+10sigma)), choose the least k reaching the lower endpoint; otherwise take k=2, using N<=V^.5 log²V and 15/(6+10sigma)>=60/59>1 throughout our interval. Lower endpoint N>=X/2 makes k bounded absolutely. Powering gives support [N^k,(2N)^k], split into O(k) dyadic polynomials, and coefficients bounded by tau_(2k)(n) (use convolution and weights <=1); normalize by V^epsilon, possible uniformly for fixed k. Apply GM Thm1.1 with length Z=N^k and Vparam=Z^sigma times V^(-O(epsilon)), valid for these arbitrary coefficients. Writing alpha=15(1-sigma)/[(3+5sigma)(18/5-4sigma)], the three terms when Z<=V^alpha are

    Z^(2-2sigma), Z^(18/5-4sigma), V Z^(12/5-4sigma),

each <= V^[15(1-sigma)/(3+5sigma)] by the two length endpoints and alpha. When Z>V^alpha use ordinary mean value for well-separated points, terms Z^(2-2sigma)+ V Z^(1-2sigma). The first uses upper endpoint and second uses alpha and GM Eq.(13.2) algebra (denominator positive for sigma<.9). If Z>V, trivially the mean-value terms are <=2 Z^(2-2sigma) regardless of alpha. This reasoning works through 7/8 (GM stated central interval ended .8 but the length and algebra here remain valid to 7/8). Finally 15/(3+5sigma)<=30/13 for sigma>=.7. Sum dyadic N and V, absorb arbitrarily small fixed power loss into nu(1-sigma) with h>=1/8. This proves (ZD) subject to the listed standard explicit formula/zero-count and moment inputs. The outer branches are essential near sigma=1; applying V^epsilon there indiscriminately would fail the next step.

## 3. AP transfer and genuine J

Replace prior 12/5 density exponent by (30/13+nu) in e060 §2. For every fixed epsilon>0 take nu sufficiently small, so that 2-(30/13+nu)(13/15-epsilon/3)>0. At truncation T≈R^(1+epsilon/2)/h, any h∈[R^(2/15+epsilon),R^.99] has T<=R^(13/15-epsilon/3), and q<=log^B R<=log^(B+1) T. The same VK/Siegel width, smooth Gram and partial summation give integrated zero-square O(R h²/log^G R) for arbitrary fixed G, then exceptional starts O(R/log^F R) with prime AP discrepancy O(h/log^F R), uniformly across residues. This is for each fixed h; no all-start or polynomial-conductor inference made. No use of unverified MV III.

Apply 77ad §1–3 without changing the integral J definition or Fourier cancellation input (MRSTT Cor.1.3(ii), d=1 and GM Cor.1.3 for PNT of prime-label blocks). The only changed margin in the local divisor field is now

    rho-Kmax+(13/15-eps)(tau-mesh)>0.

Keep all prior uniqueness, product ceiling, theta<rho, and polynomial-short label block hypotheses. This gives (P) for J_B^Lambda uniformly on eligible windows length H=P^rho (rounded), with any log-saving power. Inherited edge cap (D)=20000/1599 on low and terminal bands gives total certified harmonic envelope cap*(low+top)+middle. Table from exact rational quadrature companion (same monotonic ratios as 77ad, all slack strictly positive):

| Kmax | rho | tau | theta | envelope upper |
|---|---:|---:|---:|---:|
| 5/3+.0001 | .9787 | .794 | .9786 | .1482 |
| 5/3+.001 | .9793 | .79435 | .9792 | .1482 |
| 1.67 | .9807 | .79543 | .9806 | .1482 |
| 1.675 | .9837 | .79773 | .9836 | .1482 |
| 1.6775 | .9852 | .79889 | .9851 | .1482 |
| 1.68 | .9867 | .80004 | .9866 | .1482 |

Thus, with (D) and all inherited dependencies, proportion J<.149 tends to 1 uniformly on every eligible window of length at least ceil(P^rho) for each row, extending to Kmax=1.68. This is an asymptotic density-one bound, not pointwise nor a finite effective threshold. The new exponent is strictly better than 77ad for every overlapping row.

## 4. Tests and first remaining lock

Companion rational checker tests all margins, exact log-upper quadrature and central density split. Lean not installed. Independent referee needed on Type-I/II twist, uniform fourth moment passage, and inherited (D)/MRSTT transfer. The actual first unresolved mathematical lock remains pointwise exceptional-height exclusion (or proving that a J spike persists across a window of size P^rho with a quantitative lower density); neither mean square nor finite sample can exclude a single bad N. The Ω field is a separate lane. 
