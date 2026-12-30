# Wall II / seven factors at the fourteenth root and three simultaneous pair exclusions

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, fixed multiplier, PR #139
- **Date:** 2026-12-27
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`. Research source `a66ff222eb6aa3740cccff1e4a6ae280bba75c31`. Certificate `fa47bbe6c93859bef8faf7f495ba01435ce5f9c1`.
- **Task ID:** issue #1 / Wall II / joint factor count and complementary bands
- **Status:** proposal for an unconditional asymptotic partial theorem. Independent review pending. The threshold is still seven.
- **Assumptions:** Diamond–Halberstam, *A Higher-Dimensional Sieve Method* (2008), Thm 9.1 and Ch. 6. See [Franze–Kao, §4, (19)–(23)](https://arxiv.org/pdf/1812.11280#page=5) for the remainder weights, initial conditions, monotonicity and coupled equations, [Franze, Table 1](https://arxiv.org/pdf/1012.3809#page=2) for the dimension-two DHR sifting limit 4.266 (use only 4.265<=beta<=4.267). This tabulated bracket is an input, not certified here. We derive a bracket for alpha without a numerical table for alpha. Classical Bombieri–Vinogradov for primes, Mertens' prime reciprocal theorem and the Euler–Maclaurin harmonic number estimate are used in the forms specified below. No RH or EH assumption.
- **Dependencies:** [original seven-factor proof](chatgpt-2026-12-27-joint-seven-factor-population.md), [local densities and weighted errors](chatgpt-2026-12-27-signed-incidence-four-mark-obstruction.md), [two-window obstruction](chatgpt-2026-12-27-two-window-factorial-obstruction.md), [integer and rational verifier](../scripts/chatgpt_dhr_joint_band_certificate.py).

## Statement

Fix an odd prime m. Uniformly for even X<=N<2X with m not dividing N and either 3 dividing N or m not congruent to 2 mod 3, set

    H=floor(X/log^3 X),    M=(li(H)-li(H/2))/phi(m),
    H/2 < ell <= H prime,   ell=N mod m,   q=(N-ell)/m,   r=N-q.

Let z_v=(2X)^(1/v). Write E_v for labels with ell*q*r squarefree and no prime below z_v dividing qr. Put B_v=M V_N(z_v), with the product defined below. Count prime factors by k=Omega(qr). For each row of the table and all sufficiently large X,

    #{ell in E_v : k<=7} >= c_v B_v.

| v | weight cutoff xi | c_v | certified lower bound on limiting score divided by threshold |
|---|---|---|---|
| 14 | .3935 | .008 | .00888 |
| 15 | .4040 | .063 | .06301 |
| 17 | .4200 | .113 | .11369 |
| 19 | .4320 | .123 | .12330 |

The last column bounds a liminf after normalization by B_v. The B_v differ. At v=17 the earlier stated coefficient was .002 on exactly the same scale. At v=14 the lower cutoff for each factor is strictly higher than the old seventeenth root.

**Simultaneous restriction at v=17.** Write I_i=(i/100,(i+1)/100] for exponents log p/log X. For at least .010 B_17 labels in E_17, all the following hold:

1. k<=7.
2. Neither q nor r has a pair of distinct prime factors in any of (I_8,I_15), (I_9,I_14), (I_10,I_12) on that same side.
3. If k=7 then the sum over p dividing qr of max(0, log p/log X - .42) is at most .33. In particular every factor is at most X^.75. The only unordered degree pairs when k=7 are (2,5) and (3,4), since q and r are both of order X. In the former case each factor on the degree-two side is at least a constant depending on m times X^.25.

The v=14 assertion and the restricted v=17 assertion need not hold for the same labels. These are estimates on actual prime labels for every admissible height. The previous model obstruction concerns a relaxation and is consistent with this theorem.

## Proof or derivation

### 1. Arithmetic input and levels

Let g(p) be the fraction of bad reduced label classes for p dividing qr, conditional on ell=N mod m. For p different from m take the number of distinct nonzero residues among N and (1-m)N mod p divided by p-1. For p=m two different q residues among m lifts are forbidden, so g(m)=2/m. The label prime is larger than every tested prime in our sieves and marked bands. The assumptions imply g(2)=0 and g(3)<1. For p>=5 outside m, g(p)<=2/(p-1). Thus

    V_N(z)=product_{p<z}(1-g(p)) >>_m (log z)^(-2).

The dimension-two product bound follows by Mertens, with the fixed exceptional primes absorbed into the dimension constant. The squarefree restriction costs o(B_v) uniformly. Indeed for prime squares p^2 dividing q or r sum O_m(H/p^2+1) over z_v<=p<=sqrt(2X). A prime common to q,r divides N and ell. Also ell dividing q or r forces ell dividing N or (m-1)N. These label exceptions are O_m(log X). This proves the required removal bound.

Use delta=.49999 throughout. Before imposing roughness one may force a prime in a fixed band with upper exponent b, on either side, or two primes in disjoint bands on the same side with sum of upper exponents b. Always restrict the forced primes to p>=z_v and to p not dividing Nm(m-1), as is automatic on E_v for large X. Write h for their product, or 1 for no marks. The CRT forces one reduced label residue mod h for each side. For squarefree d supported below z_v the main term for a given side and h is

    M g(d)/phi(h),

with at most 2^omega(d) reduced classes mod mhd, also when m divides d. Take D=X^(delta-b), b=0 in the unmarked case. All moduli are <=m X^delta, and division by m recovers d and the marks uniquely within each band test. There are at most two side choices.

Explicitly, let E(l) be the maximal absolute error of the prime count in the label interval in reduced classes mod l relative to the li main term. For any fixed A, Bombieri–Vinogradov gives sum E(l) <<_{m,A} H/log^A H up to m X^delta, since the fixed power gap absorbs every fixed logarithm. DHR (19)–(20) requires at most a constant times 8^omega(d) after class counting. Cauchy–Schwarz against the unweighted error sum works since E(l)<<H/phi(l) in this range by trivial counting and

    sum_{l<=m X^delta} 64^omega(l)/phi(l) <<_m (log X)^64

by the Euler product. This is o(B_v) for the weighted error after choosing A large. Fixed band partitions do not grow with X. In particular the argument is not an endpoint BV claim.

With f=f_2, F=F_2 the unmarked lower sieve yields

    |E_v|/B_v >= f(v delta) - o(1).

The upper sieve for a band gives at most F(v(delta-b))+o(1) times the sum of forced reciprocal totients in B_v units, plus o(1). This uses the larger sifted family before squarefree removal. For one band (a,b] the two sides cost at most 2 log(b/a)+o(1), and for two disjoint bands the analogous bound is twice the product of their logarithmic masses. This follows from Mertens and the summable difference between 1/(p-1) and 1/p. Every sieve parameter used below exceeds 1 by a fixed margin, so D>=z_v eventually. Continuity absorbs the 2 in z_v.

### 2. Rigorous coupled DHR bounds

The earlier loss came in part from discarding the coupling at moderate parameters. Here is the full comparison algorithm. Denote the two switching points by alpha>beta. Put A=8 exp(2 gamma), R(t)=A sigma_2(t)/t^2. The delay equation from the original seven-factor proof gives

    R(t)=1 for 0<t<=2,
    R'(t)=-2(t-2)^2 R(t-2)/t^3 for t>2.

On the mesh i/10000 up to 10 the kernel increases to 6 and then decreases. R is decreasing and positive. Bound each decrement by step size times the endpoint bounds for the kernel and delayed R separately. The verifier rounds outward in units 10^(-14) and checks positivity. For A it uses 0<gamma-(H_100-log(100)-1/200)<1/120000, the atanh log series and exponential Taylor series with geometric tails, giving 25.377<A<25.379. Thus A/R encloses t^2 F(t) up to alpha.

Now f=0 through beta and (t^2 f)'=2t F(t-1) afterwards. For a cell [x,y] above beta enclose the increment between (y^2-x^2) times the lower bound for F(y-1) and the upper bound for F(x-1). In the possible beta interval allow zero as lower increment. Similarly after alpha use (t^2 F)'=2t f(t-1), with f increasing. For a cell in a possible alpha interval there are three cases:

- Before the switch use A/R(y).
- After the switch use the previous enclosure plus the post-switch increment.
- For a switch inside the cell the new value is at least A/R(x) and at most A/R(y) plus the full upper increment.

Taking the hull of these possibilities is safe even though it allows mutually inconsistent switch choices in successive cells. All delayed arguments were computed earlier. Using f<=1<=F gives a short verification of the unknown switch:

| trial range of alpha | implication at 10 |
|---|---|
| [4.265,5.32] | F(10)<.9973, impossible |
| [5.40,infinity) | f(10)>1.0028, impossible |

The second calculation treats alpha>=10 as a switch at 10, identical on the entire computation interval. Repeat with [5.32,5.40]. In the script fl,fh,Fl,Fh enclose the unweighted functions scaled by S=10^14. The four accumulators scale their t^2 multiples by S times the squared mesh denominator. The increment factor is therefore exactly 2j-1 for cell j. No floating-point value enters the comparisons.

### 3. Positive score

Write W=sum_{p|qr} max(0,1-log(p)/(xi log X)). On E_v, qr<=N^2/4<X^2 gives

    W >= k-2/xi + sum_{p|qr} max(0,log(p)/(xi log X)-1).

Use T=100000, Y=T xi. Partition exponents from floor(T/v)/T to xi, restricting the first bin to primes >=z_v. With i running from floor(T/v) to Y-1, the upper sieve and log(1+1/i)<=1/i give

    limsup sum_{E_v} W/B_v <= U_v
       = sum_i 2 (Y-i)/(Y i) F(v(delta-(i+1)/T)).

Evaluate F at the preceding grid point with an upper enclosure. Evaluate f(v delta) at the preceding grid point with a lower enclosure P_v. With tau=8-2/xi, the score tau-W is nonpositive when k>=8 and always <=tau. Consequently the normalized count has liminf at least P_v-U_v/tau. The certificate divides only after rounding tau down and rounding the cost up. Its results give the table. In particular P_17>.9961 and U_17<2.8574.

### 4. Keep the complementary exclusions together

For i,j in the three stated pairs, sum both sides and bound the incidence mass in B_17 units by

    2 log(1+1/i) log(1+1/j) F(17(delta-(i+j+2)/100)) + o(1).

The three main terms sum to less than .0748. The old two-window witness gives more than .13199 on just (9,14). Here we retain positive arithmetic mass while simultaneously deleting the three events.

Use xi=.42 and replace tau by c=7-2/xi+.33/xi=127/42. The score c-W is nonpositive for k>=8 or for k=7 with excess exponent sum above .33. Any row with a forbidden pair already pays W>=2-.25/.42=59/42 because the largest sum of upper endpoints is .25. Hence removing such a row costs at most 34/21 in positive score. Counting repeated events only increases this upper bound. If R counts the requested restricted rows, then

    liminf R/B_17 >= [c P_17-U_17-(34/21)*.0748]/c > .010.

This discounted removal is stronger than subtracting the full pair population from the reduced-threshold count. The largest-factor and degree assertions now follow by the size of q and r. This proves the proposed partial theorem.

## First unsupported estimate / gaps

For six the analogous threshold at xi=.42 is 7-2/.42=94/42. Even using the certified seven-factor inputs, the resulting lower score is negative. A nonpositive lower bound does not disprove the desired population. The remaining cases include balanced (3,4) and (2,5) configurations outside the deleted bands. We have no uniform estimate removing their full positive score. No conclusion about Lemma Ω, binary Goldbach or an effective starting X follows.

## Quantitative gain (or quantified obstruction)

At the original screen the coefficient increases from .002 to .113. The proof also works with a fourteenth-root cutoff and, separately, with the simultaneous exclusions at the original screen. This is an application of DHR to this label problem. No general improvement to the DHR sifting limit is asserted.

Run the linked Python script with assertions enabled. The finite check uses X=N, m=3,7 when admissible, N=11000002+40000h for h=0,...,324, plus 200000002, 200000008, 200000014 to exercise the other bands. It checked 24,934 E_17 rows, 23,112 restricted rows and 13,624 seven-or-fewer rows among 13,759 E_14 rows. Pair incidences in the stated order numbered 22, 920 and 27. Bin membership, score comparisons and CRT identities were checked by integer powers. The logarithmic floor was checked by rational intervals. No executable Lean was found. These finite tests are separate from the asymptotic proof.

### Independent workflow check, outside the proof

The [bounded run 52149854156](https://github.com/paulbado/Goldbachproof/actions/runs/52149854156) completed on 27 December. Its proposal and audit estimates sum to USD 1.459790 (upper check 3.048546). No rerun was requested. The audit flags the final inequality in the proposed FDA Lean target. Independently substituting its definitions gives

    3a-mu-w-b-2g = 3a-mu-w-3g-2c = 29c.

Thus 30c is false even at t=.72, K=1.67. At c=.001 the minima of the five affine margins in the target, divided by c, over the four rectangle corners are 73/6, 2, 1007/18, 571/18 and 29 respectively. The corrected last comparison is non-strict. This arithmetic check does not supply the required factorable sieve transfer or validate the proposed dispersion theorem. No workflow code was changed.

## Next action

Use the positive restricted score to test an upper bound for the surviving seven-factor patterns, allowing both degree splits. Keep the discounted pair cost and the actual level loss when testing a switching estimate. A proof of six needs a strict margin after that cost.
