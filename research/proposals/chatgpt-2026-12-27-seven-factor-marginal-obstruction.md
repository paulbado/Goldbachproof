# Seven is sharp for the fixed-screen one-prime inequalities, and a two-prime estimate separates the witness

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, fixed multiplier, PR #139
- **Date:** 2026-12-27
- **Base commit:** `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a` on main. Research source `6bcb7339b103184d3242097b16977c13d2f254d8`, proof `b07a9fda2e9d45f333ad938a61a6eee40d670c4e`.
- **Task ID:** issue #1 / Wall II / fixed-screen reduction from seven to six
- **Status:** proposal, with an exact certificate for the limiting inequalities and a separate analytical pair bound. Independent review pending.
- **Assumptions:** Same fixed odd prime m, even X<=N<2X, m not dividing N, and either 3|N or m not congruent to 2 modulo 3. Limits are taken with m fixed. The obstruction is a statement about measures on exponent profiles. For the arithmetic comparison use the weighted Bombieri–Vinogradov estimate proved in PR #139 (four-mark note §3) and the limiting Selberg denominator in the seven-factor note §§2–3. The DHR inputs are Diamond–Halberstam, *A Higher-Dimensional Sieve Method*, Theorem 9.1 and Chapter 6, as transcribed in Franze–Kao, [§4, (19)–(23)](https://arxiv.org/pdf/1812.11280#page=5), and the DHR value beta_2≈4.266 from Franze, [Table 1](https://arxiv.org/pdf/1012.3809#page=2). Only beta_2>4.25 is needed here.
- **Dependencies:** [Seven-factor population](chatgpt-2026-12-27-joint-seven-factor-population.md), [singleton bounds](chatgpt-2026-12-27-root-mesh-negative-singleton-sector.md), [rational certificate](../scripts/chatgpt_seven_factor_marginal_obstruction.py). The finite table in the certificate is part of the construction. It requires only the Python standard library.

## Statement

Keep the notation of the seven-factor note. For an eligible label ell, q=(N-ell)/m, r=N-q, ell prime in (H/2,H], H=floor(X/log^3 X), both sides are z-rough with z=(2X)^(1/17) and ell*q*r squarefree. All counts below are normalized by M V_N(z), denoted by B. The earlier positive seven-factor bound raises a specific question. Can reweighting the contributions of individual prime factors force six factors?

**Answer for the following relaxation.** Let a profile consist of two lists of real exponents t>=1/17 with sum 1 on each side. These are the limiting size conditions because log(q)/log X and log(r)/log X tend uniformly to 1. Let a nonnegative measure on profiles have total mass P and first marginal measures nu_q and nu_r, counting all prime exponents on the indicated side with multiplicity. Set s(t)=17(1/2-t). Impose

    f_2(8.5) <= P <= min(F_2(8.5),1/Sigma(8.5)),
    f_2(s(t)) dt/t <= d nu_n(t) <= min(F_2(s(t)),1/Sigma(s(t))) dt/t
        on 1/17 < t < 1/2, for each n=q,r.                         (1)

Sigma is the dimension-two Selberg denominator function of the seven-factor note. For sieve statements phrased only at s>=1 one may drop the DHR requirements below 1, retaining the Selberg upper bound and zero lower bound. The construction satisfies even the displayed functional extension. These are separate one-prime interval bounds, with the limiting BV exponent 1/2. One can first use any fixed smaller exponent and then pass to the limit on compact interior bands by continuity. No estimate at the BV endpoint itself is required. At exponents >=1/2 this relaxation imposes only the size conditions. For real rows the marginal bounds on fixed interior bands follow by the single-prime CRT argument of the base notes, using one of the two signs at a time. The removal loss is negligible since each row contributes at most 34 incidences. The measure inequalities here concern the limiting continuous relaxation.

There exists a probability measure satisfying (1) supported entirely on profiles of degrees (3,4) and (4,3). Its marginal on **each** side is exactly dt/t for 1/17<t<1/4. Consequently (1) and the individual side sums alone cannot prove even a positive limiting mass with at most six total factors. This includes any valid linear combination of these inputs with arbitrary bounded signed one-prime weights, even weights differing between the two sides. Together with the Richert calculation at the source commit this places the integer threshold at seven in this relaxation. The assertion is specific to this fixed screen and these inequalities.

There is an arithmetic constraint that the witness violates. For i=7,18 let J_i=(i/100,(i+1)/100]. Count, on the same side, one divisor prime with exponent in J_7 and another in J_18, with both choices of side included. Write D for the sum of these counts divided by B. Then

    D(witness) = 0.098646,
    limsup D(arithmetic) <= 0.027597175.                            (2)

Thus even a pair of disjoint exponent bands with product <=X^.27, well inside the distribution range, detects information lost by all of (1). A second witness, with exactly the same marginal measures, realizes zero occurrences. By convex mixing, even specifying this particular pair count anywhere in the whole arithmetically allowed interval [0,.027597175] does not suffice to force six factors from (1).

## Proof or derivation

### 1. Construct two lists with the required sums

Write I_i=(a_i,b_i] where a_i=max(1/17,i/100), b_i=(i+1)/100 for 5<=i<=49. Boundaries are null for all the observed marginals. Call bins i=5,...,24 low. Put L_i=2 log(b_i/a_i). Work first with the sum of the two marginal measures.

Construct one four-factor list from the 23 rational masses in the certificate's dictionary `weights` (units of one millionth), augmented by masses x and y at (6,14,37,41) and (6,28,28,36). For a bin tuple T write n(T) for its number of low coordinates. Choose x,y by

    x + y = 1 - sum_fixed w_T,
    2x + y = sum_{i=5}^{23} L_i + L_24/2 - 1 - sum_fixed n(T) w_T.

These give x≈.04020897135 and y≈.03143802865, both positive. Every four-tuple sums to 98 in bin indices and has all entries >=6, with none equal to 24. For T=(i,j,k,l), use independent uniforms U,V in (0,1) and take

    (i+U, j+1-U, k+V, l+1-V)/100.

The sum is exactly 1, and each coordinate is uniform on its own bin. Repeated bin indices have the correct multiplicity. Almost surely all four exponents are distinct. Write C_i for the mean number of entries in bin i in this list.

To complete the required low density use the residual functions

    h_i(t)=2/t-C_i/(b_i-a_i) on I_i,   R_i=integral h_i=L_i-C_i.

For every low bin the certificate checks C_i b_i/[2(b_i-a_i)]<.981. The functions are therefore positive. The two equations for x,y and C_24=0 give

    sum_{i=5}^{23} R_i + R_24/2 = 1.

Construct a three-factor list independently. With probability R_24/2 use two independent draws from h_24/R_24. Otherwise select a bin i=5,...,23 with unconditional probability R_i and draw the first exponent with density h_i/R_i. Choose the second exponent uniformly on a high bin j according to this rule:

    i=5        j=43
    i=6        j=41 with probability 1/4, j=42 with probability 3/4
    7<=i<=23   j=48-i.

In each case the two upper endpoints sum to at most 1/2. The third exponent is 1 minus the first two, hence strictly greater than 1/2 almost surely. For the double draw in bin 24 the same conclusion holds. Each list now has sum 1. Assign the lists to the two sides by an independent fair swap. This gives a symmetric measure of mass 1, with exactly seven factors almost surely. The low-bin sum of marginal densities is 2/t by construction, giving dt/t on each side.

### 2. Verify the continuous high-band bounds

The total-mass constraints and the low-bin bounds follow from f_2<=1<=F_2 and Sigma<=1. For t>=1/4, s(t)<=4.25<beta_2<=alpha_2, so f_2(s)=0 and F_2(s)=1/Sigma(s). For high bin j let H_j be the mean count contributed there by the first two entries of the triple. The total density before the fair swap is constant, (C_j+H_j)/(b_j-a_j). As in the base note set

    I(u)=0 for u<=2,  I(u)=log(u/2)+4/u-2/u^2-3/2 for u>2,
    L_F(s)=25.35/[s^2 (1-2 I(min(s,4)))].

From the Sigma delay equation, Sigma(s)<=s^2[1-2 I(min(s,4))]/(8 exp(2 gamma)), with equality in the functional expression up to 4. Hence 1/Sigma(s)>=L_F(s). Since Sigma is nondecreasing and s is decreasing in t, a sufficient bound in bin j is

    C_j+H_j <= 2(b_j-a_j) L_F(s(a_j))/b_j.

The rational check proves a stronger inequality, with the right side multiplied by .81 and L_F replaced by min(8.9,L_F). The maximum ratio to this capped right side before multiplication by .81 is below .802. The cap is just a conservative choice for the construction. This proves both bounds in (1) after the fair swap. The certificate evaluates logs using a positive atanh series and geometric remainder, with sign-aware bounds for x,y,C_i,R_i. Its floating outputs are for display only.

This argument also shows why the obstruction survives arbitrary changes of one-prime weights within (1). The same probability measure realizes the inequalities simultaneously on every subinterval. Integrating any proposed pointwise minorant for the degree-at-most-six indicator against it gives a nonpositive result. The measure is an abstract feasible point, with no claim of lifting to an integer N or realizing the CRT constraints.

### 3. Separate the witness by an arithmetic two-prime estimate

In the model the triple never contains both bins 7 and 18. Exactly one four-tuple, (7,18,32,41), contains both, with weight .098646. The fair swap preserves the total, proving the first part of (2).

For actual E_z rows force distinct primes p in the band J_7 and v in J_18 (exponents measured to base X) on q or on r. They avoid Nm(m-1) for large X, because gcd(q,r)=1 and m is fixed. Both exceed z. Each choice of side fixes a reduced residue modulo mpv. The two possible residues correspond to ell=N and ell=(1-m)N modulo pv, in both cases with ell=N modulo m. The disjoint prime bands identify p and v uniquely. Sift qr by primes <z using the Selberg square from the source note, with Y=X^((.499-.27)/2). For d|P(z), d<=Y^2 the modulus mpvd<=mX^.499 determines (p,v,d) after division by m. The two choices of side and the reduced CRT counts cost at most 2 times 2^omega(d) classes. Squared Selberg coefficients cost at most 3^omega(d). The same weighted BV argument then gives an o(B) error uniformly over N. Enlarging to F for the upper bound keeps the exclusions p,v coprime to Nm(m-1).

By Mertens the leading forced factor is at most 2 log(8/7) log(19/18)+o(1). The limiting Selberg parameter is s=17(.499-.27)=3.893. Here Sigma(s)=s^2(1-2I(s))/(8 exp(2 gamma)) exactly. Using 8 exp(2 gamma)<25.4, the resulting certified bound is

    limsup D <= 2 log(8/7) log(19/18) * 25.4/[s^2(1-2I(s))]
              < .027597175.

This gives a strict separation exceeding .0710488 in units of B. No joint independence assumption is involved.

### 4. An exact change of coupling that preserves all first marginals

Use the integer table named `trade` in the certificate. For each four-tuple T add trade[T]/34,000,000 to its original probability (taking missing entries as zero). The two irrational weights x,y are unchanged. Exact integer and rational checks show

    sum_T trade[T] = 0,
    sum_T multiplicity(i,T) trade[T] = 0  for every i,
    w_T + trade[T]/34,000,000 >= 0  for every T.

Every affected tuple has index sum 98 and uses bins 6 through 41 excluding 24. Hence the same uniform-coordinate construction gives valid four-factor lists. The mean bin counts C_i stay unchanged. This preserves the full continuous four-factor marginal, the residual densities defining the triple, and therefore both one-prime marginals even above 1/2. The total mass at tuples containing both 7 and 18 becomes exactly zero. The triple law is unchanged and contributes zero to this statistic.

For any d in [0,.098646], mix the first witness with probability d/.098646 and this second witness with the complementary probability. Its degree is always seven, each side keeps its full first marginal, and the combined pair statistic equals d. Taking d anywhere between 0 and the arithmetic upper bound in (2) proves that adjoining that bound to (1) cannot yield six factors. This includes the exact total of that one pair statistic if it is supplied within the permitted interval. It does not include the entire two-dimensional distribution within those bins. The tables were found by linear programming, with the rounded solution then converted to exact constraints. The verifier does not invoke the optimizer.

## First unsupported estimate / gaps

The added two-prime inequality excludes the first witness. The second witness and their mixtures show explicitly why that one constraint is insufficient. To force six factors by this route one needs an incompatible collection of arithmetic constraints for *all* feasible profiles of degree >=7, or a positive dual minorant using additional information. A different roughness threshold, conditioning on the least prime, switching, or additional joint estimates are outside the obstruction. This result supplies no new prime-pair lower bound, effective threshold, or proof of Lemma Ω.

## Quantitative gain (or quantified obstruction)

The fixed-screen first-moment barrier is certified for both sides simultaneously with exact marginal equality below exponent 1/4. A same-side second moment separates the constructed distribution by more than .0710488. The accompanying script also checked 82,760 true eligible rows at X=N in the range 25,000 to 1,200,000 with step 110 and m in {3,7}, skipping inadmissible inputs. It found 1,508 degree-(3,4) or (4,3) rows and 962 same-side incidences in these bands. Integer-power interval tests and the product-residue identities passed. This diagnostic does not validate asymptotic counts. No Lean executable was available.

## Next action

Test joint incidence constraints in several disjoint two-prime bands against the full degree >=7 profile class. Keep the actual prime-label sieve errors separate from the profile feasibility calculation.
