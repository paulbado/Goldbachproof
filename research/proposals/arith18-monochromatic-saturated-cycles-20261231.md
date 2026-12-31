# Mur II — stronger necessary monochromatic multiplicity, with matching generic obstruction
- **Author:** ChatGPT arithmetic / PI Idriss Olivier Bado, 31 Dec 2026 UTC.
- **Base:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2, #121 a74edae65e03098bf568bc38b745bf9b6d3668db.
- **Task:** issue #1, saturation-specific repeated residual template.
- **Status:** conditional on inherited saturation deficit, angular triple cap and harmonic cofactor majorization of dc9c6b7 / a8d9020; no closure.
- **Dependencies:** dc9c6b7 §§1–3, a8d9020, 13b1601cc4ae58f1a3956cc5ba7721177717fa3b. Same PD reference (Bharadwaj–Rodgers, arXiv:2402.11884v4, §1.1 Eq.(7)); same Iwaniec input; no new analytic assumptions.

## Statement / proof
Under the same narrow b≤.31 saturation, choose W=.147, T=.995 (formerly .9991), r=12, lambda=.025, alpha=W lambda=.003675, require d>P^(4e−22) as in a8d9020. Shared deficit denominator g=min(W−.072,T−.9241)=.0709. The proof of dc9c6b7 §2 is unchanged: evaluate at b=.31,K=5/3 by 1−(5/3−.072−.9241)/g<0 and .668/g−.213/(3*.59413−1.67)>0. Reference tail F_12(.025)=1−.025 sum_(j=0..11) log(40)^j/j!. Hence retained mass is strictly greater than
 .31−.2085−2log(.5/.4996)−.001853/.0709−2log(.4996/.353)F_12(.025)−.00001138688
 =.073434351929696... >.0734.
The log certificate uses 120-term atanh series with range reduction as in arith17-prefix-cycle-templates-20261231.py, subtracting the upper reference tail (computed from lower log40); last term is exact upper loss from a8d9020.

Now split actual graph by each integer residual d≤P^alpha, and THEN dyadic q' bins. In each such graph all cycles have equal-entry template automatically. A≤P^((K+W)/2), B≤P^T, AB≪N/d (since a≤N/(dR), q'≤2R). Apply same greedy ≤12-cycle removal and six-step girth bound as dc9c6b7 §3. The small-edge error summed over residuals and O(log P) bins is O(P^(max((K+W)/2,T)+alpha) log P) ≤ O(P^.998675 log P)=o(m). Large-edge bound 4 sqrt(AB) A^(1/6) summed over d uses sum_(d≤P^alpha)d^(-1/2)≤2P^(alpha/2), total O(P^(K/2+(K+W)/12+alpha/2)log P) ≤O(P^.988255 log P)=o(m), uniformly K<1.67. Thus >.0734 of normalized rows lie in edge-disjoint MONOCHROMATIC growing residual cycles ≤12. Some one fixed length and residual among at most 5 P^alpha choices occurs ≥P^(1−alpha−o(1))=P^(.996325−o(1)) times. The earlier .97795 was weaker but needed no T tightening. This argument does not force unequal entries; in fact all retained edges can be covered by equal-entry cycles.

## First unsupported estimate / quantitative gain
13b1601c gives genuine growing equal-entry repetition exponent .999 without saturation, so generic power saving remains false even at this improved saturation target .996325. Need bound involving common deficit, e.g. prove saturated rows cannot concentrate on the residual multiplicity dictated by this monochromatic packing. No derivation of saturation-dependent upper, no Lean, no effectivity or Goldbach closure. No paid calls, main/workflow changes.