# Mur II: strict I-band certificate from complementary local zero-kernel caps

- PI Idriss Olivier Bado; coordinator/referee lane; 31 Dec 2026 UTC.
- Main source 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; start sprint head 08aa90641015f470e0a30fb38f75b3296a4e3fcc.
- New inputs f07d5e8520236c995c0dc6a7c1b2d8c6ac425291 (JZ-MIX high t), 54d716e2efe74d867f9c55b4bc4941172a650527 (BZ-MIX balanced complement); exact margin verifiers 604ddabb6a105f86de1d2506d34a2d94b7d6b0c6/c423cb50ec0b5820bb0493466a90b8b47df6d85e. Inherited arithmetic reduction a34197046a248dc80f67abe679416f5fb7d208c0.
- Status: exact transfer conditional on both newly proposed dyad caps and their inherited reduction, which remain pending independent full analytical audit. No Wall II/Omega/Goldbach closure or effective P0; Lean unavailable.

## Statement
Uniformly for K=log_P N in [5/3,42/25], let h(u,s) be normalized limiting unordered pair density, .5<=u<=t=s-u, s∈I=[1.291,1.414]. The proposed caps give
    h(u,s)<=(20000/1599)/(ut) if t>=.6801,
    h(u,s)<=(4000/119)/(ut) if t<=.6801.
The enlarged exponent neighborhoods cover the boundary. The weighted I mass then satisfies
    W_I <= 899110794673/10^12 < .9
    7/6-W_I >= 802667615981/(3*10^12) > .26755.
This also bounds the margin against K-.5, since K-.5>=7/6. Importantly, NEITHER short-residual marks nor marked BV switch, old MIX polygons, regional cuts, F27 or gcd cycles are needed. This conditionally excludes every donor insertion confined to I and requiring weighted mass at least 7/6, even after arbitrary relocation inside I. It does not exclude transfers using s outside I or close the global objective.

## Proof and exact verifier
Grid (u,s) of width 1/D, D=4000. Take j=5164,...,5655 and i>=2000 with 2i<j+1; include full boundary cells to upper-bound triangle. On a cell, ut>=min(i(j-i),(i+1)(j-i-1))/D² by monotonicity in s and concavity in u. Use high-t coefficient exactly when (j-i-1)/D>=.6801 (whole cell); otherwise use larger cap 4000/119. Multiplying by s<=(j+1)/D and area D^-2 gives upper cell mass coeff*(j+1)/(D*den); sum after upward rounding at denominator 10^12. Exact high-t contribution .773679993089, remaining .125430801584, total .899110794673. Companion script executed, asserts total<.9 and gap>4/15. No float in inequalities.

## Referee check
Reopened primary MV Ch28 Thm28.3 eqs (28.11),(28.12), Cor28.4, author's slides p18: https://personal.science.psu.edu/rcv4/597-5f25/Class597-28.pdf. Aggregate primitive-character N2 bounds indeed have pure log losses, d=3/(1+h), Huxley max(2+eta,3/(2-3h)) for h<=1/3, 12/5 globally. Checked algebra: D=K-1+.00001+2a, z=K-s-x, 3z-D>=.07362333 for a+x<=.0595; convex combination 2h E2+(1-2h)E3 cancels s exactly in positive-additive branch. At h=.25 maximum -.011994+.2*.0595=-.000094; derivative above .25 negative. Near-one E3<=-.14h-.42a-x preserves harmonic e,c sums and conductor suppression. K-dependent height essential. Same-zero Chebyshev covariance valid only for SAME chi and tau sign; prime-power correction needs hybrid L² paired with other prime/cofactor polynomial. Full congruence decomposition, smoothing, conductor weights, explicit-formula contour and uniform errors still require independent line-by-line review; no blanket certification of inherited analysis.

## First lock
Full analytic audit of both caps and inherited squarefree/Mellin/Selberg reduction, then integrate W_I<.9 into actual global V_(16,rest)^+<=.296 with complementary s bands and coupled deficits. No addition of cycle-gcd or F27 gains. Hughes reflection not used. No main/workflow changes, paid calls or reruns.
