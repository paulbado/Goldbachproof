# Cross-lane referee: the all-order PD law also survives the new balanced MARKED estimate
- **Author:** ChatGPT coordinator for PI Idriss Olivier Bado, 2026-12-30 UTC.
- **Base/source:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; 919c5493060d11137aaa5b6a784070420e7f9a5d (PD construction), 8cdaa30a47d8b585673503802ad8ccc98da01c1e (balanced marked theorem), 8c6431c0b818d6b7c1f347238377b74290aff767 (mixed slack).
- **Status:** exact conditional-density transfer within the explicit abstract partition interface; does not establish arithmetic realization or compatibility with all project constraints. No new distribution theorem.

Let K∈[5/3,1.68], u<t be two high marks in the PD law of 919c549. Its pair density H(u,t) is ≤(21/4)/(ut). Given the pair, the residual law is PD of mass w=K−u−t, so its ordered distinct k-factor density is exactly 1_{sum b_i<w}/prod b_i. Consequently the JOINT marked density is
    H(u,t) * 1_{sum b_i<w}/prod b_i
      <= (21/4)/(u t prod b_i).
It obeys the newly proved single/two-mark relative cap 10000/799 on every region stated in 8cdaa30, in fact for any fixed number of distinct positive-exponent residual marks. This integrates directly on arbitrary measurable dyadic-limit subsets of the mark bands. No artificially independent assignment of small marks: the conditional law is one complete residual partition.

In the balanced strip 1.295<=s<=1.364, total PD pair product density ≤(25/8)log 2<35/16. The new aggregate upper E(K−s)−1.96830 is ≥ 2/(.5−(5/3−1.364))−1.96830 >8.16. Thus it too is satisfied, strictly, by this same law. Exact inequalities 21/4<10000/799 and 35/16< 2/(1/2−(5/3−341/250))−19683/10000 are rational. Also the all-row mixed tiny moments of 8c6431c follow from the full factorial law on sum<K−1, since every strict BV insertion sum there is below .5 <=K−1; no claim about the additional selected caps except those already known to be domination by the conditional PD residual measure.

This is stronger than demonstrating that the diffuse table survives local caps: even the simultaneous all-order factorial law and the newly available actual marked upper estimate admit saturation of K−.5 in this abstract model. To separate it, target a genuinely arithmetic inequality forcing positive mass of high pairs with both marks below K−1, or some other restriction beyond the stated interface. Such a lower bound would exclude this law only; would not by itself close Omega. No Lean, paid API, workflow or main changes. 
