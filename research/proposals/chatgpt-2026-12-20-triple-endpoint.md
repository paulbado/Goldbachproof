# The finite-size correction for the exact third layer

**Wall II · 20 December 2026 · pure triple calculation at fixed height**

[Directed checker](../../scripts/triple_endpoint_20261220.py) · [Profile](chatgpt-2026-12-20-marked-pairs.md)

Use the fifteen cells of the linked note, with the same cutoffs $b$. Write $L=\log P$, $M=P/L$, $t_q=\log_P q$ and set
$$
 \mathcal T_b=\{n\le P:\Omega(n)=3,\ P^-(n)>P^b\}.
$$
For prime moduli $\sqrt P<q\le P$ define
$$
 E_3=\frac1M\sum_q t_q\sum_{n\in\mathcal T_{b(t_q)}}
 (1/q-\mathbf1_{q\mid N-n}),\quad
 X_3=\frac1M\sum_q t_q\sum_{n\in\mathcal T_{b(t_q)}}
 \mathbf1_{q\mid N-n}.
$$
Uniformly in $N$, using the classical prime number theorem with error $O_C(x/\log^C x)$ for every fixed $C$, we have
$$
 E_3=R-\frac{A}{L}-\frac{B}{L^2}-X_3+O(L^{-3}),
$$
with the following strict bounds.

| Constant | Lower | Upper |
|---|---|---|
| $R$ | .9440501394851939 | .9440501394851940 |
| $A$ | .2480447391122527 | .2480447391122528 |
| $B$ | 1.1279933628484072 | 1.1279933628484073 |

In particular $E_3<R-.24804/L-1.12799/L^2$ for all sufficiently large $P$. Both corrections have the favorable sign separately on every cell. They vanish in the limit. The calculation sharpens the reference and does not give a positive lower bound on $X_3$.

## Proof

For one cell $(a,a+1/30]$, partial summation gives $\sum_q t_q/q=1/30+O_C(L^{-C})$ with $q$ in the cell. Replacing the count of triples by one sixth of the ordered count costs $O(P^{1-b})$ since a repeated prime forces divisibility by $p^2$ with $p>P^b$. Replace the three prime sums in turn by integrals of $dx/\log x$ on the same product domain. For each replacement the other two variables $v,w$ are fixed and the end points lie between $P^b$ and $P/(vw)$ when the range is nonempty. The error is $O_C(P/(vwL^C))$. Summing or integrating $1/(vw)$ costs at most $O(L^2)$, so all errors can be made $O_J(PL^{-J})$ for any fixed $J$.

Write $s$ for the log of the product and $v_i$ for the logarithms of the three variables. On $v_i\ge bL$, $\sum_i v_i=s$, the ordered integral divided by six has density
$$
 \frac{e^s}{6}\int\frac{dv_1\,dv_2}{v_1v_2v_3}
     =\frac{e^s}{s} H_3(s/(bL)),\qquad
 H_3(y)=\frac12\int_1^{y-2}\frac{\log(y-1-x)}x\,dx .
$$
Indeed, multiply by $s$ and sum the three identical integrals obtained by cancelling one $v_i$. Differentiation yields $H_3'(y)=\log(y-2)/(y-1)$ and $H_3(3)=0$, as in the earlier recurrence.

With $F_b(w)=H_3(w/b)/w$, the normalized count is
$$
 \frac{|\mathcal T_b|}{M}=\int_0^{(1-3b)L}e^{-v} F_b(1-v/L)\,dv+O(L^{-3})
 =F_b(1)-\frac{F_b'(1)}L+\frac{F_b''(1)}{L^2}+O(L^{-3}).
$$
The third derivative is bounded on each $[3b,1]$. Integrating the Taylor polynomial uses the moments $0!,1!,2!$ and the exponential tail is negligible. Thus $R,A,B$ are the sums over cells divided by 30 of $F_b(1),F_b'(1),-F_b''(1)$ respectively. Writing $y=1/b$, $t=y/(y-1)$ gives
$$
 F_b(1)=H_3(y),\quad F_b'(1)=t\log(y-2)-H_3(y),\quad
 -F_b''(1)=2F_b'(1)+t^2\left(\log(y-2)-\frac{y-1}{y-2}\right).
$$
The checker evaluates
$$
 H_3(y)=\tfrac12\big(\log^2(y-1)-\log^2 2\big)
    +\operatorname{Li}_2(1/(y-1))-\operatorname{Li}_2(1/2)
$$
by positive power series and geometric tail bounds. The identity follows by differentiation at $y>3$ and evaluation at $3$. It uses only rational arithmetic, 72 terms for the dilogarithm on $[0,1/2]$, and 72 terms of the inverse hyperbolic tangent series after binary range reduction for the logarithm.
