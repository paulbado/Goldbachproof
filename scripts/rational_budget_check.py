# Exact integer-arithmetic checker for the K=5/3 weighted-pair budget (ChatGPT cross-review of e394fbb on PR #11).
# Upper bounds (rigorous, no floating point):
#   singles S = r/2 + int_{1/2}^1 w(u) * 2/lambda_F(u) du/u,   w(u)=max(0,1-r(K-u)), K=5/3, r=2671/2000
#   pairs   Jc = int_{1/2<u<v<1, u+v<K} max(1/3, 1-r(K-u-v)-w(u)-w(v)) du dv/(uv)
# Grid u=i/400. Monotonicity: w increasing, lambda_F decreasing, 1/u decreasing; the pair kernel is bounded by
# taking (i+j+2)/400 in the linear part and the lower endpoints in -w(u)-w(v). Every cell term is rounded UP to 1e-10.
from fractions import Fraction as Fr
K=Fr(5,3); r=Fr(2671,2000); G=400; Q=10**10
def ceilQ(x):  # round Fraction up to a multiple of 1/Q
    n=-((-x.numerator*Q)//x.denominator); return n
def W(i): return max(0,2400000-2671*(2000-3*i))                      # = 2400000*w(i/400)
def F(i): return max(36000-90*i, min(26000-45*i, 24000-36*i))        # = 36000*lambda_F(i/400)
# sanity: formulas match the definitions in scripts/pair_weight_lp.py
for i in range(200,401):
    t=Fr(i,G); l1=(6-K-3*t)/6; l2=(5-K-2*t)/5
    lam=max(1-t, l1 if l1>=1-t else l2)
    assert Fr(F(i),36000)==lam and Fr(W(i),2400000)==max(0,1-r*(K-t))
assert all(W(i)<=W(i+1) for i in range(200,400)) and all(F(i)>=F(i+1)>0 for i in range(200,400))
S_units=ceilQ(r/2)
for i in range(200,400):
    S_units+=ceilQ(Fr(72000*W(i+1), 2400000*i*F(i+1)))
J_units=0
for i in range(200,400):
    for j in range(i,400):
        if 3*(i+j)<2000:
            C=max(800000, 2400000-2671*(2000-3*(i+j+2))-W(i)-W(j))
            J_units+=ceilQ(Fr(C,2400000*i*j))
S=Fr(S_units,Q); J=Fr(J_units,Q)
print("S  <=",S_units,"/1e10 =",float(S))
print("Jc <=",J_units,"/1e10 =",float(J))
print("S+2Jc    <=",float(S+2*J))
print("S+2.23Jc <=",float(S+Fr(223,100)*J), "<1:", S+Fr(223,100)*J<1)
kstar=(1-S)/J; print("certified kappa* >=",float(kstar),"  theta >=",float(2/kstar))
