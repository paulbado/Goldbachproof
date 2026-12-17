# Can a nonconstant triple floor beat the uniform 1/3? (ChatGPT request, issue #1 comment 7795616823)
# Triples of large factors need u1,u2,u3 in (1/2, K-1] (sum <= K), so only pairs with u+v <= K-1/2 matter, and there
# w(u)=0 (w>0 only for u > K-1/r ~ 0.918).  Constraint for a triple: c12+c13+c23 >= 1 - r(K-u1-u2-u3).
# Pairs also need c >= g(u,v) = 1 - r(K-u-v) - w(u) - w(v)  (n=2 rows) and c >= 0.
# LP on a grid (grid points of the triple region), objective = sum c/(uv) * cell area restricted to that region.
# Not rigorous (grid), only to measure the possible gain in J.
import numpy as np, itertools
from scipy.optimize import linprog
from fractions import Fraction
K=5/3; r=1.3355
for n in [24,48]:
    h=(K-1-0.5)/n; pts=[0.5+h*(i+0.5) for i in range(n)]       # cell midpoints in (1/2, 2/3)
    idx={}; 
    for i in range(n):
        for j in range(i,n):
            if pts[i]+pts[j]<=K-0.5: idx[(i,j)]=len(idx)
    m=len(idx); cost=np.zeros(m); lb=np.zeros(m)
    for (i,j),k in idx.items():
        u,v=pts[i],pts[j]; cost[k]=(1 if i<j else 0.5)*h*h/(u*v)
        lb[k]=max(0.0,1-r*(K-u-v))
    A=[];b=[]
    for i,j,l in itertools.combinations_with_replacement(range(n),3):
        if pts[i]+pts[j]+pts[l]>K: continue
        row=np.zeros(m)
        for a,bb in [(i,j),(i,l),(j,l)]: row[idx[(min(a,bb),max(a,bb))]]-=1
        A.append(row); b.append(-(1-r*(K-pts[i]-pts[j]-pts[l])))
    res=linprog(cost,A_ub=np.array(A),b_ub=np.array(b),bounds=list(zip(lb,[None]*m)),method='highs')
    flat=sum(cost[k]*max(1/3,lb[k]) for k in range(m))
    nofloor=sum(cost[k]*lb[k] for k in range(m))
    print(f"grid n={n}: triple-region J with floor 1/3 = {flat:.6f}, LP optimum = {res.fun:.6f}, saving = {flat-res.fun:.6f}, no-floor (infeasible) = {nofloor:.6f}")
Jc=0.12810337; S=0.7070
print(f"reference: total Jc={Jc}, singles {S}; kappa* = {(1-S)/Jc:.4f}")
