# Mixed LP: Theorem A additive weights w(u) on prime powers P^u  PLUS a pair weight c on
# pairs of distinct primes in (sqrt P, P) dividing the row.  Bad row (P-smooth, size P^K):
#   sum_i w(u_i) + c * binom(nb,2) >= 1,  nb = #items with u > 1/2.
# Cost = int w C du/u + c * kappa * J, where J = truth-level pair density and kappa = loss
# factor of whatever bound is used for pair incidences (kappa=1 truth, 2 parity-ideal sieve).
import numpy as np
from scipy.optimize import linprog
from scipy.integrate import dblquad
K=5/3; h=0.01; U=np.round(np.arange(h,1.0,h),4); n=len(U)
J=dblquad(lambda b,a:1/(a*b),0.5,K/2,lambda a:a,lambda a:min(1,K-a))[0]
def lamF(t):
    l1=(6-K-3*t)/6
    return max(1-t, l1 if l1>=1-t else (5-K-2*t)/5)
def Cf(u,ideal): return 1.0 if u<=0.5 else (ideal if ideal else 2/lamF(u))
sizes=[int(round(u/h)) for u in U]; big=[u>0.5 for u in U]
def solve(kappa,ideal=None):
    cost=np.array([Cf(u,ideal)*h/u for u in U]+[kappa*J])
    A=[];b=[]
    for i,u in enumerate(U):
        m=int(np.ceil(K/u-1e-12)); r=np.zeros(n+1); r[i]=m; r[n]=(m*(m-1)/2 if big[i] else 0); A.append(-r); b.append(-1)
    tgt=int(np.ceil(K/h-1e-9)); T=tgt+100; INF=1e9
    for it in range(600):
        x=linprog(cost,A_ub=np.array(A),b_ub=np.array(b),bounds=[(0,None)]*(n+1),method='highs').x
        w,c=x[:n],x[n]
        dp=np.full((T,4),INF); dp[0,0]=0; ch={}
        for s in range(1,T):
            for k in range(4):
                best=INF;bi=None
                for i,sz in enumerate(sizes):
                    kk=k-1 if big[i] else k
                    if sz<=s and kk>=0 and dp[s-sz,kk]+w[i]<best: best=dp[s-sz,kk]+w[i];bi=i
                dp[s,k]=best; ch[(s,k)]=bi
        vals=[(dp[s,k]+c*k*(k-1)/2,s,k) for s in range(tgt,T) for k in range(4)]
        v,s,k=min(vals)
        if v>=1-1e-9: break
        r=np.zeros(n+1); r[n]=k*(k-1)/2
        while s>0:
            i=ch[(s,k)]; r[i]+=1; s-=sizes[i]; k-= big[i]
        A.append(-r); b.append(-1)
    return cost@x, c
print("J =",round(J,4))
for ideal,name in [(2.0,"C=2 parity-ideal singles"),(None,"MV+F singles")]:
    for kappa in [0,1,1.5,2,3,5,8]:
        v,c=solve(kappa,ideal); print(f"{name:26s} kappa={kappa:<4} LP={v:.4f} pair weight c={c:.3f}")
# Continuum certificate (no grid): small weight r*u (u<=1/2), large weight max(0,1-r(K-u)) on (1/2,1), pair weight c=1.
# Pointwise: <=1 large factor u_b => small mass >= K-u_b, so r(K-u_b)+max(0,1-r(K-u_b)) >= 1; no large => rK>=1 (r>=1/K);
# >=2 large => pair term >= 1.  Cost = r/2 + int_{1/2}^1 max(0,1-r(K-u)) C(u) du/u + kappa*J.
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
def ccost(r): return r/2+quad(lambda u:max(0,1-r*(K-u))*Cf(u,None)/u,0.5,1,limit=200)[0]
o=minimize_scalar(ccost,bounds=(1/K,1.5),method='bounded')
print(f"continuum certificate: r={o.x:.4f} singles cost={o.fun:.4f}; r=1/(K-1) gives {ccost(1/(K-1)):.4f}; closes iff kappa < {(1-o.fun)/J:.3f}")
