import numpy as np
from scipy.optimize import linprog
K=5/3
h=0.01; U=np.round(np.arange(h,1.0,h),4)   # item sizes u=log q/log P in (0,1)
def lamF(t):
    l1=(6-K-3*t)/6
    lf= l1 if l1>=1-t else (5-K-2*t)/5
    return max(1-t,lf)
def Cfun(u, ideal=None):
    if u<=0.5: return 1.0            # Bombieri-Vinogradov: truth
    if ideal is not None: return ideal
    return 2/lamF(u)
def solve(ideal=None, verbose=False):
    cost=np.array([Cfun(u,ideal)*h/u for u in U])   # integral of w(u) C(u) du/u
    A=[];b=[]
    # start with single-type multisets
    for i,u in enumerate(U):
        m=int(np.ceil(K/u-1e-12)); row=np.zeros(len(U)); row[i]=m; A.append(-row); b.append(-1)
    for it in range(400):
        res=linprog(cost,A_ub=np.array(A),b_ub=np.array(b),bounds=[(0,None)]*len(U),method='highs')
        w=res.x
        # knapsack DP: min cost to reach total size >= K (grid units)
        T=int(round(K/h))+1; INF=1e9
        dp=np.full(T+100,INF); dp[0]=0; choice=[None]*(T+100)
        sizes=[int(round(u/h)) for u in U]
        for s in range(1,T+100):
            best=INF;bi=None
            for i,sz in enumerate(sizes):
                if sz<=s and dp[s-sz]+w[i]<best: best=dp[s-sz]+w[i];bi=i
            dp[s]=best;choice[s]=bi
        tgt=int(np.ceil(K/h-1e-9))
        s_best=min(range(tgt,T+99),key=lambda s:dp[s])
        if dp[s_best]>=1-1e-9: break
        row=np.zeros(len(U)); s=s_best
        while s>0:
            i=choice[s]; row[i]+=1; s-=sizes[i]
        A.append(-row); b.append(-1)
    return res.fun, w
lin=sum((u/K)*Cfun(u)*h/u for u in U)
print('Theorem A linear weights cost:',round(lin,4))
for ideal in (None,2.0):
    c,w=solve(ideal)
    lin2=sum((u/K)*Cfun(u,ideal)*h/u for u in U)
    print('profile', 'F+MV' if ideal is None else 'C=2 (parity)', ' LP optimum cost =',round(c,4),' linear =',round(lin2,4))
    print('  w/u at u=.1,.3,.5,.6,.7,.8,.9:',[round(w[int(round(x/h))-1]/x,3) for x in (.1,.3,.5,.6,.7,.8,.9)])
