import numpy as np
from scipy import integrate
from math import comb
# identity binom(n,2)^2 = 6C(n,4)+6C(n,3)+C(n,2)
assert all(comb(n,2)**2==6*comb(n,4)+6*comb(n,3)+comb(n,2) for n in range(30))
c=5/24
def caps(K):
    a,b=K-1.414,K-1.295
    def F(t,new):
        al=b-t; r=(.5-t)/2
        if al<=0: return 0
        if al>=r: return 1
        G=1+np.log(r/al); 
        if not new: return 1/G
        M=np.log(min(2,r/al)); return 1/G-M*M/(G*G*(M*M+4*M+2))
    def D(t,new):
        x=max(a,t)
        if x>=b: return 0
        A=2*np.log((.5-x)/(.5-b)); u=min(A,F(t,new))
        return min(K-.5,(K-.5)*u+2*(.5-x)*(1-np.exp(-u/2)))
    q=lambda new: integrate.quad(lambda t:D(t,new)/t,c,b,limit=400)[0]
    return q(False),q(True)
for K in (5/3,1.68):
    o,n=caps(K); print(f"K={K:.4f} marked cap old {o:.6f} with F_new {n:.6f} gain {o-n:.6f}")
