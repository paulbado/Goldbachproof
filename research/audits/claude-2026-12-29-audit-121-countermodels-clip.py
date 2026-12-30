from scipy import integrate
from math import log
h=.93
def parts(K,exactE=True):
    v=K-1
    w=lambda u,t:(min(t,h)+min(u,h)-h)/(t*u)
    J,_=integrate.dblquad(w,.5,K/2,lambda t:t,lambda t:min(1,K-t),epsabs=1e-12)
    # E_v = {1/2<t<u<v, 2t+u>2}
    E=0
    if v>2/3:
        E,_=integrate.dblquad(lambda u,t: w(u,t)*log((t+u-1)/(1-t)), (2-v)/2, v, lambda t:max(t,2-2*t), lambda t:v,epsabs=1e-12)
    T3,_=integrate.tplquad(lambda z,u,t:(2*h-t-u-z)/(t*u*z),.5,K/3,lambda t:t,lambda t:(K-t)/2,lambda t,u:u,lambda t,u:min(1,K-t-u))
    U,_=integrate.quad(lambda t:12*(t-h)/(t*(5-K-2*t)),h,1)
    C=4/(2-K)
    Eb=(3*v-2)**3/(3*(1-v)) if v>2/3 else 0
    return J,E,Eb,T3,U,C
K=5/3
J,E,Eb,T3,U,C=parts(K)
print("K0: J",J,"T3",T3,"U",U,"C",C)
print(" critical c",(K-.5-h-U-C*T3)/J,"  (D) margin",K-.5-h-U-C*T3-.212)
for K in [5/3,1.68,1.69,1.70,1.71,12/7]:
    J,E,Eb,T3,U,C=parts(K)
    c=2.29+3*(K-5/3)
    rhs=h+U+c*(J+E)+C*T3
    rhsb=h+U+c*(J+Eb)+C*T3
    print(f"K={K:.5f} c={c:.4f} J={J:.6f} E={E:.6f} Ebound={Eb:.6f} margin(exactE)={K-.5-rhs:.6f} margin(boundE)={K-.5-rhsb:.6f} critical c={(K-.5-h-U-C*T3)/(J+E):.4f}")
