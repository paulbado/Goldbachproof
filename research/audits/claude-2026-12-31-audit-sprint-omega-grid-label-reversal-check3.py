from mpmath import mp,quad,log,mpf
mp.dps=30
S0=mpf(597)/400; U0=mpf(9)/16; d=mpf(1)/3000; C=mpf(20000)/1599
def masses(Km,tau):
    x=Km-d; a=S0/2; b=x/2; c=S0-U0
    lo=quad(lambda t: log(t/(S0-t))/t,[a,tau])
    hi=quad(lambda t: log(t/(S0-t))/t,[tau,b])+quad(lambda t: log((x-t)/(S0-t))/t,[b,c])+quad(lambda t: log((x-t)/U0)/t,[c,1])
    return lo,hi
print('reversal')
for Km,tau,fr in [(mpf(5)/3+mpf('.0001'),'.7695',.5968),(mpf(5)/3+mpf('.001'),'.7705',.5927),('1.67','.7732',.5811),('1.675','.779',.5514),('1.68','.7847',.5140)]:
    Km=mpf(Km);tau=mpf(tau); lo,hi=masses(Km,tau)
    f=1-hi/(mpf('.149')-C*lo); print(float(Km),float(tau),'lo',float(lo),'hi',float(hi),'frac',float(f),'>',fr, f>fr, 'tau_min',float((Km-1)*15/13))
print('ref 42/25: lo<=',102733689691/40000000000000,' hi<=',56778627733611/1e15, 'Clo',float(C*masses(mpf(42)/25,mpf('.7847'))[0]))
print('variance')
for Km,tau,bd in [('1.6775','.8132',.1464),(mpf(5)/3+mpf('.001'),'.8014',.1165)]:
    Km=mpf(Km);tau=mpf(tau);lo,hi=masses(Km,tau); print(float(Km),float(tau),float(C*lo+hi),'<',bd,'tau_min',float(6*(Km-1)/5), 'margin1',float(1-Km+(mpf(5)/6)*tau))
# Kmax=1.68 best tau in (.816, (5/3-d)/2)
import numpy as np
Km=mpf('1.68'); best=min((float(C*masses(Km,mpf(t))[0]+masses(Km,mpf(t))[1]),t) for t in np.linspace(.8161,.833,40)); print('1.68 best',best)
