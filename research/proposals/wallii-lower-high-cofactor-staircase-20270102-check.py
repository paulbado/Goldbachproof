from fractions import Fraction as Q
def exps(rho,sigma,T,t0,h,r,u):
 a=Q(5,3);b=Q(42,25)
 rho,sigma,T,t0,h,r,u=map(Q,(rho,sigma,T,t0,h,r,u))
 return [t0+rho+sigma,T+rho+sigma-h,sigma+(b+h)/2+t0*(2*u-Q(1,2))+rho/2,2*sigma+3*T/2-a/2+3*rho/2,T+rho+sigma-r/2,3*T/8+(b+h+r)/4+3*rho/4+sigma,11*T/8-(a+r)/4+5*rho/4+3*sigma/2,T/2+rho+sigma], u*t0-r
profiles=[
('.30','.018','.70','.60','.065','.118','.20'),
('.35','.012','.65','.56','.055','.096','.18'),
('.40','.004','.63','.55','.044','.086','.16'),
('.42','.002','.61','.53','.039','.078','.16'),
('.44','.001','.59','.53','.033','.066','.13')]
for p in profiles:
 es,mar=exps(*p);print(p,[round(float(e),6) for e in es],float(mar))
for p in profiles:
    es,mar=exps(*p)
    assert max(es)<=Q(".998")
    assert mar>=Q(".002")
    rho,sigma,T,t0,h,r,u=map(Q,p)
    assert Q(".5") < t0 < T and sigma < Q(".5") and 0<u<Q(".25")
# Conditional strip upper .3 profile: q smaller high <=P^.70, low prime d in (.299995,.30].
assert 2/Q(".018")*Q(".000005")/Q(".299995")*(2*Q(".70")-1) < Q(".00075")
# test exact switch on positive odd heights; no reliance on asymptotics.
from math import gcd
ct=0
for N in range(100,220,2):
    P=31
    for j in range(1,11):
      for q in (7,11,13,17,19):
       for s in (1,2,3,5,6):
        if gcd(j*q,s)>1:continue
        r=(N*pow(j*q,-1,s))%s if s>1 else 0
        a,b=N-P-1,N-3
        exact=(b-j*q*r)//(j*q*s)-(a-j*q*r)//(j*q*s)
        actual=sum(1 for n in range(a+1,b+1) if n%(j*q)==0 and (N-n)%s==0)
        assert exact==actual
        ct+=1
print("switch diagnostics",ct)
