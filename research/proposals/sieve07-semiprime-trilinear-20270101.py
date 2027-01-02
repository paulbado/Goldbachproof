import cmath, math
from fractions import Fraction as F
maxerr=0; cases=0
for s in [3,5,7,11,13,17,19,23,29]:
    E=[cmath.exp(2j*math.pi*x/s) for x in range(s)]
    Kl=[sum(E[(x+z*pow(x,-1,s))%s] for x in range(1,s))/math.sqrt(s) for z in range(s)]
    for a in range(s):
        for b in range(s):
            for z in range(s):
                got=sum(Kl[a*u%s]*Kl[b*u%s]*E[-z*u%s] for u in range(s))/math.sqrt(s)
                if a and b:
                    if z:
                        inv=pow(z,-1,s)
                        rhs=E[(a+b)*inv%s]*Kl[a*b*inv**2%s]-1/math.sqrt(s)
                    else: rhs=(s*(a==b)-1)/math.sqrt(s)
                elif a or b:
                    rhs=-E[(a+b)*pow(z,-1,s)%s]/math.sqrt(s) if z else 0
                else: rhs=(not z)/math.sqrt(s)
                maxerr=max(maxerr,abs(got-rhs)); cases+=1
assert maxerr<1e-11
print("local identity tests",cases,"max complex error",maxerr)
for t in [F('0.523'), F('0.5235'), F('0.52374'),F('0.524')]:
    old=max(min((1-(F(3,2)+F(1,4*j))*t)/(2-F(2,j)),(F(1,2)-(F(1,2)+F(1,2*j))*t)/(2-F(2,j)),t/4) for j in range(2,8))
    tri=min((1-t)/4, 1-F(27,16)*t)
    print("t",float(t),"moment",float(old),"tri",float(tri),"gain",float(tri-old))
