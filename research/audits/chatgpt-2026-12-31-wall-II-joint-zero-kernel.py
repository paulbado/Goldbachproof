from fractions import Fraction as F
j = F('0.001')
Klo=F(5,3); Khi=F('1.68'); T=F('0.68001')
D=T+2*j
u0=F('0.4999'); t0=F('0.68005')
s0=F('1.2909'); s1=F('1.4141'); ssplit=F('1.365')
d=F(12,5); d_hi=F(15,7)
lam=F('0.1599')
z0=Klo-s1-j
E2base=F(1,5)*(F(3,4)*d*D-s0)
E2pos=F(1,5)*(F(3,4)*d*D-ssplit)+(D-2*(Klo-ssplit-j))/4
checks = {
 "k3-length":3*z0-D,
 "k3-high-s":ssplit-F(5,6)*d*D,
 "k3-high-beta":s0-F(5,6)*d_hi*D,
 "k2-no-additive":-E2base,
 "k2-positive-additive":-E2pos,
 "k2-positive-slope":F(1,2)-F(1,5),
 "prime-power-error":min(F(3,2)*u0-D,u0/2),
 "prime-cofactor-L2":Klo-(s1-u0)-j-D,
 "large-a-x":j,
 "large-theta-t":(t0-T)/2,
 "large-complement":(1-(s1-u0)-F('0.00001'))/2,
 "large-final":1-Khi/2-lam-F('0.00001'),
 "low-frequency":z0-F('0.101'),
}
for name,v in checks.items():
 assert v>0, name
 print(name, v, float(v))
