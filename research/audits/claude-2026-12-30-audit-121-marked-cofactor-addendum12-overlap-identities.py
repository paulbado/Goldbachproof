import sympy as sp
l,J1,J2,a0,al=sp.symbols('lambda J1 J2 a0 alpha',real=True)
G=1+l; c=1/G
# moments via cumulants of Poisson functionals f (tiny weight), g (gap indicator)
EX=1; EZ=l; EXZ=l+J1; EZ2=l**2+l
EXZ2=J1+l+2*l*J1+l**2
EX2=sp.Rational(3,2)
EX2Z=J2+l/2+2*J1+l
EX2Z2=J2+2*l*J2+2*J1+l/2+2*J1**2+l**2/2+l+4*l*J1+l**2
Q2=lambda e0,e1,e2,a: e0-2*a*e1+a**2*e2
print('EQ2(c)=c:',sp.simplify(Q2(1,EZ,EZ2,c)-c))
print('EXQ2(c)=c-J1c^2:',sp.simplify(Q2(EX,EXZ,EXZ2,c)-(c-J1*c**2)))
print('EX2Q2(c):',sp.simplify(Q2(EX2,EX2Z,EX2Z2,c)-(sp.Rational(3,2)*c-(J2+2*J1*(1-J1))*c**2)))
# U=(X-1-a0)^2 : EU, EUZ, EUZ2
EU=EX2-2*(1+a0)*EX+(1+a0)**2
EUZ=EX2Z-2*(1+a0)*EXZ+(1+a0)**2*EZ
EUZ2=EX2Z2-2*(1+a0)*EXZ2+(1+a0)**2*EZ2
u0=sp.Rational(1,2)+a0**2; J=J2-2*a0*J1
print('EU=u0:',sp.simplify(EU-u0))
print('EUZ:',sp.simplify(EUZ-(u0*l+J)))
print('EUZ2:',sp.simplify(EUZ2-(u0*(l**2+l)+(2*l+1)*J+2*J1**2)))
# first moment cap
print('cap(1):',sp.simplify((1-EXZ**2/EXZ2)-(1-(l+J1)**2/(l**2+l+(2*l+1)*J1))))
