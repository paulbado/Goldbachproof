from fractions import Fraction as F
k0,k1=F(5,3),F('1.68')
eps=F('.00001'); lam=F('.0595')
s0,s1=F('1.2909'),F('1.3604'); u0,u1=F('.6107'),F('.6802')
h0,h1=F('.17'),F('.25')
TH=k1-1+eps; DD=TH+2*lam
dh=F('2.02'); du=F(12,5); dl=F(30,13)
A=lambda h:(7-4*h)/(4-6*h)
checks={
 'cap-vs-34':34-2/lam,
 'k3-length':2*k0-3*s1+1-eps-3*lam,
 'prime-power':F(3,2)*u0-DD,
 'prime-cofactor':k0-u1-lam-DD,
 'contour-error':u0-DD/2,
 'cofactor-low-t':k0-s1-lam-F('.1'),
 'low-t-HLS':u0-F('.1')-2*lam,
 'near-one-h':s0-F(5,6)*dh*TH-F('.14'),
 'near-one-a':1-F(5,3)*dh*h0-F('.42'),
 'zero-branch-h<=.3':h0*(s0-F(3,4)*du*TH)-F('.08')*lam,
 'zero-branch-h>=.3':F('.3')*(s0-F(3,4)*dl*TH)-lam/2,
 'pos-A-K-derivative':A(h0)-1,
 'pos-A-a-slope':1-2*h0*A(h0),
 'pos-h=.17':h0*(k1-A(h0)*TH),
 'pos-h=.25':-(-F('.011994')+F('.2')*lam),
 'pos-h>=.25-derivative':k0-lam-3*DD/(1+h1)**2,
}
assert -lam + h1*(F(12,5)*DD-k1)==-checks['pos-h=.25']
for key,val in checks.items():
 assert val>0,(key,val)
 print(key,val,float(val))
print('cap',2/lam,float(2/lam))
