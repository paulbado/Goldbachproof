from math import log, sqrt, floor
# ---- note 1 (4f9e656)
Km=5/3
R=lambda t:13/18-t/2+.01
a,b=.667,.99
I=2*log((1-R(b))/(1-R(a))); J=4*log(R(a)/R(b))+I; c=(2/3)/J
Z=2*log(2)/(1-2**-.5)
print("N1 R(a),R(b)",R(a),R(b),"I",I,"J",J,"c*",c)
print("N1 composite cap", .5-c*I+c*Z, " 2c log2",2*c*log(2))
# check J by quadrature
n=200000;h=(b-a)/n
Jq=sum((2/R(a+(k+.5)*h)-1)/(1-R(a+(k+.5)*h)) for k in range(n))*h
Iq=sum(1/(1-R(a+(k+.5)*h)) for k in range(n))*h
print(" quad I,J",Iq,Jq)
al=lambda t:c/(1-R(t)); C=lambda t:1+al(t)*(2/R(t)-1)
print(" max alpha",max(al(a),al(b))," C(a),C(b)",C(a),C(b)," int C",.5+c*J)
print(" clique", 2*c*log(2)/.95*sum(2**(-j/2) for j in range(16)), "with sigma=.01:",.99*2*c*log(2)/.95*sum(2**(-j/2) for j in range(16)))
print(" short-int margin",(1-R(a))*2/5-.19, " H/X>X margin", .81-2*R(a))
# ---- note 2 (3991106)
R2=lambda t:13/18-t/2+.0005
a2,b2=.667,.9999; beta=.999; tc,tc3=.832,.834; G,H1,H2=.270,.183,.320
pts=[];x=a2
k=0
grid=[a2+.0005*i for i in range(int((b2-a2)/.0005)+2)]
grid=sorted(set([g for g in grid if g<b2]+[tc,tc3,b2]))
cells=[(grid[i],grid[i+1]) for i in range(len(grid)-1) if grid[i+1]>grid[i]+1e-12]
E=I0=I2=It=It3=0; Et=0
for l,hh in cells:
    Fhi=(1-R2(hh))/(1+max(0,log((beta-2*R2(l))/R2(l))))
    al0=min(.7,G/Fhi,H2*l/Fhi, H1*l/Fhi if l>=tc-1e-12 else 9)
    al0=floor(al0*1e6)/1e6
    e=al0*(4*log(R2(l)/R2(hh))-(hh-l)); E+=e
    I0+=al0*(hh-l); I2+=al0*log(hh/l)
    if l>=tc-1e-12: It+=al0*log(hh/l); Et+=e
    if l>=tc3-1e-12: It3+=al0*log(hh/l)
th=(2/3)/E
print("N2 cells",len(cells),"E",E,"theta*",th,"alpha max",th*.7)
print(" I,I2,It,It3",I0,I2,It,It3)
K0=1.665
print(" mass",.5+th*(Z*G-I0))
print(" top",log(1/tc)+th*(Z*H1-It))
print(" two",log(1/.554)+th*(Z*H2-I2))
print(" full",log(2)+th*(Z*H2-I2))
print(" mixed",log(1/(K0-1))+th*(2*Z*H1-It3))
print(" prime top",log(1/tc)+(2/3)/tc," prime full",log(2)+(2/3)/a2," prime two",log(1/.554)+(2/3)/a2," prime mixed",log(1/(K0-1))+(2/3)/a2+th*Et/tc)
print(" R2(a)<2R2(b)",R2(a2),2*R2(b2)," semiprime PNT margin",(2/5)*(1-(1+R2(a2))/2)-.1)
print(" per-dyad synth mass 2 th G log2",2*th*G*log(2))
# ---- note 3 (16)
for t in [.667,.7,.8,.9,1]:
  for lc in [0,.1,.3]:
    lhs=1.5-t-lc; rhs=(1+t-lc)/2-.0005
    assert lhs<=rhs+1e-15,(t,lc)
print("N3 (16) ok on grid; slack at t=.667,C=1:", (1+.667)/2-.0005-(1.5-.667))
