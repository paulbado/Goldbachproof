import numpy as np
from math import log,ceil
K=5/3;h=.93;dl=1/3000
n=6000
us=np.linspace(.5,1,n+1); um=(us[:-1]+us[1:])/2; du=us[1]-us[0]
U,Tt=np.meshgrid(um,um,indexing='ij')
s=U+Tt
mask=(Tt>U)&(s>1.10)&(s<=K-dl)
W=np.minimum(U,h)+np.minimum(Tt,h)-h+np.where(s<=K-.5,np.maximum(2*h/3-s/2,0),0)
G=np.ceil(16*W)
b=1/(U*Tt); j=3*((U>=2/3)/Tt+(Tt>=2/3)/U)
V=0;Hs=0;Js=0
for gg in [10,11,12]:
    m=mask&(G==gg)
    H=(b*m).sum()*du*du; J=(j*m).sum()*du*du
    V+=2*(J-H)**2/H; Hs+=H; Js+=J
    print(gg,"H",H,"J",J,"contrib",2*(J-H)**2/H, "min s",s[m].min())
print("V10-12",V,"Hsum",Hs,"Jsum",Js,"CS bound",Hs+np.sqrt(.148*Hs))
# W_I for PD(A)
mI=(Tt>U)&(s>=1.291)&(s<=1.414)
print("W_I PD(A)",(s*j*mI).sum()*du*du)
# pair-EH sup j/U1, U1=2/(u(1-K+t)) where t>K-1
U1=np.where(Tt>K-1,2/(U*(1-K+Tt)),np.inf)
for gg in [10,11,12]:
    m=mask&(G==gg)&(Tt>K-1)
    print("sup j/U1 g",gg,(j/U1)[m].max())
# EH barrier: max over w of (1-w)D(w)/2 claimed (5/4)log(5/3)
print("(5/4)log(5/3)",1.25*log(5/3))
