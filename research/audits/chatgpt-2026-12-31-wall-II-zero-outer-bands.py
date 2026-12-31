from fractions import Fraction as F
K0,K1=F(5,3),F(42,25)
eps=F(1,100000)
alpha=F(1,1000)
theta0,theta1=K0-1+eps,K1-1+eps
D0=theta1+2*alpha
slb=F('1.1799')
sDirect=F('1.231')
M=F('0.005')
lamH=F('.1599'); lamB=F('.0595')
uMin=F('.4999');tMin=F('.68005');tMax=F('.99915')
# Actual asserted high-t domain: .6801<=t<=.9991, 1.18<=s<=K-.0051, enlarged as here.
high={}
def put(label,val):
    assert val>0,(label,val)
    high[label]=val
put('mixed a+x',alpha)
put('mixed t', (tMin-theta1)/2)
put('mixed K-t',(1-eps-tMax)/2)
put('mixed level',1-eps-K1/2-lamH)
put('small-conductor z low freq',M-2*alpha-F('.001'))
put('small-conductor AB low freq',uMin-(F('.001')+2*alpha))
partner=max(F(0),D0-(K0-tMax-alpha))  # all prime/cofactor products
put('prime power L2 vs partner', min(uMin/2,3*uMin/2-D0)-partner)
put('explicit contour vs partner',uMin-(D0+partner)/2)
put('empty C principal power',M/2)
# Direct C first term: at high θ, use both K vertices and tangents in h.
for K,hstar in [(K0,F('.277')),(K1,F('.289'))]:
    theta=K-1+eps;D=theta+2*alpha
    Y=lambda h: D*3*h/(1+h)-sDirect*h+alpha+theta/2-K+sDirect
    slope=D*3/(1+hstar)**2-sDirect
    b=Y(hstar)+max(-hstar*slope,(F('.5')-hstar)*slope)
    put('direct term vertex '+str(K),-b)
# direct second term: d<=12/5; normalized C estimate prior to outer F^-1.
# At θ=.001, h d(θ+2α)-hs-θ/2 <= -.0005.
put('direct second low θ coeff',slb-F(12,5)*(F('.001')+2*alpha))
put('direct second high θ',theta0/2-max(F(0),(F(12,5)*D0-slb)/2))
# k=2 before positive add, k=3/2 overlap prior proof.
put('k2 low 2z-D',2*(K0-F('1.3246')-alpha)-D0)
put('k2 low s coeff',F('1.231')-F(9,5)*D0)
put('overlap k3 z',3*(K0-F('1.3645')-alpha)-D0)
put('overlap k3 near1 coeff',F('1.3246')-F(25,14)*D0)
put('overlap k2 h>=.2 no additive',F('.2')*(F('1.3246')-F(9,5)*D0))
put('overlap k2 h>=.2 positive additive',F('.2')*(F('1.3645')-F(9,5)*D0)-(D0-2*(K0-F('1.3645')-alpha))/4)
edges=list(map(F,['1.3645','1.4383','1.4951','1.5292','1.5519','1.5682','1.5804','1.5974','1.6088','1.6230','1.635']))
ks=[3,4,5,6,7,8,10,12,16,24]
for k,a,b in zip(ks,edges,edges[1:]):
    put(f'k{k} z',k*(K0-b-alpha)-D0)
    put(f'k{k} s',a-(1-F(1,2*k))*F(12,5)*D0)
put('k180 z',180*(M-alpha)-D0)
put('k180 s',edges[-1]-(1-F(1,360))*F(12,5)*D0)
print('high margins min:', min(high.values()), float(min(high.values())))
for k,v in high.items():print(k,v,float(v))
# Balanced low extension: all arithmetic exponents and near-one / positive-part conditions
s0,s1=F('1.2249'),F('1.29095'); tB=F('.6802'); uB=s0-tB
db=theta1+2*lamB
z0=K0-s1-lamB
bal={}
def bput(label,val):
    assert val>0,(label,val)
    bal[label]=val
bput('balanced prime powers',min(uB/2,3*uB/2-db))
bput('balanced partner energy',K0-tB-lamB-db)
bput('balanced contour',uB-db/2)
bput('balanced periodic low C',K0-s1-lamB-F('.1'))
bput('balanced periodic low AB',uB-F('.1')-2*lamB)
bput('balanced 3z-D joint',2*K0-3*s1+1-eps-3*lamB)
bput('balanced near1 h coeff',s0-F(5,6)*F('2.02')*theta1-F('.07'))
bput('balanced near1 a coeff',1-F(5,3)*F('2.02')*F('.17')-F('.42'))
# same positive-part argument as balanced-zero-cap
A=lambda h:(7-4*h)/(4-6*h)
h=F('.17')
bput('balanced A at .17 vs 1',A(h)-1)
bput('balanced A .17 a slope',1-2*h*A(h))
bput('balanced h=.17',-h*(A(h)*theta1-K1))
bput('balanced h=.25',F('.6')-F('.35')*K1-F('.6')*eps-F('.2')*lamB)
bput('balanced derivative h>=.25',K0-lamB-3*db/F('1.25')**2)
# Second derivative C second term: E<=0 for h>=.17.
bput('balanced direct second low theta',F('.17')*s0-lamB-F('.1')/2)
bput('balanced direct second high theta',theta0/2-max(F(0),(F(12,5)*theta1-s0)/2)-lamB)
# Last crude bound could fail; use hd<=2.4h and h<=.5 instead.
def hd(h):
    val=min(3*h/(1+h),F(12,5)*h)
    if h<=F(1,3):val=min(val,h*max(F('2.01'),3/(2-3*h)))
    return val
# Exact enclosure for h>=.17 and D<=2z: use min of direct C exponent and k2.
# Both upper affine in a, and min reaches max at endpoints or intersection.
hstep=F(1,4000); sstep=F(1,1000)
worst=F(-99); where=None
h0=F('.17')
while h0<F('.5'):
    h1=min(F('.5'),h0+hstep);H=hd(h1)
    c2=F(3,2)*H-1;cC=2*H
    KC=K1 if H>=F('.5') else K0
    sL=s0
    while sL<s1:
        sH=min(s1,sL+sstep)
        b2=F(3,4)*H*theta1-h0*sL
        bC=H*(KC-1+eps)+(KC-1+eps)/2-KC+(1-h0)*sH
        pts=[F(0),lamB]
        intersection=(b2-bC)/(cC-c2)
        if 0<intersection<lamB:pts.append(intersection)
        upper=max(min(b2+c2*a,bC+cC*a) for a in pts)
        if upper>worst:worst=upper;where=(h0,sL)
        sL=sH
    h0=h1
bput('balanced no-additive min EC and E2',-worst)
print('balanced margins min',min(bal.values()),float(min(bal.values())),'where',where)
for k,v in bal.items():print(k,v,float(v))
