from fractions import Fraction as F
c,h,b0=map(F,['.071','.0238','.02408'])
v=F('.00536245581774')
step=F('.00001');scale=10**20
def n(t):
    return max(min((1-(F(3,2)+F(1,4*j))*t)/(2-F(2,j)),(F(1,2)-(F(1,2)+F(1,2*j))*t)/(2-F(2,j)),t/4) for j in (3,4,5))
def iw(x):return 8/(F(5,2)-7*x)
def sb(x):return min(iw(x),2/(F(1,2)-x+n(F(1,2)+x)))
assert all(min((1-(F(3,2)+F(1,4*j))*(F(1,2)+b0))/(2-F(2,j)),(F(1,2)-(F(1,2)+F(1,2*j))*(F(1,2)+b0))/(2-F(2,j)))<(F(1,2)+b0)/4 for j in (3,4,5))
s=0
assert ((c-h)/step).denominator==1 and ((b0-h)/step).denominator==1
for j in range(1,int((c-h)/step)+1):
    r=h+j*step;l=r-step
    # use published IW below the exact domain of the candidate semiprime bound
    cap=sb(r) if l>=b0 else iw(r)
    val=step*(c-(r+l)/2)*cap*scale
    s+=-(-val.numerator//val.denominator)
tail=F(s,scale);w=v-tail;mean=c*h-h*h/2
U,Ug,d=map(F,['.001412','.001411','.0000042'])
assert w>U and U/F('1.0005')>Ug>mean
assert Ug-mean-F('.00000013')>d
assert 2*F('.71')*F('.073')/d**2<6*10**9
L=10**9
assert F(30)/(F('.47')**3*L**2)<d**2/2
assert (U-F(16,L))/F('1.00005')>Ug
assert 100000*6*10**9*F('2.00002')*50<10**18
print('tail upper',float(tail),'W lower',float(w),'mean',float(mean),'fixed exponent',float(2*h),'moving exponent',float(F(6,5)*h))
