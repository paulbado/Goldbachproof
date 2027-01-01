from fractions import Fraction as F
c,h=map(F,['.071','.02348']);V=F('.00539207298921')
st=F('.00001');scale=10**20
def n(t):
    return max(min((1-(F(3,2)+F(1,4*j))*t)/(2-F(2,j)),(F(1,2)-(F(1,2)+F(1,2*j))*t)/(2-F(2,j)),t/4) for j in range(2,8))
def cap(t):return min(8/(6-7*t),2/(1-t+n(t)))
for j in range(2,8):
    t=F('.5')
    assert (F(1,2)-(F(1,2)+F(1,2*j))*t)/(2-F(2,j))==t/4
assert ((c-h)/st).denominator==1
s=0
for j in range(1,int((c-h)/st)+1):
    r=h+j*st;l=r-st
    val=st*(c-(r+l)/2)*cap(F('.5')+r)*scale
    s+=-(-val.numerator//val.denominator)
tail=F(s,scale);w=V-tail;mu=c*h-h*h/2
U,Ug,d=map(F,['.0013936','.0013928','.0000012'])
assert w>U and U/F('1.0005')>Ug>mu
assert Ug-mu-F('.00000013')>d
assert 2*F('.71')*F('.073')/d**2<8*10**10
L=10**9
assert F(30)/(F('.47')**3*L**2)<d**2/2
assert (U-F(16,L))/F('1.00005')>Ug
assert 100000*8*10**10*F('2.00002')*50<10**18
print('tail',float(tail),'W',float(w),'baseline',float(mu),'exponents',float(2*h),float(F(6,5)*h))
