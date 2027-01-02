from fractions import Fraction as F
def ell16(v):return sum(v**k/k for k in range(1,17))+v**17/(17*(1-v))
def ell2(v):return v+v*v/(2*(1-v))
e=F(500,29)*ell2(F('.0005'))
for h,d,c,lo,lop,x in [
('.63','.009','1.02','.04035','.02586','.007'),
('.57','.01','1.5','.06173','.04724','.017'),
('.55','.002','2','.02542','.01093','.004')]:
 h,d,c,lo,lop,x=map(F,(h,d,c,lo,lop,x))
 a=F(7,6)-2*ell16(2*h-1)-F(500,29)*ell2(d)-c*(1-d-h)
 ap=a-F(42,25)*e
 print(float(a),float(ap),float(ap/(2*h/(1-h))))
 assert a>lo and ap>lop and ap/(2*h/(1-h))>x
