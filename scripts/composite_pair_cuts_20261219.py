"""Integer sieve, geometry, budget and determinant checks for composite pair cuts.

Run from the repository root with Python 3 and NumPy. Only the display
uses floating point. See the companion note for the analytic inputs.
"""
from fractions import Fraction as Q
import numpy as np
if not __debug__:
    raise RuntimeError("Enable assertions")

S, H, B = 10**13, 7200, 59
n = B*H
err = -(-S//(2*H**3))
grid = np.arange(H,n-H,dtype=np.int64)
levels = ((76,53,6,"30.362","26.968"),(160,28,6,"15.828","14.472"),
          (76,59,7,"33.350","31.363"),(160,25,5,"14.341","12.329"))
# Integrate R_j by the directed trapezoid bounds of signed_pair_deficits.
def tab(upper):
    r = np.zeros(n+1,dtype=np.int64)
    r[H:] = S
    C = 2*r
    refs = {k:0 for k in (5,6,7,10)}
    for j in range(2,B+1):
        a = grid[(j-2)*H:]
        b = r[(j-1)*H:n-H]
        c = r[(j-1)*H+1:n-H+1]
        if upper:
            inc = -((-b)//(2*a))-((-c)//(2*(a+1)))+err
        else:
            inc = np.maximum(0,b//(2*a)+c//(2*(a+1))-err)
        assert not inc.size or (inc.min()>=0 and int(inc.max())*n<2**63)
        r = np.zeros_like(r)
        r[j*H+1:] = np.cumsum(inc)
        assert r.max()<=100*S and 2*B*100*S<2**63
        if j%2: C += 2*r
        for k in refs:
            if j<=k:
                refs[k] = refs[k]+r[::H]
    return C,refs
cu,_ = tab(True)
_,refs = tab(False)
for d,x,k,price,ref in levels:
    i = -(-H*x*d//1000)
    U = Q(int(cu[i])*1000,S*d)
    A = Q(int(refs[k][x]),S)
    assert U<Q(price) and A>Q(ref)
    print("d, x, k, upper, reference lower",d,x,k,float(U),float(A))

a = Q(2671,2000)
b = Q(".18")
# h0=log(1+2b), .307 < h0 < .308 at b=.18.
r = b/(1+b)
h = 2*sum(r**j/j for j in range(1,14,2))
assert Q(".307")<h<h+2*r**15/(15*(1-r*r))<Q(".308")
assert 1-a*(1-b-Q(".5")) < Q(".573") < Q(2,3)
assert Q(2,3)/a<Q(".5")
assert Q(".308")/6+a*b**3/(3*Q(".307"))<Q(".060")
# Prime surplus in the two original comparisons.
assert 1-Q(".70779636")-Q(".000001")-Q(".42001")*Q(".693148")>Q(".00107")
z = Q(1,3)
assert 2*sum(z**j/j for j in range(1,18,2))+2*z**19/(19*(1-z*z))<Q(".693148")
L = Q("30.362")-Q("26.968")
U = Q("15.828")-Q("14.472")
assert L==Q("3.394") and U==Q("1.356")
for alpha,ell,reserve in [(".15",".020",".00036"),("0",".047",".00043"),
                           (".25",".001",".00031")]:
    ratio = 1-(U+Q(alpha))/Q("2.28")
    assert ratio*Q(".42")-(L-U)*Q(".060")>Q(ell)
    assert ratio*Q(".00107")>Q(reserve)
assert Q(".00036")-Q(".0005")*Q(".694")**2>Q(".00011")
assert max((Q("26.968")-Q(".15"))*Q(".573"),Q("14.472")-Q(".15"))*Q(".00260")/2<Q(".020")
assert max(Q("26.968")*Q(".573"),Q("14.472"))*Q(".00607")/2<Q(".047")
assert Q(".00043")-Q(".0005")*Q(".694")**2>Q(".00018")
assert max(Q("33.350")-Q("31.363"),Q("14.341")-Q("12.329"))==Q("2.012")
assert Q("2.28")-Q("2.012")>Q(".267")
# The local determinant test uses only the absolute level .30.
assert (5-Q("1.68")-2*Q(".76"))/6==Q(".30")
assert Q(int(refs[10][10]),S)>Q("4.61")
assert 2/Q(".30")<Q("6.667")
A = Q("5.16")
assert 8*(1-(Q("6.667")-A)/Q("4.61"))-(A-1)>Q("1.22")
assert (Q("1.68")-Q(".75"))/Q(".18")>A
assert 2*Q(".831")/Q(".18")>9 and 2*Q(".833")<Q(5,3)
print("Local and selected comparisons passed.")

# Unrestricted aggregate, including the round-down ratio.
def budget(alpha=Q(0), discount=Q(0)):
    coefficient = U+alpha+discount*Q("14.472")
    assert 0<coefficient<Q("2.31")
    return (1-Q(".70779636")-coefficient*Q(".1281034")
            -(L-U+discount*(Q("26.968")-Q("14.472")))*Q(".060")*Q(".308"))
assert budget()>Q(".0808")
assert budget(discount=Q(".0387"))>Q(".0001")
assert budget(alpha=Q(".25"))-Q(".06")*Q(".694")-Q(".01")*Q(".694")**2>Q(".0023")
assert max(Q("26.718")*Q(".573"),Q("14.222"))*Q(".00783")/2<Q(".060")
print("Full set gap, relative reserve",float(budget()),float(budget(discount=Q(".0387"))))

# Optional hybrid character input at the critical endpoint.
assert 1-19*Q("1.67")/35>Q(".0934")
assert 1-Q("1.67")/2==Q(".165")
for d,x,U,R in [(Q(".0934"),40,"23.338","18.926"),(Q(".165"),25,"14.264","12.329")]:
    m = H*x*d
    assert Q(int(cu[-(-m//1)]),S)/d<Q(U)
    assert Q(int(refs[5][x]),S)>Q(R)
b5 = Q(".17")
r5 = b5/(1+b5)
assert 2*sum(r5**j/j for j in range(1,14,2))+2*r5**15/(15*(1-r5*r5))<Q(".293")
j5 = Q(".293")**2/6+a*b5**3/3
five = 1-Q(".70779636")-Q("1.935")*Q(".1281034")-Q("2.477")*j5
assert five>Q(".0034")
print("Five-factor reserve",float(five))
print("All directed comparisons passed.")
