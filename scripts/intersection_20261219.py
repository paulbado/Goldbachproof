"""Exact rational enclosures for the two alternatives in the intersection note."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Run Python with assertions enabled.")

K0, a, c = F(5,3), F(3,4), F(58,25)
N, D = 2048, 10**12

def lower_log(x):
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    acc = F(0)
    for j in range(19, 0, -2):
        acc = F(1, j) + z*z*acc
    return 2*z*acc

def enclosure(lo, hi, argument):
    h = (hi-lo)/N
    floors = 0
    for i in range(N):
        x = lo + (2*i+1)*h/2
        floors += (D*(1-a/x)*lower_log(argument(x))) // 1
    middle = h*floors/D
    error = (hi-lo)*(10*h*h/24 + F(1, 10**10))
    return middle-error, middle+error

A = enclosure(F(1), F(3,2), lambda s:2*s-1)
B = enclosure(F(3,2), K0, lambda s:1/(s-1))
C = enclosure(a, F(1), lambda u:2*(K0-u))
jl, ju = A[0]+B[0]-C[1], A[1]+B[1]-C[0]
assert F(".11611755") < jl < ju < F(".11611760")
print(".11611755 < J(5/3) < .11611760")
V_upper = 1-a-a*lower_log(1/a)
base = K0-a-F(1,2)-c*V_upper
assert base > F(".3372334")
der = a*(lower_log(1/(K0-1))+F(1,10**10))/K0
assert der < F(".183")
factor = (16-c)*(1-a)
for omega, kappa, H, gap, proportion, paircount in [
    (".001", "2.85", ".0007", ".0001", ".361", ".441"),
    (".00001", "2.90", ".00012", ".00004", ".367", ".449"),
]:
    M = base - factor*(F(omega)+F(H))
    assert F(kappa)*der < 1
    assert M - F(kappa)*F(".11611760") > F(gap)
    assert M/(K0-a) > F(proportion)
    assert M/a > F(paircount)
    print(f"omega={omega}, kappa={kappa}, H={H}, gap>{gap}")
for omega, rho in [(".001","2.8747"),(".00001","2.9039")]:
    assert base - factor*F(omega) > F(rho)*ju
    assert F(rho)*der < 1
    print(f"No intersection at omega={omega} forces asymptotic ratio >{rho}.")

