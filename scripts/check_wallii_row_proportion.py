from fractions import Fraction as Q
K0=Q(5,3);K1=Q(42,25);h=Q(93,100);d=Q(1,3000)
T=Q(19005398,10**8);S=Q(61,100)
assert Q(2697,10000)*(K0-h)-Q(2697,10000)**2/8+Q(2697,10000)**3/48<T
assert S>Q(2697,10000)
a=Q(86,1000);C=Q(12501,1000);s0=K0-d; u0=s0-h; umin=u0-a
b=Q(49999,50000)-h
assert u0-a>Q(28,100)
assert s0-a>Q(1414,1000)
assert b>0 and a< Q(1,10)
def log_upper(R,n=12):
    z=(R-1)/(R+1); assert 0<=z<1
    return 2*sum((z**(2*i+1)/Q(2*i+1) for i in range(n)),Q(0))+2*z**(2*n+1)/((2*n+1)*(1-z*z))
f0=log_upper(h/(s0-h))/s0
f1=log_upper(h/(s0-a-h))/(s0-a)
A=C*f0;B=C*((f1-f0)/(2*a)+1/(2*umin*h))
term=2/(umin*Q(15998,100000)**2)*Q(2,100000)*(a-b)**2/2
I=A*a*a/2+B*a**3/3+term
m=Q(2768,10000)
assert I+(u0-a)*m<T
assert S>m
print('tail coeffs', float(A),float(B),float(term),'hinge cost',float(I),'score upper',float(I+(u0-a)*m),'gap',float(T-I-(u0-a)*m),'max mass',float((T-I)/(u0-a)))
print('model max Hrest',float(Q(sum([696391700698,2842528835058,2140103725043,2403723985288,2618680846243,3254978150146,2609309491699,2035534009485,975254710506]),10**14)))
print('single-group synthetic mass, V lower',float(8*Q(974767745779,10**14)), float(98*Q(974767745779,10**14)))


T2=Q(21364285,10**8)
assert Q(3049,10000)*(K0-h)-Q(3049,10000)**2/8+Q(3049,10000)**3/48<T2
a=Q(93,1000); umin=u0-a
f1=log_upper(h/(s0-a-h))/(s0-a)
B=C*((f1-f0)/(2*a)+1/(2*umin*h))
term=2/(umin*Q(15998,100000)**2)*Q(2,100000)*(a-b)**2/2
I=A*a*a/2+B*a**3/3+term
m=Q(3133,10000)
assert I+(u0-a)*m<T2
assert Q(979,1000)>m
print('all-core tail coeffs',float(A),float(B),float(term),'I',float(I),'score upper',float(I+(u0-a)*m),'gap',float(T2-I-(u0-a)*m),'max M',float((T2-I)/(u0-a)))

h=Q(9217,10000)
m=Q(30697,100000)
A0=5-K0; cc=-12*h/A0; dd=12+2*cc
# outward bound negative cc times lower log
def log_lower(R,n=12):
    z=(R-1)/(R+1); assert 0<=z<1
    return 2*sum((z**(2*i+1)/Q(2*i+1) for i in range(n)),Q(0))
U=cc*log_lower(1/h)+dd/2*log_upper((A0-2*h)/(A0-2))
T3=K0-Q(1,2)-h-U-Q(2,10000)
F=(K0-h)*m-m*m/8+m**3/48-m**4/384+m**5/3840
assert T3>F
slope=1-12*(1-h)**2/(2*h*(5-K1-2)**2)
assert slope>m
print('row criterion optimized',float(m), 'clip upper',float(U),'budget',float(T3),'score',float(F),'gap',float(T3-F),'slope',float(slope))

print('row/cofactor mixed scalar certificates')
for beta,c,R in [(Q(1,10),Q(1,10),Q(3236,10000)),(Q(1,5),Q(1,10),Q(3646,10000)),(Q(1,5),Q(3,20),Q(3490,10000)),(Q(1,4),Q(1,10),Q(3913,10000)),(Q(1,4),Q(3,20),Q(3691,10000)),(Q(3,10),Q(3,20),Q(3938,10000)),(Q(3,10),Q(1,5),Q(3648,10000))]:
 assert c/4<=beta # a_c<=c/4
 assert 0<beta<Q(1,2) and K0-h-beta>0
 cost=(K0-h-beta)*R+beta*c-c*c/8+c**3/48-c**4/384+c**5/3840
 assert cost<T3 and slope>R
 print(float(beta),float(c),float(R),float(T3-cost))

