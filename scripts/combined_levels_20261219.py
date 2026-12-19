"""Uniform log budgets with the three dispersion bounds. Integer arithmetic."""
if not __debug__:
    raise RuntimeError("Enable assertions")

A, B = 3000, 8000
U, H, T = 10**13, 60000, 120000
assert A%300==B%2000==T%A==T%B==0

def up(a,b):
    return -(-a//b)

# 0 <= j/H <= 20. Upper and lower integrals of the reciprocal.
L=[0]*(20*H+1)
V=[0]*(20*H+1)
for j in range(H+1,20*H+1):
    L[j]=L[j-1]+U//j
    V[j]=V[j-1]+up(U,j-1)

# Lower R2+R3 and upper C through sieve argument five.
R=[0]*(20*H+1)
v=0
for j in range(2*H,20*H+1):
    if j>3*H:
        v+=L[j-2*H-1]//(j-H)
    R[j]=L[j-H]+v
C=[2*U]*(5*H+1)
for j in range(3*H+1,5*H+1):
    C[j]=C[j-1]+up(2*V[j-2*H],j-H-1)

def cost(d,a,b):
    # d/T is a lower level, a/b the exact cutoff
    s=up(d*b*H,T*a)
    assert 0<s<=5*H
    return up(C[s]*T,d)

def diff(d,a,b):
    return cost(d,a,b)-R[b*H//a]

table={}
for d in range(T//6,T//2+1):
    table[d]=(cost(d,1,10),cost(d,7,40),cost(d,9,50),
              diff(d,319*T+6050*d,25000*T))

def level(k,j):
    # Both arguments are in units of 1/T.
    w=T-j
    f=6*T-k-3*j
    gain=min((k-2*j)//18,(2*k-3*j)//66,(k-T)//24)
    second=(2*j-k)//18
    third=max(15*j-7*k,8*k-15*j)//246
    return max(w,f//6+max(0,gain,second,third))

rows=[]
for k in range(5*A//3+1,2*A+1):
    K=k*(T//A)
    ca=cb=cc=cn=co=0
    # For the original test the height is rounded on the 1/300 mesh
    # and t on the 1/2000 mesh independently of the cost refinement.
    kt=up(k,A//300)*(T//300)
    for j in range(B//2+1,B+1):
        t=j*(T//B)
        d=level(K,t)
        a,b,c,new=table[d]
        ca+=a
        cb+=b
        cc+=c
        cn+=new
        tt=up(j,B//2000)*(T//2000)
        old=max(6*(T-tt),6*T-kt-3*tt)
        co+=diff(d,319*6*T+6050*old,25000*6*T)
    def witnesses(a,b,total):
        size=U+L[(b-a)*H//a]
        return ((2*k-2-A)*size-2*A*up(total,B))//(2*k)
    base=(2*k-2-A)*U//(2*A)
    rows.append((witnesses(1,10,ca),witnesses(7,40,cb),witnesses(9,50,cc),
                 base-up(cn,B),base-up(co,B)))

for label,vals in zip([".10",".175",".18","new D","old D"],zip(*rows)):
    print(label,"worst lower bound",min(vals)/U,"cell",vals.index(min(vals))+1)

for a,b,c,new,old in rows:
    assert 1000*a>339*U
    assert 1000*b>45*U
    assert 1000*c>21*U
    assert 12*new>U
    assert 1000*old>76*U
print("All five thresholds passed.")
