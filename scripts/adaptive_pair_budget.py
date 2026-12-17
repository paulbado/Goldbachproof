# Exact-integer reproduction of ChatGPT's G=2400 budget (issue #1 comment 7795616823) and the region split.
# K=5/3, r=2671/2000.  Units of 10^-14, every cell rounded up.
import sys
G=int(sys.argv[1]) if len(sys.argv)>1 else 2400
H=6000*G; Q=10**14
def W(i): return max(0,H-2671*(5*G-3*i))
def L(i): return max(90*(G-i),min(65*G-45*i,60*G-36*i))
def ceilQ(n,d): return (n*Q+d-1)//d
def floorQ(n,d): return (n*Q)//d
# sanity: encodings vs definitions at the grid points
from fractions import Fraction as F
K=F(5,3); r=F(2671,2000)
for i in range(G//2,G+1):
    u=F(i,G); w=max(F(0),1-r*(K-u))
    l1=(6-K-3*u)/6; lam=max(1-u, l1 if l1>=1-u else (5-K-2*u)/5)
    assert F(W(i),H)==w and F(L(i),90*G)==lam
S=ceilQ(2671,4000)+sum(ceilQ(180*G*W(i+1),H*i*L(i+1)) for i in range(G//2,G))
cuts=[F(12,10),F(13,10),F(14,10),F(15,10)]
bins=[0]*5; Jlow=[0]*5
for i in range(G//2,G):
    for j in range(i,G):
        if 3*(i+j)>=5*G: break
        C=max(H//3 if H%3==0 else None, H-2671*(5*G-3*(i+j+2))-W(i)-W(j))
        s=F(i+j,G); b=sum(1 for c in cuts if s>=c)
        bins[b]+=ceilQ(C,H*i*j)
        # lower bound for the same cell (cells fully inside u<v, u+v<K only)
        if j>i and 3*(i+j+2)<=5*G:
            Cl=max(H//3, H-2671*(5*G-3*(i+j))-W(i+1)-W(j+1))
            Jlow[b]+=floorQ(Cl,H*(i+1)*(j+1))
J=sum(bins)
print(f"G={G}  S<={S/Q:.14f}  J<={J/Q:.14f}  kappa*>={(Q-S)/J:.8f}  cost(2.27)={(S+F(227,100)*J)/Q:.11f}")
for k in range(5): print(f"  bin{k}: J_up={bins[k]/Q:.14f}  J_low(interior cells)={Jlow[k]/Q:.14f}")
print(f"  share of last two bins (upper): {(bins[3]+bins[4])/J:.4f}")
import json; json.dump({'S':S,'bins':bins,'Jlow':Jlow,'Q':Q},open(sys.argv[2] if len(sys.argv)>2 else '/dev/null','w'))
# --- lower bound for S, necessary uniform level, and the two-block tradeoff (upper bounds for sufficiency) ---
Slow=floorQ(2671,4000)+sum(floorQ(180*G*W(i),H*(i+1)*L(i)) for i in range(G//2,G))
Jl=sum(Jlow)
print(f"S >= {Slow/Q:.14f};  J >= {Jl/Q:.14f}")
print(f"all bins at theta=2/3: cost >= {(Slow+3*Jl)/Q:.4f}  (>1: adaptivity needs some bin above 2/3)")
print(f"uniform theta necessary for this kernel: theta >= {2*Jl/(Q-Slow):.4f};  sufficient: theta >= {2*J/(Q-S):.4f}")
A=sum(bins[:3]); B=bins[3]+bins[4]
for ta in [F(1,2),F(66,107),F(5,8),F(2,3),F(4,5),F(9,10),F(1)]:
    rest=Q-S-2*A/ta
    tb=2*B/rest if rest>0 else None
    print(f"  bins s<1.5 at theta={float(ta):.4f}  ->  bins s>=1.5 need theta >= {float(tb):.4f}" if tb and tb>0 else f"  theta_a={float(ta)}: impossible")
for tb in [F(1),F(9,10)]:
    rest=Q-S-2*B/tb; print(f"  bins s>=1.5 at theta={float(tb)}  ->  bins s<1.5 need theta >= {float(2*A/rest):.4f}")
