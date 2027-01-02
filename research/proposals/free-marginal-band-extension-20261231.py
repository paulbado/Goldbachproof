# Reuse EXACT verified polynomial and arrays; no refitting.
import runpy
from pathlib import Path
p=Path(__file__).with_name("free-marginal-coarse-verifier-20261231.py")
globals().update(runpy.run_path(str(p)))
# w cells [a-.01, b+.005] on the inherited mesh.
ai0=15160;bi0=22300;ai=ai0-600;bi=bi0+300
r=np.arange(bi-z0,dtype=np.int64);rlo,rhi=bounds(r)
wlo,whi=bounds(np.arange(ai,bi,dtype=np.int64))
losses=[]
for i in range(ai,bi):
 n=max(0,i+1-z0);rr=r[:n]
 wu=(T+i-rr-2)//(i-rr-1)
 pl=int((T//(i+1-rr[:-1])).sum())
 assert int(wu.sum())<T//2
 assert not n or int(np.abs(rhi[:n]).max())*int(wu.sum())<2**63
 Ju=(int(rhi[:n]@wu)+T-1)//T
 num=max(0,int(wlo[i-ai])-Ju)
 tl=num*T//(T-pl)
 assert not n or int(np.maximum(0,t-rlo[:n]).max())*int(wu.sum())<2**63
 U=(int(np.maximum(0,t-rlo[:n])@wu)+T-1)//T
 U+=((T-pl)*max(0,t-tl)+T-1)//T
 losses.append(2/(h-Q(i+1,Dw))*Q(U,T*Dw))
def cap(ka,kb):
 l=sum(losses[ai0-ai-ka:bi0-ai+kb]);return (q0hi+l)/Q(t,T)
for ka,kb,up in [(0,0,Q(84304,100000)),(180,180,Q(85355,100000)),(288,288,Q(86056,100000)),(600,0,Q(85197,100000))]:
 m=cap(ka,kb);print(ka,kb,float(m));assert m<up
