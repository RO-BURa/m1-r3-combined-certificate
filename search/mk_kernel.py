# mk_kernel.py WINDOWS_CERT MU OUT.npz : windows kernel (C' plus its own beta, kappa) on a grid t in (0, 3000]
import sys, json, math, numpy as np
from fractions import Fraction as Fr
cert=json.load(open(sys.argv[1])); N=int(cert["scale"])
def sqd(a,b,div): return sum((x-y)**2 for x,y in zip(a,b))/div
G1=0; Cd={}
for W in cert["windows"]:
    div=Fr(W["div"]); P=[tuple(Fr(v) for v in q) for q in W["points"]]
    for T,g,lab in W["terms"]:
        g=int(g)
        if len(T)==1: G1+=g
        elif len(T)==2:
            q=sqd(P[T[0]],P[T[1]],div); Cd[q]=Cd.get(q,0)+g
for c in cert.get("cuts",[]):
    div=Fr(c["div"]); P=[tuple(Fr(v) for v in q) for q in c["points"]]; lam=int(c["lam"]); b=[int(v) for v in c["b"]]
    G1-=lam*sum(v*(v-1) for v in b)
    for i in range(len(P)):
        for j in range(i+1,len(P)):
            if b[i]*b[j]==0: continue
            q=sqd(P[i],P[j],div)
            if q==1: continue
            Cd[q]=Cd.get(q,0)-lam*2*b[i]*b[j]
ds=np.array([math.sqrt(float(q)) for q in Cd]); cs=np.array([v/N for v in Cd.values()]); beta=int(cert["beta"])/N; kap=int(cert["kappa"])/N
t=np.concatenate([np.arange(5e-4,30,5e-4),np.arange(30,3000,4e-3)])
K=np.concatenate([np.sinc(np.outer(t[i:i+20000],ds)/np.pi)@cs for i in range(0,len(t),20000)])-beta*np.sinc(t/np.pi)-kap*np.cos(t)
np.savez(sys.argv[3],t=t,KW=K,K0=cs.sum()-beta-kap,G1=G1/N,MU=float(sys.argv[2]),T1=float((np.abs(cs)/ds).sum())+abs(beta))
print(len(t),K.min(),cs.sum()-beta-kap,G1/N)
