# mk_combined.py WINDOWS_CERT ANCHORED.json BETA KAPPA OUT.json [MARGIN] : weights 1 for all rows/blocks; gamma = float min - margin
import sys, json, math, hashlib, numpy as np
from fractions import Fraction as Fr
from scipy.special import spherical_jn
sys.path.insert(0, __import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..")); import anchored_rows as AR
wc, an, beta, kappa, out = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
margin = float(sys.argv[6]) if len(sys.argv) > 6 else 2e-6
S = 10**12
W = json.load(open(wc)); N = int(W["scale"])
def sqd(a,b,div): return sum((x-y)**2 for x,y in zip(a,b))/div
Cd = {}
for w in W["windows"]:
    div=Fr(w["div"]); P=[tuple(Fr(v) for v in q) for q in w["points"]]
    for T,g,lab in w["terms"]:
        if len(T)==2: q=sqd(P[T[0]],P[T[1]],div); Cd[q]=Cd.get(q,0)+Fr(int(g),N)
for c in W.get("cuts",[]):
    div=Fr(c["div"]); P=[tuple(Fr(v) for v in q) for q in c["points"]]; lam=int(c["lam"]); b=[int(v) for v in c["b"]]
    for i in range(len(P)):
        for j in range(i+1,len(P)):
            if b[i]*b[j]==0: continue
            q=sqd(P[i],P[j],div)
            if q==1: continue
            Cd[q]=Cd.get(q,0)-Fr(lam*2*b[i]*b[j],N)
A = AR.load(an); fixed = {}; prod = {}
for row in A["rows"]:
    b,f,_,_ = AR.finite_rows([row])
    for d,c in f.items(): fixed[d]=fixed.get(d,0)+c
for blk in A["harmonics"]:
    b,f,p = AR.shell_block(blk); w = Fr(blk["w"])
    for d,c in f.items(): fixed[d]=fixed.get(d,0)+w*c
    for kk,c in p.items(): prod[kk]=prod.get(kk,0)+w*c
for d,c in Cd.items(): fixed[d]=fixed.get(d,0)+c
ds=np.array([math.sqrt(float(d)) for d in fixed]); cs=np.array([float(c) for c in fixed.values()])
t=np.concatenate([np.arange(1e-4,40,1e-4),np.arange(40,1000,1e-3),np.arange(1000,8000,0.01)])
K=np.concatenate([np.sinc(np.outer(t[i:i+20000],ds)/np.pi)@cs for i in range(0,len(t),20000)])-beta*np.sinc(t/np.pi)-kappa*np.cos(t)
J={}
for (l,a,b),c in prod.items():
    for r in (a,b):
        if (l,r) not in J: J[l,r]=spherical_jn(l,float(r)*t)
    K+=float(c)*J[l,a]*J[l,b]
g=K.min(); print("float min",g,"at",t[K.argmin()])
h=lambda p: hashlib.sha256(open(p,"rb").read()).hexdigest()
import os
cert={"format":"m1r3-combined-v1","windows_cert":os.path.basename(wc),"windows_sha256":h(wc),"anchored_cert":os.path.basename(an),"anchored_sha256":h(an),
      "scale":S,"row_weights":[S]*len(A["rows"]),"block_weights":[S]*len(A["harmonics"]),"beta":int(round(beta*S)),"kappa":int(round(kappa*S)),"gamma":int(math.floor((g-margin)*S))}
json.dump(cert,open(out,"w"),indent=1); print("written",out)
