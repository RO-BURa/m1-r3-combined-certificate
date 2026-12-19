#!/usr/bin/env python3
"""make_cert.py -- floating-point search for the weights of combined.json (not part of the proof).
Usage: make_cert.py cert_m3_twoscale.json sharp.json DSTAR combined.json
Solves, at a fixed target density DSTAR, the linear program over nonnegative weights of the rows and the block of
sharp.json and free beta, kappa that maximises Q(DSTAR) (see verify_combined.py), with the kernel inequality imposed on a
grid of t in (0, 20000] by cutting planes; then rounds the weights to multiples of 1e-12 and sets gamma 3e-6 below the
grid minimum. Only verify_combined.py decides whether the result is valid.  Prepared with an AI Assistant."""
import sys, os, json, hashlib
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import wprof
def kernel_data(path):
    cert=json.load(open(path)); N=int(cert["scale"])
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
    return dict(N=N,G1=G1,Cd={str(k):v for k,v in Cd.items() if v},beta=int(cert["beta"]),kappa=int(cert["kappa"]))
def components(path):
    doc=json.load(open(path)); out=[]
    for row in doc["rows"]:
        b,phi,f,p=wprof.profile({"rows":[row],"harmonics":[]})
        out.append({"tag":row["tag"],"B":str(b),"fixed":{str(d):str(c) for d,c in f.items()},"prod":[]})
    for h in doc["harmonics"]:
        b,phi,f,p=wprof.profile({"rows":[],"harmonics":[h]})
        out.append({"tag":"shell","B":str(b),"fixed":{str(d):str(c) for d,c in f.items()},"prod":[[l,str(a),str(c_),str(c)] for (l,a,c_),c in p.items()]})
    return out
import numpy as np
from fractions import Fraction as Fr
from scipy.special import spherical_jn
from scipy.optimize import linprog
k=kernel_data(sys.argv[1]); N=k["N"]; comps=components(sys.argv[2])
ds=np.array([float(Fr(q))**0.5 for q in k["Cd"]]); cs=np.array([v/N for v in k["Cd"].values()])
beta=k["beta"]/N; kap=k["kappa"]/N; G1=k["G1"]/N; MU=0.0169858163   # sum of window maxima of cert_m3_twoscale.json (printed by verify_m3.py); search only
t=np.concatenate([np.arange(5e-4,30,2.5e-4),np.arange(30,700,2e-3),np.arange(700,20000,0.02)])
def blk(f,n=20000): return np.concatenate([f(t[i:i+n]) for i in range(0,len(t),n)])
SN=np.sinc(t/np.pi); CO=np.cos(t)
KU=blk(lambda x:(cs[None,:]*np.sinc(np.outer(x,ds)/np.pi)).sum(1))-beta*SN-kap*CO
K0=cs.sum()-beta-kap
Ws=[];Bs=[];Ps=[]
for c in comps:
    wd=np.array([float(Fr(d))**0.5 for d in c["fixed"]]); wc=np.array([float(Fr(x)) for x in c["fixed"].values()])
    W=blk(lambda x:(wc[None,:]*np.sinc(np.outer(x,wd)/np.pi)).sum(1)) if len(wd) else np.zeros_like(t)
    phi=wc.sum()
    for l,a,b,cc in c["prod"]:
        W+=float(Fr(cc))*spherical_jn(l,float(Fr(a))*t)*spherical_jn(l,float(Fr(b))*t)
        if l==0: phi+=float(Fr(cc))
    Ws.append(W); Bs.append(float(Fr(c["B"]))); Ps.append(phi)
Ws=np.array(Ws); m=len(Ws)
def maxQ(d, use):
    c=-np.concatenate([[d*d*Ps[i]-Bs[i]*d for i in range(m)],[-d*d,-d*d,d-d*d]])
    const=d*d*K0+G1*d-MU
    bnds=[(0,1e5 if use else 0)]*m+[(-100,100)]*2+[(-10,10)]
    idx=np.unique(np.concatenate([np.argsort(KU)[:50],np.arange(0,len(t),2000)]))
    for it in range(80):
        A=np.concatenate([-Ws[:,idx].T,SN[idx,None],CO[idx,None],np.ones((len(idx),1))],1)
        r=linprog(c,A_ub=A,b_ub=KU[idx],bounds=bnds,method="highs"); x=r.x
        tot=KU+x[:m]@Ws-x[m]*SN-x[m+1]*CO-x[m+2]
        if tot.min()>-1e-12: break
        viol=np.where(tot<-1e-12)[0]; idx=np.unique(np.concatenate([idx,viol[np.argsort(tot[viol])[:300]]]))
    x[m+2]=(KU+x[:m]@Ws-x[m]*SN-x[m+1]*CO).min()
    return -c@x+const,x

dstar=float(sys.argv[3]); S=10**12
q,x=maxQ(dstar,True); print("Q(dstar)",q)
th=[round(v*S) for v in x[:m]]; thf=np.array([v/S for v in th]); db,dk=x[m],x[m+1]
Btot=sum(thf[i]*Bs[i] for i in range(m)); tot=KU+thf@Ws-db*SN-dk*CO; g=tot.min()
print("grid minimum",g,"at t =",t[tot.argmin()])
beta_t=int(round((beta+db)*S)); kap_t=int(round((kap+dk)*S)); gam_t=int(np.floor((g-3e-6)*S))
h=lambda p: hashlib.sha256(open(p,"rb").read()).hexdigest()
cert={"format":"m1r3-combined-v1","windows_cert":os.path.basename(sys.argv[1]),"windows_sha256":h(sys.argv[1]),
 "anchored_cert":os.path.basename(sys.argv[2]),"anchored_sha256":h(sys.argv[2]),"scale":S,
 "row_weights":[int(v) for v in th[:m-1]],"block_weights":[int(th[m-1])],"beta":beta_t,"kappa":kap_t,"gamma":gam_t}
json.dump(cert,open(sys.argv[4],"w"),indent=1)
