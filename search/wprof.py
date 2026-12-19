# Rebuild Wong's radial profile F_W(xi) = sum c_d sinc(2 pi d xi) + sum c j_l(2 pi a xi) j_l(2 pi b xi)
# and constant B_W from a certificate JSON (validity checks NOT done here; this is only for the experiment).
import json, sys
from fractions import Fraction as Q
from collections import defaultdict
from itertools import combinations
from math import comb
def rat(x): return Q(x)
def bern(k,i):
    # mu_{a,l} = int beta_a P_l over t=2s-1, s ~ Beta(a+1,k-a+1)
    out=[]
    for l in range(k+1):
        ev=Q(0); mv=Q(1)
        for j in range(l+1):
            ev+=(-1)**(l+j)*comb(l,j)*comb(l+j,j)*mv
            mv*=Q(i+j+1,k+j+2)
        out.append(ev)
    return out
def profile(doc):
    beta=Q(0); fixed=defaultdict(Q); prod=defaultdict(Q)
    for row in doc["rows"]:
        V=[tuple(map(rat,p)) for p in row["vertices"]]; w=rat(row["w"]); sc=rat(row.get("scale2",1))
        beta+=w*sum(row["A"])
        for (i,j),b in zip(combinations(range(len(V)),2),row["B"]):
            if b: fixed[sc*sum((x-y)**2 for x,y in zip(V[i],V[j]))]-=w*b
    for row in doc["harmonics"]:
        w=rat(row["w"]); S=row["scale"]; R=[rat(r) for r in row["R"]]; k=row["degree"]; n=len(R)
        tau=[Q(z,S) for z in row["tau"]]
        def mats(key):
            raw=row.get(key); 
            if raw is None: return [[[Q(0)]*n for _ in range(n)] for _ in range(k+1)]
            return [[[Q(z,S) for z in r] for r in M] for M in raw]
        H=mats("upper"); F=mats("occ_single"); X=mats("vac_mixed"); Y=mats("occ_empty")
        j0=row["joint0"]; fund=[Q(0)]*n
        for i,j,kk,a0,a1,a2 in row.get("trifund",[]):
            for at,v in ((i,a0),(j,a1),(kk,a2)): fund[at]+=Q(v,S)
        lin=[2*Q(j0[i+1],S)+tau[i]-fund[i] for i in range(n)]
        b=Q(j0[0],S)
        for a in range(k+1):
            for i in range(n):
                for j in range(n):
                    lin[i]+=-F[a][i][j]+X[a][i][j]+Y[a][i][j]; lin[j]+=Y[a][i][j]; b+=X[a][i][j]+Y[a][i][j]
        mu=[bern(k,a) for a in range(k+1)]
        beta+=w*b
        for r,c in zip(R,lin): fixed[r*r]+=w*c
        for l in range(k+1):
            for i in range(n):
                for j in range(n):
                    c=-(2*l+1)*sum(mu[a][l]*(H[a][i][j]-X[a][i][j]) for a in range(k+1))
                    if c: u,v=sorted((R[i],R[j])); prod[l,u,v]+=w*c
        ext=R+[Q(1)]
        for key,M in row["jointW"].items():
            l=int(key)
            for i,u in enumerate(ext):
                for j,v in enumerate(ext):
                    c=-(2*l+1)*Q(M[i][j],S)
                    if c: a_,b_=sorted((u,v)); prod[l,a_,b_]+=w*c
    fixed={d:c for d,c in fixed.items() if c}; prod={k_:c for k_,c in prod.items() if c}
    phi=sum(fixed.values())+sum(c for (l,_,_),c in prod.items() if l==0)
    return beta,phi,fixed,prod
if __name__=="__main__":
    doc=json.load(open(sys.argv[1]))
    beta,phi,fixed,prod=profile(doc); lam=Q(doc["lam"])
    print("B",beta,float(beta)); print("Phi",float(phi)); print("bound check",(beta+lam)/(phi+lam)==Q(doc["bound"]),float((beta+lam)/(phi+lam)))
    print(len(fixed),"sinc",len(prod),"products")
    json.dump({"B":str(beta),"Phi":str(phi),"fixed":{str(d):str(c) for d,c in fixed.items()},
               "prod":[[l,str(a),str(b),str(c)] for (l,a,b),c in prod.items()]},open(sys.argv[2],"w"))
