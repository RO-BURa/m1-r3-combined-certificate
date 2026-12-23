#!/usr/bin/env python3
"""mkcert.py MULT.pkl OUT.json [ETA] -- round the multipliers of search_v4.py to a certificate (rationals with scale S),
shifting each Z by a multiple of the identity until it is exactly PSD.  Written with AI Assistant."""
import sys, pickle, json, numpy as np
from fractions import Fraction as Fr
import anchored_rows as AR
m = pickle.load(open(sys.argv[1], "rb")); out = sys.argv[2]; eta = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-6
S = 10 ** 15
eq = {}
for ci, y in m["eq"]: eq[ci] = eq.get(ci, 0) + y
le = {}; kap = 0.0
for ci, sg, y in m["le"]:
    if sg == -1 or (sg == 1 and False): pass
    le.setdefault((ci, sg), 0); le[(ci, sg)] += y
eqo = {str(ci): int(round(y * S)) for ci, y in eq.items() if round(y * S)}
leo = {}
for (ci, sg), y in le.items():
    if sg == 1 and (ci, -1) not in le: leo[str(ci)] = max(0, int(round(y * S)))
# kappa (relaxed in the search as two le rows): becomes an equality multiplier y+ - y-
for (ci, sg), y in le.items():
    if sg == -1 or (ci, -1) in le:
        eqo[str(ci)] = eqo.get(str(ci), 0) + int(round(sg * y * S))
leo = {k: v for k, v in leo.items() if v}
def rat(Z):
    Z = (Z + Z.T) / 2; n = len(Z); lam = np.linalg.eigvalsh(Z).min(); sh = max(0.0, -lam) + 1e-13
    while True:
        Zq = [[int(round((Z[a, b] + (sh if a == b else 0)) * S)) for b in range(n)] for a in range(n)]
        if AR.psd([[Fr(v, S) for v in r] for r in Zq]): return Zq
        sh *= 4
psd = {}
for ci, Z in m["psd"]:
    psd[str(ci)] = [rat(Zm) for Zm in Z] if isinstance(Z, list) else rat(Z)
doc = dict(format="m1r3-v4-lagrange", scale=S, R=m["R"], K=m["K"], L=m["L"], SOS=m.get("SOS", 0), SOSALL=m.get("SOSALL", "0"), SOSTYPES=m.get("SOSTYPES", ""), JBRIDGE=m.get("JBRIDGE", "0"), SOSLO=m.get("SOSLO", 0), LB=m.get("LB", 0), SOSSEL=m.get("SOSSEL"), SPH=m.get("SPH", ""), DLO=m.get("DLO", "3/25"), rows_cert="sharp.json", eta=int(eta * S), eq=eqo, le=leo, psd=psd)
json.dump(doc, open(out, "w")); print("written", out, len(eqo), len(leo), len(psd))
