#!/usr/bin/env python3
"""round_block.py SOL.pkl SHARP.json OUT_ANCHORED.json [EPS]
Round an SDP shell block (shell_sdp.py output) to exact rationals in the format of Wong's certificates and repair positive
semidefiniteness by shifting tau (diagonal of every mode), b0 and W_l by EPS; then check with Wong's exact routines.
The finite rows of SHARP.json are kept with weights from the solution (theta), the block gets weight 1."""
import sys, json, pickle, math, numpy as np
from fractions import Fraction as Q
sys.path.insert(0, __import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..")); import anchored_rows as AR
sol = pickle.load(open(sys.argv[1], "rb")); sharp = AR.load(sys.argv[2]); out = sys.argv[3]
EPS = float(sys.argv[4]) if len(sys.argv) > 4 else 1e-6
S = 10**14; n = len(sol["R"]); k = sol["k"]
Rstr = [str(Q(r).limit_denominator(1000)) for r in sol["R"]]
Rq = [Q(r) for r in Rstr]
ang = [[(a * a + b * b - 1) / (2 * a * b) for b in Rq] for a in Rq]
def I(x): return int(round(float(x) * S))
def symI(M): M = np.asarray(M); M = (M + M.T) / 2; return [[I(M[i, j]) for j in range(n)] for i in range(n)]
def nonneg(M, sym=False):
    M = np.asarray(M, dtype=float)
    if sym: M = (M + M.T) / 2
    return [[max(0, I(M[i, j])) for j in range(n)] for i in range(n)]
T = symI(sol["Tm"])
for i in range(n):
    for j in range(n):
        if not abs(ang[i][j]) < 1: T[i][j] = 0
tau = [I(v - EPS) for v in sol["tau"]]
H = [nonneg(m, True) for m in sol["H"]]; V = [nonneg(m, True) for m in sol["V"]]
F = [nonneg(m) for m in sol["F"]]; X = [nonneg(m) for m in sol["X"]]; Y = [nonneg(m) for m in sol["Y"]]
b0 = I(sol["b0"] + EPS); z = [I(v) for v in sol["z"]]
W = {}
for l, M in sol["W"].items():
    M = (np.asarray(M) + np.asarray(M).T) / 2 + EPS * np.eye(n + 1)
    W[str(l)] = [[I(M[i, j]) for j in range(n + 1)] for i in range(n + 1)]
triplets = []
for ri, (ti, p, r, o) in enumerate(sol["roles"]):
    w = I(sol["rw"][ri])
    if w: triplets.append([p, r, o, w])
# supplies: rounded, then raised so that every orbit balances exactly
bal = {}
for p, r, o, w in triplets: key = tuple(sorted((p, r, o))); bal[key] = bal.get(key, 0) + w
trifund = []
for ti, (i, j, q) in enumerate(sol["tris"]):
    s = [max(0, I(v)) for v in sol["sup"][ti]]
    need = bal.get((i, j, q), 0) - sum(s)
    if need > 0: s[0] += need
    if any(s): trifund.append([i, j, q] + s)
blk = dict(kind="block", R=Rstr, scale=S, degree=k, w="1", T=T, tau=tau, joint0=[b0] + z, upper=H, lower=V,
           occ_single=F, vac_mixed=X, occ_empty=Y, jointW=W, triplets=triplets, trifund=trifund)
# finite rows: Wong's rows with weights theta (relative to their stored weight)
rows = []
for c, th in zip(sharp["rows"], sol["th"]):
    if th <= 1e-12: continue
    r = dict(c); r["w"] = str(Q(c["w"]) * Q(int(round(th * 10**12)), 10**12)); rows.append(r)
doc = dict(format="r3-seventh-chord-v1", rows=rows, harmonics=[blk], lam="1", bound="1")
json.dump(doc, open(out, "w"))
b, f, p = AR.shell_block(json.loads(json.dumps(blk)))
print("exact checks of the block passed; beta_block = %.6f, %d sinc terms, %d products" % (float(b), len(f), len(p)))
