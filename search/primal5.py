#!/usr/bin/env python3
"""primal5.py -- primal of a Wong-type anchored block with Bernstein degree K (float prototype).
Variables: mu (t-grid), phi (d-grid, radii), Legendre moment matrices M_l (l=0..L) of the conditional triple density
m_ij(c) = sum_l (2l+1) M_l[ij] P_l(c) (truncated at L), delta.  Bernstein-tested Boolean constraints of degree K
(upper: m <= phi(d); lower: m >= 0; single: m <= phi_i, phi_j; vac: m >= phi_i + phi_j - 1), PSD modes, bridges, point
constraints (diag at c=1, unit chords, re-rooting) through the truncated series.  Maximise delta.
env: K (Bernstein degree), L, BRIDGE, EXT1, SOPT"""
import sys, os, json, math, time, numpy as np, cvxpy as cp, scipy.sparse as sp
from fractions import Fraction as Fr
from scipy.special import spherical_jn, eval_legendre
log = lambda *a: print(*a, flush=True); T0 = time.time(); E = lambda k, d: os.environ.get(k, d)
R = [float(Fr(r)) for r in (sys.argv[1:] or "147/1000 67/250 321/1000 413/1000 27/50 333/500 731/1000 417/500 49/50 521/500 117/100".split())]
n = len(R); K = int(E("K", "3")); L = int(E("L", "40")); LB = int(E("BRIDGE", "24")); EXT1 = E("EXT1", "1") == "1"
EPS = float(E("EPS", "1e-6")); TMAX = float(E("TMAX", "120")); HD = 0.004
tg = np.concatenate([np.arange(0.04, 40, 0.04), np.arange(40, TMAX, 1.0)]); nt = len(tg)
def sinc(x): return np.sinc(np.asarray(x) / np.pi)
dg = np.arange(0, 2.5, HD); nd = len(dg)
here = os.path.dirname(os.path.abspath(__file__))
rows = [c for c in json.load(open(os.path.join(here, "comps_sharp.json"))) if c["tag"].lower() != "shell" and min(float(Fr(d)) for d in c["fixed"]) > 0.0025]
def mu_tab(k):
    out = np.zeros((k + 1, k + 1))
    for a in range(k + 1):
        for l in range(k + 1):
            ev = Fr(0); mv = Fr(1)
            for j in range(l + 1):
                ev += (-1) ** (l + j) * math.comb(l, j) * math.comb(l + j, j) * mv; mv *= Fr(a + j + 1, k + j + 2)
            out[a, l] = float(ev)
    return out
MUT = mu_tab(K)
pairs = [(i, j) for i in range(n) for j in range(i, n)]; pidx = {p: k for k, p in enumerate(pairs)}; NP = len(pairs)
def P(i, j): return pidx[(min(i, j), max(i, j))]
o_mu, o_pR, o_M = 0, nt, nt + n; o_dl = o_M + (L + 1) * NP; NX = o_dl + 1; DL = o_dl
def Mi(l, i, j): return o_M + l * NP + P(i, j)
class Rows:
    def __init__(s): s.r = []; s.c = []; s.v = []; s.b = []; s.k = 0
    def add(s, terms, rhs):
        for c, v in terms: s.r.append(s.k); s.c.append(c); s.v.append(v)
        s.b.append(rhs); s.k += 1
    def mat(s): return sp.csr_matrix((s.v, (s.r, s.c)), shape=(s.k, NX)), np.array(s.b)
EQ = Rows(); LE = Rows(); MU = list(range(nt))
def phi_terms(d, sgn=1.0): return [(DL, sgn)] + list(zip(MU, sgn * sinc(tg * d)))
for i, r in enumerate(R): EQ.add([(o_pR + i, 1.0)] + phi_terms(r, -1.0), 0.0)
EQ.add([(DL, 1.0)] + list(zip(MU, np.ones(nt))), 1.0)
EQ.add(phi_terms(1.0), 0.0)
EQ.add(list(zip(MU, np.cos(tg) - sinc(tg))), 0.0)
for dd in dg: LE.add(phi_terms(dd, -1.0), 0.0); LE.add(phi_terms(dd), 1.0)
for c in rows:
    prof = sum(float(Fr(cc)) * sinc(math.sqrt(float(Fr(d))) * tg) for d, cc in c["fixed"].items()); ph = sum(float(Fr(cc)) for cc in c["fixed"].values())
    LE.add(list(zip(MU, prof)) + [(DL, ph)], float(Fr(c["B"])))
def wpoint(i, j, c):   # m_ij(c) as terms
    return [(Mi(l, i, j), (2 * l + 1) * eval_legendre(l, c)) for l in range(L + 1)]
neg = lambda t: [(a, -b) for a, b in t]
for i in range(n): EQ.add(wpoint(i, i, 1.0) + [(o_pR + i, -1.0)], 0.0)
for (i, j) in pairs:
    c = (R[i]**2 + R[j]**2 - 1) / (2 * R[i] * R[j])
    if -1 < c < 1: EQ.add(wpoint(i, j, c), 0.0)
ang = lambda p, q, o: (p * p + q * q - o * o) / (2 * p * q)
for i in range(n):
    for j in range(i, n):
        for k in range(j, n):
            a, b, cc = R[i], R[j], R[k]
            if a + b <= cc or a + cc <= b or b + cc <= a: continue
            e1 = wpoint(i, j, ang(a, b, cc)); e2 = wpoint(i, k, ang(a, cc, b)); e3 = wpoint(j, k, ang(b, cc, a))
            EQ.add(e1 + neg(e2), 0.0); EQ.add(e1 + neg(e3), 0.0)
# Bernstein-tested constraints: int beta_a m = sum_{l<=K} (2l+1) mu_al M_l ; int beta_a phi(d(c)) = delta + sum_t mu_t sum_l (2l+1) mu_al j_l j_l
SETS = E("SETS", "ULSV")
for (i, j) in pairs:
    J = {l: spherical_jn(l, tg * R[i]) * spherical_jn(l, tg * R[j]) for l in range(K + 1)}
    for a in range(K + 1):
        bw = [(Mi(l, i, j), (2 * l + 1) * MUT[a, l]) for l in range(K + 1)]
        bphi = [(DL, 1.0)] + list(zip(MU, sum((2 * l + 1) * MUT[a, l] * J[l] for l in range(K + 1))))
        if "U" in SETS: LE.add(bw + neg(bphi), 0.0)                                   # m <= phi(d)
        if "L" in SETS: LE.add(neg(bw), 0.0)                                          # m >= 0
        if "S" in SETS: LE.add(bw + [(o_pR + i, -1.0)], 0.0); LE.add(bw + [(o_pR + j, -1.0)], 0.0)   # m <= phi_i, phi_j
        if "V" in SETS: LE.add(neg(bw) + [(o_pR + i, 1.0), (o_pR + j, 1.0)], 1.0)       # m >= phi_i + phi_j - 1
Aeq, beq = EQ.mat(); Ale, ble = LE.mat()
import scipy.linalg as sl
_Q, _R, _piv = sl.qr(Aeq.toarray().T, pivoting=True, mode="economic"); _d = np.abs(np.diag(_R)); _rk = int((_d > 1e-9 * _d[0]).sum())
_keep = np.sort(_piv[:_rk]); Aeq = Aeq[_keep]; beq = beq[_keep]
x = cp.Variable(NX); cons = [Aeq @ x == beq, Ale @ x <= ble, x[o_mu:o_mu + nt] >= 0]
ext = R + ([1.0] if EXT1 else [])
for l in range(L + 1):
    m1 = n + 1 if l == 0 else n; off = 1 if l == 0 else 0; r_, c_, v_ = [], [], []; c0 = np.zeros(m1 * m1)
    for i in range(n):
        for j in range(n): r_.append((i + off) * m1 + j + off); c_.append(Mi(l, i, j)); v_.append(1.0)
    if l == 0:
        c0[0] = 1.0
        for i in range(n): r_ += [i + 1, (i + 1) * m1]; c_ += [o_pR + i] * 2; v_ += [1.0, 1.0]
    G = sp.csr_matrix((v_, (r_, c_)), shape=(m1 * m1, NX)); cons.append(cp.reshape(G @ x + c0, (m1, m1), order="C") + EPS * np.eye(m1) >> 0)
    if 1 <= l <= LB:
        Jl = spherical_jn(l, np.outer(tg, ext)); m1 = len(ext); r3, c3, v3 = [], [], []
        for a in range(m1):
            for b in range(m1):
                r3 += [a * m1 + b] * nt; c3 += MU; v3 += list(Jl[:, a] * Jl[:, b])
                if a < n and b < n: r3.append(a * m1 + b); c3.append(Mi(l, a, b)); v3.append(-1.0)
        GB = sp.csr_matrix((v3, (r3, c3)), shape=(m1 * m1, NX)); cons.append(cp.reshape(GB @ x, (m1, m1), order="C") + EPS * np.eye(m1) >> 0)
prob = cp.Problem(cp.Maximize(x[DL]), cons)
log("built NX %d (%.0fs)" % (NX, time.time() - T0))
prob.solve(solver="CLARABEL", **json.loads(E("SOPT", '{"static_regularization_constant": 1e-6}')))
log("K=%d L=%d: status %s, delta = %.6f  (%.0fs)" % (K, L, prob.status, x.value[DL] if x.value is not None else float("nan"), time.time() - T0))
