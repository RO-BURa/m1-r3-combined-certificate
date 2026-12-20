#!/usr/bin/env python3
"""primal3.py -- floating-point PRIMAL relaxation (prototype), single-anchored shell model, normalised by delta.
Variables: mu = nu/delta on a t-grid, phi = F/delta on a d-grid and at radii, m_ij(c) = conditional triple density
(given an occupied anchor) at c-nodes, and delta. All constraints linear/SDP; maximise delta.
env: L, NC, BRIDGE, ROWS, KAPPA, ANCH (0: LP only), DLO (for the 1/delta bound), TMAX, HD"""
import sys, os, json, math, time, numpy as np, cvxpy as cp, scipy.sparse as sp
from fractions import Fraction as Fr
from scipy.special import spherical_jn, eval_legendre
log = lambda *a: print(*a, flush=True); T0 = time.time()
E = lambda k, d: os.environ.get(k, d)
R = [float(Fr(r)) for r in (sys.argv[1:] or "147/1000 67/250 321/1000 413/1000 27/50 333/500 731/1000 417/500 49/50 521/500 117/100".split())]
n = len(R); L = int(E("L", "20")); NC = int(E("NC", "60")); LB = int(E("BRIDGE", str(L)))
ROWS = E("ROWS", "1") == "1"; KAP = E("KAPPA", "1") == "1"; ANCH = E("ANCH", "1") == "1"; DLO = float(E("DLO", "0.12"))
TMAX = float(E("TMAX", "120")); EPS = float(E("EPS", "1e-6")); HD = float(E("HD", "0.004"))
tg = np.concatenate([np.arange(0.04, 40, 0.04), np.arange(40, TMAX, 1.0)]); nt = len(tg)
def sinc(x): return np.sinc(np.asarray(x) / np.pi)
dg = np.arange(0, float(E("DMAX", "2.5")), HD); nd = len(dg)
here = os.path.dirname(os.path.abspath(__file__))
rows = [c for c in json.load(open(os.path.join(here, "comps_sharp.json"))) if c["tag"].lower() != "shell" and min(float(Fr(d)) for d in c["fixed"]) > float(E("DMIN2", "0.0025"))]
cn = np.cos(np.pi * np.arange(NC) / (NC - 1))[::-1]
if E("CHORDNODES", "0") == "1":
    _ex = []
    for _i in range(n):
        for _j in range(_i, n):
            _c = (R[_i]**2 + R[_j]**2 - 1) / (2 * R[_i] * R[_j])
            if -1 < _c < 1: _ex.append(_c)
    _ex += list(1 - np.geomspace(1e-4, 0.05, 12))
    cn = np.unique(np.round(np.concatenate([cn, _ex]), 12)); NC = len(cn)
fine = np.linspace(-1, 1, 40001); hat = np.array([np.interp(fine, cn, np.eye(NC)[m]) for m in range(NC)])
Qw = np.array([[np.trapezoid(hat[m] * eval_legendre(l, fine), fine) / 2 for m in range(NC)] for l in range(L + 1)])
pairs = [(i, j) for i in range(n) for j in range(i, n)] if ANCH else []; pidx = {p: k for k, p in enumerate(pairs)}
def P(i, j): return pidx[(min(i, j), max(i, j))]
o_mu, o_pd, o_pR, o_m = 0, nt, nt + nd, nt + nd + n; o_dl = o_m + len(pairs) * NC; NX = o_dl + 1

# ---------------- pair-anchored block (two occupied points a=0, b=rho*e_z) ----------------
PAIR = E("PAIR", "") != ""
if PAIR:
    p0 = int(E("PAIR", "0")); rho = R[p0]
    PRAD = [int(v) for v in E("PRAD", ",".join(map(str, range(n)))).split(",")]
    PK = int(E("PK", "16")); PM = int(E("PM", "10"))
    circ = []
    for i in PRAD:
        for j in PRAD:
            h = (R[i]**2 - R[j]**2 + rho**2) / (2 * rho); s2 = R[i]**2 - h * h
            if s2 > 1e-4: circ.append((i, j, h, math.sqrt(s2)))
    NCI = len(circ); cpairs = [(u, v) for u in range(NCI) for v in range(u, NCI)]; cpid = {p: k for k, p in enumerate(cpairs)}
    dph = np.linspace(0, np.pi, PK)
    fph = np.linspace(0, np.pi, 20001); hph = np.array([np.interp(fph, dph, np.eye(PK)[k]) for k in range(PK)])
    WQ = np.array([[np.trapezoid(hph[k] * np.cos(mm * fph), fph) / np.pi for k in range(PK)] for mm in range(PM + 1)])
    o_q = NX; NX = o_q + len(cpairs) * PK
    def qi(u, v, k): return o_q + cpid[(min(u, v), max(u, v))] * PK + k
    log("pair block: rho %.4f, circles %d, circle pairs %d, q vars %d" % (rho, NCI, len(cpairs), len(cpairs) * PK))
def mi(k, j): return o_m + k * NC + j
def interp_c(c):
    j = int(np.clip(np.searchsorted(cn, c) - 1, 0, NC - 2)); a = (c - cn[j]) / (cn[j + 1] - cn[j]); return [(j, 1 - a), (j + 1, a)]
def interp_d(d):
    j = min(int(d / HD), nd - 2); a = (d - dg[j]) / HD; return [(o_pd + j, 1 - a), (o_pd + j + 1, a)]
class Rows:
    def __init__(s): s.r = []; s.c = []; s.v = []; s.b = []; s.k = 0
    def add(s, terms, rhs):
        for c, v in terms: s.r.append(s.k); s.c.append(c); s.v.append(v)
        s.b.append(rhs); s.k += 1
    def mat(s): return sp.csr_matrix((s.v, (s.r, s.c)), shape=(s.k, NX)), np.array(s.b)
EQ = Rows(); LE = Rows(); MU = list(range(nt)); DL = o_dl
for j in range(nd): EQ.add([(o_pd + j, 1.0), (DL, -1.0)] + list(zip(MU, -sinc(tg * dg[j]))), 0.0)
for i, r in enumerate(R): EQ.add([(o_pR + i, 1.0), (DL, -1.0)] + list(zip(MU, -sinc(tg * r))), 0.0)
EQ.add([(DL, 1.0)] + list(zip(MU, np.ones(nt))), 1.0)
EQ.add([(DL, 1.0)] + list(zip(MU, sinc(tg))), 0.0)
if KAP: EQ.add(list(zip(MU, np.cos(tg) - sinc(tg))), 0.0)
for j in range(nd): LE.add([(o_pd + j, -1.0)], 0.0); LE.add([(o_pd + j, 1.0)], 1.0)
if ROWS:
    for c in rows:
        prof = sum(float(Fr(cc)) * sinc(math.sqrt(float(Fr(d))) * tg) for d, cc in c["fixed"].items())
        phi = sum(float(Fr(cc)) for cc in c["fixed"].values())
        LE.add(list(zip(MU, prof)) + [(DL, phi)], float(Fr(c["B"])))
neg = lambda t: [(a, -b) for a, b in t]
for (i, j) in pairs:
    k = P(i, j)
    for q, c in enumerate(cn):
        dd = math.sqrt(max(R[i]**2 + R[j]**2 - 2 * R[i] * R[j] * c, 0.0)); w = (mi(k, q), 1.0); W_ = (mi(k, q), -1.0)
        Fi = (o_pR + i, 1.0); Fj = (o_pR + j, 1.0); Fd = interp_d(dd)
        LE.add([W_], 0.0); LE.add([w, (Fi[0], -1.0)], 0.0); LE.add([w, (Fj[0], -1.0)], 0.0)
        LE.add([W_, Fi, Fj], 1.0)
        if E("THIRD", "1") == "1":
            LE.add([w] + neg(Fd), 0.0); LE.add([W_, Fi] + Fd, 1.0); LE.add([W_, Fj] + Fd, 1.0)
            LE.add([w, (Fi[0], -1.0), (Fj[0], -1.0)] + neg(Fd), 1 / DLO - 3)
if ANCH:
    for i in range(n): EQ.add([(mi(P(i, i), NC - 1), 1.0), (o_pR + i, -1.0)], 0.0)
    for (i, j) in pairs:
        c = (R[i]**2 + R[j]**2 - 1) / (2 * R[i] * R[j])
        if -1 < c < 1: EQ.add([(mi(P(i, j), q), a) for q, a in interp_c(c)], 0.0)
    ang = lambda p, q, o: (p * p + q * q - o * o) / (2 * p * q); nre = 0
    for i in range(n):
        for j in range(i, n):
            for k in range(j, n):
                a, b, cc = R[i], R[j], R[k]
                if a + b <= cc or a + cc <= b or b + cc <= a: continue
                e = [[(mi(P(i, j), q), v) for q, v in interp_c(ang(a, b, cc))], [(mi(P(i, k), q), v) for q, v in interp_c(ang(a, cc, b))],
                     [(mi(P(j, k), q), v) for q, v in interp_c(ang(b, cc, a))]]
                for e2 in e[1:]: EQ.add(e[0] + neg(e2), 0.0)
                nre += 1
def mexpr(i, j, c):
    c = min(max(c, -1.0), 1.0); return [(mi(P(i, j), q), v) for q, v in interp_c(c)]
def geo(u, v, dl):
    i, j, h, s_ = circ[u]; k, l, h2, s2_ = circ[v]; cd = math.cos(dl)
    d = math.sqrt(max(s_**2 + s2_**2 - 2 * s_ * s2_ * cd + (h - h2)**2, 0.0))
    ca = (s_ * s2_ * cd + h * h2) / (R[i] * R[k]); cb = (s_ * s2_ * cd + (h - rho) * (h2 - rho)) / (R[j] * R[l])
    return d, ca, cb
if PAIR:
    from itertools import combinations
    Tc = [mexpr(p0, circ[u][0], circ[u][2] / R[circ[u][0]]) for u in range(NCI)]
    for u in range(NCI): EQ.add([(qi(u, u, 0), 1.0)] + neg(Tc[u]), 0.0)
    nb = 0
    for (u, v) in cpairs:
        i, j, _, _ = circ[u]; k, l, _, _ = circ[v]
        for kk in range(PK):
            if u == v and kk == 0: continue
            d, ca, cb = geo(u, v, dph[kk])
            Pset = {"A": [], "B": [], "p": [], "q": []}
            prob_ = {}
            one = ("const", 1.0)
            prob_[frozenset("A")] = [one]; prob_[frozenset("B")] = [one]; prob_[frozenset("p")] = [one]; prob_[frozenset("q")] = [one]
            prob_[frozenset("AB")] = [(o_pR + p0, 1.0)]; prob_[frozenset("Ap")] = [(o_pR + i, 1.0)]; prob_[frozenset("Bp")] = [(o_pR + j, 1.0)]
            prob_[frozenset("Aq")] = [(o_pR + k, 1.0)]; prob_[frozenset("Bq")] = [(o_pR + l, 1.0)]; prob_[frozenset("pq")] = interp_d(d)
            prob_[frozenset("ABp")] = Tc[u]; prob_[frozenset("ABq")] = Tc[v]; prob_[frozenset("Apq")] = mexpr(i, k, ca); prob_[frozenset("Bpq")] = mexpr(j, l, cb)
            prob_[frozenset("ABpq")] = [(qi(u, v, kk), 1.0)]; prob_[frozenset()] = [("const", 1.0 / DLO)]
            full = "ABpq"
            for r_ in range(5):
                for U in combinations(full, r_):
                    U = frozenset(U); terms = []; cst = 0.0
                    for r2 in range(len(U), 5):
                        for V in combinations(full, r2):
                            V = frozenset(V)
                            if not U <= V: continue
                            sg = (-1) ** (len(V) - len(U))
                            for c_, val in prob_[V]:
                                if c_ == "const": cst += sg * val
                                else: terms.append((c_, sg * val))
                    LE.add([(c_, -val) for c_, val in terms], cst); nb += 1   # sum >= 0  <=>  -sum_terms <= cst
    log("pair Boolean rows %d" % nb)
Aeq, beq = EQ.mat(); Ale, ble = LE.mat()
import scipy.linalg as sl
_Q, _R, _piv = sl.qr(Aeq.toarray().T, pivoting=True, mode="economic"); _d = np.abs(np.diag(_R)); _rk = int((_d > 1e-9 * _d[0]).sum())
_keep = np.sort(_piv[:_rk]); Aeq = Aeq[_keep]; beq = beq[_keep]
x = cp.Variable(NX); cons = [Aeq @ x == beq, Ale @ x <= ble, x[o_mu:o_mu + nt] >= 0]
ext = R + ([1.0] if E("EXT1","1")=="1" else [])
if ANCH:
    for l in range(L + 1):
        m1 = n + 1 if l == 0 else n; off = 1 if l == 0 else 0
        r_, c_, v_ = [], [], []
        for i in range(n):
            for j in range(n):
                k = P(i, j)
                for q in range(NC): r_.append((i + off) * m1 + j + off); c_.append(mi(k, q)); v_.append(Qw[l, q])
        c0 = np.zeros(m1 * m1)
        if l == 0:
            c0[0] = 1.0
            for i in range(n): r_ += [i + 1, (i + 1) * m1]; c_ += [o_pR + i] * 2; v_ += [1.0, 1.0]
        G = sp.csr_matrix((v_, (r_, c_)), shape=(m1 * m1, NX))
        cons.append(cp.reshape(G @ x + c0, (m1, m1), order="C") + EPS * np.eye(m1) >> 0)
        if l <= LB:
            J = spherical_jn(l, np.outer(tg, ext)); m1 = len(ext); r3, c3, v3 = [], [], []
            for a in range(m1):
                for b in range(m1):
                    r3 += [a * m1 + b] * nt; c3 += MU; v3 += list(J[:, a] * J[:, b])
                    if l == 0: r3.append(a * m1 + b); c3.append(DL); v3.append(1.0)
                    if a < n and b < n:
                        k = P(a, b)
                        for q in range(NC): r3.append(a * m1 + b); c3.append(mi(k, q)); v3.append(-Qw[l, q])
            GB = sp.csr_matrix((v3, (r3, c3)), shape=(m1 * m1, NX))
            cons.append(cp.reshape(GB @ x, (m1, m1), order="C") + EPS * np.eye(m1) >> 0)
if PAIR:
    fine_k = np.linspace(0, np.pi, 4 * PK - 3)
    def lin_mat(entry_fn, mm, border=None):
        """matrix (NCI(+1))^2 rows: entry (u,v) = sum_k WQ[mm,k] * expr_k(u,v); border: (corner_terms, [col_terms_u])"""
        off = 1 if border is not None else 0; m1 = NCI + off; r_, c_, v_ = [], [], []; c0 = np.zeros(m1 * m1)
        def put(a, b, terms, scale=1.0):
            for col, val in terms:
                if col == "const": c0[a * m1 + b] += scale * val
                else: r_.append(a * m1 + b); c_.append(col); v_.append(scale * val)
        for u in range(NCI):
            for v in range(NCI):
                for kk in range(PK):
                    t = entry_fn(u, v, kk)
                    if t: put(u + off, v + off, t, WQ[mm, kk])
        if border is not None:
            corner, colt = border; put(0, 0, corner)
            for u in range(NCI): put(0, u + 1, colt[u]); put(u + 1, 0, colt[u])
        G = sp.csr_matrix((v_, (r_, c_)), shape=(m1 * m1, NX)); return cp.reshape(G @ x + c0, (m1, m1), order="C"), m1
    def eQ(u, v, kk): return [(qi(u, v, kk), 1.0)]
    def eWa(u, v, kk): d, ca, cb = geo(u, v, dph[kk]); return mexpr(circ[u][0], circ[v][0], ca)
    def eWb(u, v, kk): d, ca, cb = geo(u, v, dph[kk]); return mexpr(circ[u][1], circ[v][1], cb)
    def eU(u, v, kk): d, ca, cb = geo(u, v, dph[kk]); return interp_d(d)
    def comb_(*fs):
        def f(u, v, kk):
            out = []
            for sg, fn in fs: out += [(c_, sg * val) for c_, val in fn(u, v, kk)]
            return out
        return f
    for mm in range(PM + 1):
        bord = (mm == 0)
        specs = [
            (eQ, ([(o_pR + p0, 1.0)], Tc)),
            (comb_((1, eWa), (-1, eQ)), ([("const", 1.0), (o_pR + p0, -1.0)], [[(o_pR + circ[u][0], 1.0)] + neg(Tc[u]) for u in range(NCI)])),
            (comb_((1, eWb), (-1, eQ)), ([("const", 1.0), (o_pR + p0, -1.0)], [[(o_pR + circ[u][1], 1.0)] + neg(Tc[u]) for u in range(NCI)])),
            (comb_((1, eU), (-1, eWa), (-1, eWb), (1, eQ)), ([("const", 1.0 / DLO - 2.0), (o_pR + p0, 1.0)],
                 [[("const", 1.0), (o_pR + circ[u][0], -1.0), (o_pR + circ[u][1], -1.0)] + Tc[u] for u in range(NCI)])),
        ]
        for fn, border in specs:
            Mx, m1 = lin_mat(fn, mm, border if bord else None)
            cons.append((Mx + Mx.T) / 2 + EPS * np.eye(m1) >> 0)
    log("pair PSD added (%.0fs)" % (time.time() - T0))
prob = cp.Problem(cp.Maximize(x[DL]), cons)
log("built: NX %d, eq %d, le %d (%.0fs)" % (NX, Aeq.shape[0], Ale.shape[0], time.time() - T0))
prob.solve(solver=E("SOLVER","CLARABEL"), verbose=E("VERB","0")=="1", **json.loads(E("SOPT","{}")))
log("status %s, delta = %.6f  (%.0fs)" % (prob.status, x.value[DL] if x.value is not None else float('nan'), time.time() - T0))
if x.value is not None: np.save(E("OUT", "xp3.npy"), x.value)
