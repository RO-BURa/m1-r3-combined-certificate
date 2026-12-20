#!/usr/bin/env python3
"""shell_sdp.py -- semidefinite search for a new anchored-shell block (Proposition 5.5 of Wong) jointly with the weights of
finite rows, on top of a FIXED windows kernel.  Floating point search only; the result is rounded and checked exactly elsewhere.
usage: shell_sdp.py KERNEL.npz COMPS.json DSTAR OUT.pkl [LMAX_W] [RADII...]
KERNEL.npz: t, KW (windows kernel incl. its own beta/kappa), K0, G1, MU  (from mk_kernel.py)"""
import sys, os, json, math, pickle, time, numpy as np, cvxpy as cp
from fractions import Fraction as Fr
from scipy.special import spherical_jn, eval_legendre
T0 = time.time(); log = lambda *a: print(*a, flush=True)
NOWIN = sys.argv[1] == 'none'
Z = np.load(sys.argv[1]) if not NOWIN else None; comps = json.load(open(sys.argv[2])); dstar = float(sys.argv[3]); out = sys.argv[4]
LMAXW = int(sys.argv[5]) if len(sys.argv) > 5 else 7
R = [float(Fr(r)) for r in (sys.argv[6:] or "147/1000 67/250 321/1000 413/1000 27/50 333/500 731/1000 417/500 49/50 521/500 117/100".split())]
n = len(R); k = int(os.environ.get("BDEG", "3")); EXACT = 24; LCUT = 1024
if NOWIN:
    tg = np.concatenate([np.arange(5e-4,30,5e-4),np.arange(30,3000,4e-3)]); KW = np.zeros(len(tg)); K0W = G1 = MU = 0.0
else:
    tg = Z["t"]; KW = Z["KW"]; K0W = float(Z["K0"]); G1 = float(Z["G1"]); MU = float(Z["MU"])
def sinc(x): return np.sinc(np.asarray(x) / np.pi)
# --- finite rows (fixed profiles) ---
rows = [c for c in comps if c["tag"] != "shell"]
def rowprof(c, ts):
    v = np.zeros(len(ts))
    for d, cc in c["fixed"].items(): v += float(Fr(cc)) * sinc(math.sqrt(float(Fr(d))) * ts)
    return v
RB = np.array([float(Fr(c["B"])) for c in rows]); RPHI = np.array([sum(float(Fr(x)) for x in c["fixed"].values()) for c in rows])
# --- geometry ---
ang = np.array([[(a * a + b * b - 1) / (2 * a * b) for b in R] for a in R]); chord = np.abs(ang) < 1
def mu_tab(k):
    out = np.zeros((k + 1, k + 1))
    for a in range(k + 1):
        for l in range(k + 1):
            ev = Fr(0); mv = Fr(1)
            for j in range(l + 1):
                ev += (-1) ** (l + j) * math.comb(l, j) * math.comb(l + j, j) * mv; mv *= Fr(a + j + 1, k + j + 2)
            out[a, l] = float(ev)
    return out
MUT = mu_tab(k)
tris = []   # admissible triangle multisets (i<=j<=q)
for i in range(n):
    for j in range(i, n):
        for q in range(j, n):
            a, b, c = R[i], R[j], R[q]
            if a + b <= c or a + c <= b or b + c <= a: continue
            cs = [(b*b + c*c - a*a) / (2*b*c), (a*a + c*c - b*b) / (2*a*c), (a*a + b*b - c*c) / (2*a*b)]
            if all(-0.94 <= x <= 0.94 for x in cs): tris.append((i, j, q))
roles = []   # (tri index, p, r, opp) with p<=r the sides meeting at the vertex
for ti, (i, j, q) in enumerate(tris):
    for opp, (p, r) in {i: (j, q), j: (i, q), q: (i, j)}.items():
        roles.append((ti, min(p, r), max(p, r), opp))
roles = sorted(set(roles))
ru = np.array([(R[p]**2 + R[r]**2 - R[o]**2) / (2 * R[p] * R[r]) for _, p, r, o in roles])
log("radii %d, unit-chord pairs %d, triangles %d, roles %d" % (n, int(chord.sum()), len(tris), len(roles)))
# --- variables ---
Tm = cp.Variable((n, n), symmetric=True); tau = cp.Variable(n); b0 = cp.Variable(); z = cp.Variable(n)
H = [cp.Variable((n, n), symmetric=True, nonneg=True) for _ in range(k + 1)]; V = [cp.Variable((n, n), symmetric=True, nonneg=True) for _ in range(k + 1)]
if os.environ.get("NOFXY"):
    F = [cp.Constant(np.zeros((n, n))) for _ in range(k + 1)]; X = [cp.Constant(np.zeros((n, n))) for _ in range(k + 1)]; Y = [cp.Constant(np.zeros((n, n))) for _ in range(k + 1)]
else:
    F = [cp.Variable((n, n), nonneg=True) for _ in range(k + 1)]; X = [cp.Variable((n, n), nonneg=True) for _ in range(k + 1)]; Y = [cp.Variable((n, n), nonneg=True) for _ in range(k + 1)]
LW = [l for l in range(1, LMAXW + 1)]
Wm = {l: cp.Variable((n + 1, n + 1), PSD=True) for l in LW}
rw = cp.Variable(len(roles)); sup = cp.Variable((len(tris), 3), nonneg=True)
Tabs = cp.Variable((n, n), symmetric=True); rabs = cp.Variable(len(roles))
th = cp.Variable(len(rows), nonneg=True); beta = cp.Variable(); kappa = cp.Variable(); g = cp.Variable()
import os
cons = ([kappa == 0] if os.environ.get('NOKAPPA') else []) + [tau <= -1e-4, Tabs >= Tm, Tabs >= -Tm, rabs >= rw, rabs >= -rw]
cons += [Tm[i, j] == 0 for i in range(n) for j in range(n) if not chord[i, j] and i <= j]
def Pl(l, x): return eval_legendre(l, x)
Pt = {}
def mode(l):
    P = np.where(chord, Pl(l, np.clip(ang, -1, 1)), 0.0)
    Gm = np.zeros((n * n, len(roles)))
    for ri, (ti, p, r, o) in enumerate(roles):
        v = Pl(l, ru[ri])
        if p == r: Gm[p * n + p, ri] += v
        else: Gm[p * n + r, ri] += v / 2; Gm[r * n + p, ri] += v / 2
    M = cp.multiply(Tm, P) + cp.reshape(Gm @ rw, (n, n), order="C") - cp.diag(tau)
    if l <= k:
        M = M + sum(MUT[a, l] * (H[a] - V[a] + (F[a] + F[a].T - X[a] - X[a].T - Y[a] - Y[a].T) / 2) for a in range(k + 1))
    return M
M0 = mode(0)
cons.append(cp.bmat([[cp.reshape(b0, (1, 1), order="C"), cp.reshape(z, (1, n), order="C")], [cp.reshape(z, (n, 1), order="C"), M0]]) >> 0)
for l in range(1, EXACT + 1):
    Ml = mode(l)
    if l in Wm: Ml = Ml + Wm[l][:n, :n]
    cons.append((Ml + Ml.T) / 2 >> 0)
# dominance for EXACT < l <= LCUT and tail
ls = np.arange(EXACT + 1, LCUT + 1)
for i in range(n):
    js = [j for j in range(n) if chord[i, j]]
    rr = [ri for ri, (ti, p, r, o) in enumerate(roles) if p == i or r == i]
    if not js and not rr: continue
    A = []; vs = []
    for j in js: A.append(np.abs(Pl(ls, ang[i, j]))); vs.append(Tabs[i, j])
    for ri in rr:
        p, r = roles[ri][1], roles[ri][2]; wfac = 1.0 if p == r else 0.5
        A.append(wfac * np.abs(Pl(ls, ru[ri]))); vs.append(rabs[ri])
    A = np.array(A).T   # (len(ls), nv)
    cons.append(A @ cp.hstack(vs) <= -tau[i] * np.ones(len(ls)))
    tcoef = [math.sqrt(11 / (7 * LCUT) / (1 - ang[i, j] ** 2)) for j in js] + \
            [(1.0 if roles[ri][1] == roles[ri][2] else 0.5) * math.sqrt(11 / (7 * LCUT) / (1 - ru[ri] ** 2)) for ri in rr]
    cons.append(np.array(tcoef) * 1.001 @ cp.hstack(vs) <= -tau[i])
# balance (C3)
for ti in range(len(tris)):
    idx = [ri for ri, rl in enumerate(roles) if rl[0] == ti]
    cons.append(cp.sum(rw[idx]) <= cp.sum(sup[ti]))
fund = [0] * n
for ti, (i, j, q) in enumerate(tris):
    for col, at in enumerate((i, j, q)): fund[at] = fund[at] + sup[ti, col]
# --- profile pieces ---
lin = [2 * z[i] + tau[i] - fund[i] + sum(cp.sum(-F[a][i, :] + X[a][i, :] + Y[a][i, :]) + cp.sum(Y[a][:, i]) for a in range(k + 1)) for i in range(n)]
beta_blk = b0 + sum(cp.sum(X[a] + Y[a]) for a in range(k + 1))
ext = R + [1.0]
def basis(ts):
    S = sinc(np.outer(ts, R))                                      # (nt, n)
    J = {l: spherical_jn(l, np.outer(ts, ext)) for l in range(0, LMAXW + 1)}   # (nt, n+1)
    return S, J
Lv = cp.Variable(n); Dv = [cp.Variable((n, n)) for _ in range(k + 1)]
cons += [Lv == cp.hstack(lin)] + [Dv[a] == H[a] - X[a] for a in range(k + 1)]
vecs = cp.hstack([Lv] + [cp.vec(Dv[a], order="C") for a in range(k + 1)] + [cp.vec(Wm[l], order="C") for l in LW])
def block_matrix(ts):
    S, J = basis(ts); parts = [S]
    JJ = {l: np.einsum("ti,tj->tij", J[l][:, :n], J[l][:, :n]).reshape(len(ts), -1) for l in range(k + 1)}
    for a in range(k + 1):
        parts.append(-sum((2 * l + 1) * MUT[a, l] * JJ[l] for l in range(k + 1)))
    for l in LW:
        parts.append(-(2 * l + 1) * np.einsum("ti,tj->tij", J[l], J[l]).reshape(len(ts), -1))
    return np.hstack(parts)
def block_profile(ts): return block_matrix(ts) @ vecs
def block_profile_num(ts):
    S, J = basis(ts); v = S @ np.array([float(x.value) for x in lin])
    for l in range(k + 1):
        for a in range(k + 1):
            Mx = H[a].value - X[a].value
            v = v - (2 * l + 1) * MUT[a, l] * np.einsum("ti,ij,tj->t", J[l][:, :n], Mx, J[l][:, :n])
    for l in LW:
        v = v - (2 * l + 1) * np.einsum("ti,ij,tj->t", J[l], Wm[l].value, J[l])
    return v
Phi_blk = sum(lin) - sum(MUT[a, 0] * cp.sum(H[a] - X[a]) for a in range(k + 1))
dense = tg
SNd = sinc(dense); COd = np.cos(dense)
def row_mat(ts): return np.array([rowprof(c, ts) for c in rows]).T
loc0 = (np.where((KW[1:-1] <= KW[:-2]) & (KW[1:-1] <= KW[2:]))[0] + 1) if not NOWIN else np.array([], dtype=int)
want = np.concatenate([np.arange(0.01, 40, float(os.environ.get('G1', '0.06'))), np.arange(40, 400, float(os.environ.get('G2', '0.4'))), np.arange(400, 3000, float(os.environ.get('G3', '2.0')))])
pts = np.unique(np.concatenate([loc0, np.searchsorted(dense, want).clip(0, len(dense) - 1)]))
lam = cp.Variable(); g_expr = -lam if NOWIN else g
linabs = cp.Variable(n); kapabs = cp.Variable(); thT1 = np.array([sum(abs(float(Fr(cc))) / math.sqrt(float(Fr(d))) for d, cc in c["fixed"].items()) for c in rows])
TEND = float(dense[-1]); KWT1 = float(Z["T1"]) if (not NOWIN and "T1" in Z.files) else 0.0
cons += [linabs >= Lv, linabs >= -Lv, kapabs >= kappa, kapabs >= -kappa]
cons += [(KWT1 + thT1 @ th + cp.sum(cp.multiply(linabs, 1 / np.array(R))) + cp.abs(beta)) / TEND <= -kapabs - g_expr - 1e-4]
if NOWIN:
    cons_extra = [lam + RPHI @ th + Phi_blk - beta - kappa == 1]
    obj = -(lam + RB @ th + beta_blk)
    cons += cons_extra
obj0 = dstar**2 * (K0W + RPHI @ th + Phi_blk - beta - kappa) + g * (dstar - dstar**2) + (G1 - RB @ th - beta_blk) * dstar - MU
cons += [b0 <= 50]
if not NOWIN: obj = obj0
def save():
    sol = dict(R=R, k=k, LW=LW, tris=tris, roles=roles, Tm=Tm.value, tau=tau.value, b0=b0.value, z=z.value,
               H=[x.value for x in H], V=[x.value for x in V], F=[x.value for x in F], X=[x.value for x in X], Y=[x.value for x in Y],
               W={l: Wm[l].value for l in LW}, rw=rw.value, sup=sup.value, th=th.value, beta=beta.value, kappa=kappa.value, g=g.value, Q=prob.value, dstar=dstar)
    pickle.dump(sol, open(out, "wb")); log("saved", out)
for it in range(30):
    ts = dense[pts]
    kc = [KW[pts] + row_mat(ts) @ th + block_profile(ts) - beta * SNd[pts] - kappa * COd[pts] >= g_expr]
    prob = cp.Problem(cp.Maximize(obj), cons + kc)
    prob.solve(solver=cp.CLARABEL)
    log("iter %d: status %s, Q(dstar) = %.4e, points %d  (%.0fs)" % (it, prob.status, prob.value, len(pts), time.time() - T0))
    log("   |lin| max %.3g, b0 %.3g, beta %.3g, kappa %.3g, g %.4g, th sum %.3g, Phi_blk %.4g, beta_blk %.4g" % (np.abs(Lv.value).max(), b0.value, beta.value, kappa.value, g_expr.value, th.value.sum(), Phi_blk.value, beta_blk.value))
    # check on the dense grid, in chunks
    vals = []
    for c0 in range(0, len(dense), 20000):
        ts = dense[c0:c0 + 20000]; vals.append(KW[c0:c0 + 20000] + row_mat(ts) @ th.value + block_profile_num(ts) - beta.value * SNd[c0:c0 + 20000] - kappa.value * COd[c0:c0 + 20000] - g_expr.value)
    vals = np.concatenate(vals); bad = np.where(vals < -1e-7)[0]
    log("   dense min %.3e, violations %d" % (vals.min(), len(bad))); save()
    if not len(bad): break
    loc = bad[(vals[bad] <= np.roll(vals, 1)[bad]) & (vals[bad] <= np.roll(vals, -1)[bad])]
    pts = np.unique(np.concatenate([pts, loc[np.argsort(vals[loc])[:500]], bad[np.argsort(vals[bad])[:100]]]))
