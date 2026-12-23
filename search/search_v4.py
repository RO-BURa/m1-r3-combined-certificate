#!/usr/bin/env python3
"""search_v4.py -- floating-point search: solve the (discretised) primal of build_exact.System and save multipliers.
usage: search_v4.py OUT.pkl radii...    env: K, L, TMAX.  Written with AI Assistant."""
import sys, os, math, time, pickle, json, numpy as np, scipy.sparse as sp, cvxpy as cp
from fractions import Fraction as Fr
from scipy.special import spherical_jn
from flint import arb
def fl(x): return float(x.mid()) if isinstance(x, arb) else float(x)
import build_exact as BE
log = lambda *a: print(*a, flush=True); T0 = time.time(); E = lambda k, d: os.environ.get(k, d)
out = sys.argv[1]; R = sys.argv[2:]
K = int(E("K", "14")); L = int(E("L", "24")); TMAX = float(E("TMAX", "120"))
tg = np.concatenate([np.arange(float(E("TSTEP", "0.04")), 40, float(E("TSTEP", "0.04"))), np.arange(40, TMAX, 1.0), np.geomspace(TMAX, float(E("TFAR", "20000")), int(E("NFAR", "600")))])
if E("EXTRA", ""): tg = np.concatenate([tg, np.load(E("EXTRA", ""))])
tg = np.unique(tg); nt = len(tg)
rows = BE.wong_rows(os.path.join(os.path.dirname(os.path.abspath(__file__)), "sharp.json"))
S = BE.System(R, K=K, L=L, rows=rows, rho_bands=BE.rho_float, sos=int(E('SOS', '0')), sosall=E('SOSALL', '0') == '1', sostypes=E('SOSTYPES', '') or None, jbridge=E('JBRIDGE', '0') == '1', soslo=int(E('SOSLO', '0')), lb=int(E('LB', '0')), sossel=json.load(open(E('SOSSEL', ''))) if E('SOSSEL', '') else None)
C = S.build()
for spec in [x for x in E('SPH', '').split(',') if x]:
    p0_, K_ = map(int, spec.split(':')); S.sphere(p0_, K_, Fr(E('DLO', '3/25')))
if E("GCUTS", ""):
    for k_, cut in enumerate(json.load(open(E("GCUTS", "")))):
        mu_ = {}; cdl = 0.0
        for d, cf in cut["terms"]:
            key = ('sinc', Fr(d * d)); mu_[key] = mu_.get(key, 0) + Fr(cf); cdl += cf
        C.append(('le', {('dl',): Fr(cdl)}, mu_, Fr(cut["c0"]), ('gcut', k_)))
log("constraints %d, point evaluations %d (%.0fs)" % (len(C), S.npoint, time.time() - T0))
# variable index
vid = {}
def V(v):
    if v not in vid: vid[v] = len(vid)
    return vid[v]
for c in C:
    if c[0] == 'sph':
        for (t, mu, k0) in c[1].values():
            for v in t: V(v)
        for (t, mu, k0) in [c[3][0]] + list(c[3][1]):
            for v in t: V(v)
        continue
    if c[0] == 'psd':
        for (t, mu, k0) in c[1].values():
            for v in t: V(v)
    else:
        for v in c[1]: V(v)
NV = len(vid); o_mu = NV; o_inf = NV + nt; NX = NV + nt + 1
log("finite variables %d" % NV)
bcache = {}
def basis(b):
    if b in bcache: return bcache[b]
    if b[0] == 'one': v = np.ones(nt); vinf = 1.0
    elif b[0] == 'cos': v = np.cos(tg); vinf = 0.0
    elif b[0] == 'sinc': v = np.sinc(tg * math.sqrt(float(b[1])) / np.pi); vinf = 0.0
    elif b[0] == 'sincA': v = np.sinc(tg * math.sqrt(fl(S.irr[b[1]])) / np.pi); vinf = 0.0
    else:
        l, a, bb = b[1], float(b[2]), float(b[3]); v = spherical_jn(l, tg * a) * spherical_jn(l, tg * bb); vinf = 0.0
    bcache[b] = (v, vinf); return bcache[b]
def row_of(t, mu):
    cols = [vid[v] for v in t]; vals = [fl(x) for x in t.values()]
    dense = np.zeros(nt); inf = 0.0
    for b, cf in mu.items():
        v, vi = basis(b); dense += fl(cf) * v; inf += fl(cf) * vi
    return cols, vals, dense, inf
EQr, EQc, EQv, EQb, EQidx = [], [], [], [], []
LEr, LEc, LEv, LEb, LEidx = [], [], [], [], []
def put(Rr, Rc, Rv, k, cols, vals, dense, inf):
    Rr += [k] * len(cols); Rc += cols; Rv += vals
    nz = np.nonzero(dense)[0]; Rr += [k] * len(nz); Rc += list(o_mu + nz); Rv += list(dense[nz])
    if inf: Rr.append(k); Rc.append(o_inf); Rv.append(inf)
psd = []
for ci, c in enumerate(C):
    kind = c[0]
    if kind == 'psd' or kind == 'sph': psd.append(ci); continue
    cols, vals, dense, inf = row_of(c[1], c[2])
    if c[4] == ('kappa',):   # relaxed with escaping mass: |mu[cos - sinc]| <= mu_inf
        for sg in (1, -1):
            k = len(LEb); put(LEr, LEc, LEv, k, cols, [sg * x for x in vals], sg * dense, -float(E("THETA", "1.1"))); LEb.append(0.0); LEidx.append((ci, sg))
        continue
    if kind == 'eq':
        k = len(EQb); put(EQr, EQc, EQv, k, cols, vals, dense, inf); EQb.append(-fl(c[3])); EQidx.append(ci)
    else:
        k = len(LEb); put(LEr, LEc, LEv, k, cols, vals, dense, inf); LEb.append(-fl(c[3])); LEidx.append((ci, 1))
Aeq = sp.csr_matrix((EQv, (EQr, EQc)), shape=(len(EQb), NX)); beq = np.array(EQb)
Ale = sp.csr_matrix((LEv, (LEr, LEc)), shape=(len(LEb), NX)); ble = np.array(LEb)
import scipy.linalg as sl
_isJ = np.array([C[ci][4][0] == 'J' for ci in EQidx], bool)   # J rows each own a fresh variable: independent
_oth = np.nonzero(~_isJ)[0]
_R, _piv = sl.qr(Aeq[_oth].toarray().T, pivoting=True, mode="r"); _d = np.abs(np.diag(_R)); _rk = int((_d > 1e-9 * _d[0]).sum())

keep = np.sort(np.concatenate([_oth[_piv[:_rk]], np.nonzero(_isJ)[0]])); log("eq rows %d, independent %d" % (Aeq.shape[0], len(keep)))
DIRECT = E('DIRECT', '0') == '1'; DSIGN = float(E('DSIGN', '1')); blocks = []
x = cp.Variable(NX)
if not DIRECT:
    ceq = Aeq[keep] @ x == beq[keep]; cle = Ale @ x <= ble; cmu = x[o_mu:o_mu + nt + 1] >= 0
    cons = [ceq, cle, cmu]
else: cons = []
cpsd = []
EPS = float(E("EPS", "1e-7"))
def WQmat(K):
    H = K // 2; mult = [1.0 if (D == 0 or 2 * D == K) else 2.0 for D in range(H + 1)]
    return np.array([[mult[D] * math.cos(2 * math.pi * m_ * D / K) / K for D in range(H + 1)] for m_ in range(H + 1)])
for ci in psd:
    if C[ci][0] == 'sph':
        ent, (N, Kc) = C[ci][1], C[ci][2]; corner, border = C[ci][3]; WQ = WQmat(Kc); H = Kc // 2
        cons_m = []
        for m_ in range(H + 1):
            off = 1 if m_ == 0 else 0; mm = N + off; r_, c_, v_ = [], [], []; c0 = np.zeros(mm * mm)
            for (u, v, D), (t, mu, k0) in ent.items():
                w = WQ[m_, D]
                if w == 0: continue
                cols, vals, dense, inf = row_of(t, mu)
                for (a, b) in ({(u, v), (v, u)}):
                    put(r_, c_, v_, (a + off) * mm + b + off, cols, [w * x for x in vals], w * dense, w * inf); c0[(a + off) * mm + b + off] += w * fl(k0)
            if m_ == 0:
                cols, vals, dense, inf = row_of(corner[0], corner[1]); put(r_, c_, v_, 0, cols, vals, dense, inf); c0[0] += fl(corner[2])
                for u in range(N):
                    t, mu, k0 = border[u]; cols, vals, dense, inf = row_of(t, mu)
                    for idx in (u + 1, (u + 1) * mm):
                        put(r_, c_, v_, idx, cols, vals, dense, inf); c0[idx] += fl(k0)
            G = sp.csr_matrix((v_, (r_, c_)), shape=(mm * mm, NX))
            Mx = cp.reshape(G @ x + c0, (mm, mm), order="C")
            con = (Mx + Mx.T) / 2 + EPS * np.eye(mm) >> 0; cons.append(con); cons_m.append(con)
        cpsd.append((ci, cons_m)); continue
    ent, m = C[ci][1], C[ci][2]
    r_, c_, v_ = [], [], []; c0 = np.zeros(m * m)
    for (a, b), (t, mu, k0) in ent.items():
        cols, vals, dense, inf = row_of(t, mu)
        put(r_, c_, v_, a * m + b, cols, vals, dense, inf); c0[a * m + b] += float(k0)
    G = sp.csr_matrix((v_, (r_, c_)), shape=(m * m, NX))
    if DIRECT: blocks.append((ci, G, c0, m)); continue
    Mx = cp.reshape(G @ x + c0, (m, m), order="C")
    con = (Mx + Mx.T) / 2 + EPS * np.eye(m) >> 0; cons.append(con); cpsd.append((ci, con))
if DIRECT:
    import clarabel
    def svec_op(m):
        r_, c_, v_ = [], [], []; k = 0
        for j in range(m):
            for i in range(j + 1):
                if i == j: r_.append(k); c_.append(i * m + i); v_.append(1.0)
                else:
                    w = math.sqrt(2) / 2; r_ += [k, k]; c_ += [i * m + j, j * m + i]; v_ += [w, w]
                k += 1
        return sp.csr_matrix((v_, (r_, c_)), shape=(k, m * m))
    Ae = Aeq[keep]; be = beq[keep]
    Imu = sp.csr_matrix((-np.ones(nt + 1), (np.arange(nt + 1), o_mu + np.arange(nt + 1))), shape=(nt + 1, NX))
    As = [Ae, Ale, Imu]; bs = [be, ble, np.zeros(nt + 1)]
    Ae_n = Ae.shape[0]; nonneg_n = Ale.shape[0] + nt + 1
    cones = [clarabel.ZeroConeT(Ae.shape[0]), clarabel.NonnegativeConeT(Ale.shape[0] + nt + 1)]
    svc = {}
    for ci, G, c0, m in blocks:
        if m not in svc: svc[m] = svec_op(m)
        Sv = svc[m]; As.append(-(Sv @ G)); bs.append(Sv @ (c0 + EPS * np.eye(m).ravel())); cones.append(clarabel.PSDTriangleConeT(m))
    A = sp.vstack(As).tocsc(); bvec = np.concatenate(bs); del As
    import gc
    del EQr[:], EQc[:], EQv[:], LEr[:], LEc[:], LEv[:]
    blocks = [(ci_, None, None, m_) for ci_, G_, c0_, m_ in blocks]
    for _nm in ('ceq', 'cle', 'cmu', 'cons', 'Ae', 'Imu'):
        globals().pop(_nm, None)
    bcache.clear(); gc.collect()
    q = np.zeros(NX); q[vid[('dl',)]] = -1.0
    st = clarabel.DefaultSettings(); st.verbose = E("VERB", "0") == "1"
    for k_, v_ in json.loads(E("SOPT", '{"static_regularization_constant": 1e-6}')).items(): setattr(st, k_, v_)
    log("built direct: A %s, nnz %d (%.0fs)" % (A.shape, A.nnz, time.time() - T0))
    PHASE = E("PHASE", "")
    if PHASE == "build":
        ctypes = [('z', Ae_n), ('n', nonneg_n)] + [('p', m_) for ci_, G_, c0_, m_ in blocks]
        sp.save_npz(out + ".A.npz", A); np.savez(out + ".prob.npz", b=bvec, q=q, ctypes=np.array([(0 if t == 'z' else 1 if t == 'n' else 2, d) for t, d in ctypes]),
                                                  sopt=json.dumps({k_: getattr(st, k_) for k_ in ('static_regularization_constant',)}))
        log("saved problem for the separate solver (%.0fs)" % (time.time() - T0)); sys.exit(0)
    if PHASE == "post":
        zz_ = np.load(out + ".sol.npz"); xv = zz_["x"]; zv = zz_["z"]; status_ = str(zz_["status"])
    else:
        sol = clarabel.DefaultSolver(sp.csc_matrix((NX, NX)), q, A, bvec, cones, st).solve(); del A
        xv = np.array(sol.x); zv = np.array(sol.z); status_ = str(sol.status)
    log("status %s, delta = %.6f (%.0fs)" % (status_, xv[vid[('dl',)]], time.time() - T0))
    np.savez(out + ".primal.npz", tg=tg, mu=xv[o_mu:o_mu + nt], minf=xv[o_inf], dl=xv[vid[("dl",)]])
    ne = int(len(keep)); nl = Ale.shape[0]
    yeq = np.zeros(len(EQb)); yeq[keep] = DSIGN * zv[:ne]
    class _D: pass
    cle = _D(); cle.dual_value = zv[ne:ne + nl]
    off = ne + nl + nt + 1; cpsd = []
    for ci, G, c0, m in blocks:
        k = m * (m + 1) // 2; zz = zv[off:off + k]; off += k; Z = np.zeros((m, m)); t = 0
        for j in range(m):
            for i in range(j + 1):
                if i == j: Z[i, i] = zz[t]
                else: Z[i, j] = Z[j, i] = zz[t] / math.sqrt(2)
                t += 1
        cd = _D(); cd.dual_value = Z; cpsd.append((ci, cd))
    x = _D(); x.value = xv
else:
    prob = cp.Problem(cp.Maximize(x[vid[('dl',)]]), cons)
    log("built (%.0fs)" % (time.time() - T0))
    prob.solve(solver="CLARABEL", **json.loads(E("SOPT", '{"static_regularization_constant": 1e-6}')))
    log("status %s, delta = %.6f (%.0fs)" % (prob.status, x.value[vid[('dl',)]], time.time() - T0))
    np.savez(out + ".primal.npz", tg=tg, mu=x.value[o_mu:o_mu + nt], minf=x.value[o_inf], dl=x.value[vid[("dl",)]])
    yeq = np.zeros(len(EQb)); yeq[keep] = ceq.dual_value
mult = dict(R=R, K=K, L=L, SOS=int(E('SOS', '0')), SOSALL=E('SOSALL', '0'), SOSTYPES=E('SOSTYPES', ''), JBRIDGE=E('JBRIDGE', '0'), SOSLO=int(E('SOSLO', '0')), LB=int(E('LB', '0')), SOSSEL=json.load(open(E('SOSSEL', ''))) if E('SOSSEL', '') else None, SPH=E('SPH', ''), DLO=E('DLO', '3/25'), eq=[(EQidx[k], float(yeq[k])) for k in range(len(EQb)) if yeq[k] != 0],
            le=[(LEidx[k][0], LEidx[k][1], float(v)) for k, v in enumerate(cle.dual_value) if v > 0],
            psd=[(ci, [np.array(c_.dual_value) for c_ in con] if isinstance(con, list) else np.array(con.dual_value)) for ci, con in cpsd], delta=float(x.value[vid[('dl',)]]),
            points=[(i, j, str(c)) for i, j, c in S.points], rho=None)
# dense float check of g(t) >= 0 on [0, TFAR]
gco = {}
def accg(mu, w):
    for b, cf in mu.items(): gco[b] = gco.get(b, 0.0) + w * fl(cf)
for ci, y in mult["eq"]: accg(C[ci][2], y)
for ci, sg, y in mult["le"]: accg(C[ci][2], sg * y if C[ci][4] == ('kappa',) else y)
for ci, Z in mult["psd"]:
    if C[ci][0] == 'sph':
        ent, (N, Kc) = C[ci][1], C[ci][2]; corner, border = C[ci][3]; WQ = WQmat(Kc)
        for (u, v, D), (t, mu, k0) in ent.items():
            w = sum(WQ[m_, D] * (Z[m_][u + (1 if m_ == 0 else 0), v + (1 if m_ == 0 else 0)] + (Z[m_][v + (1 if m_ == 0 else 0), u + (1 if m_ == 0 else 0)] if u != v else 0)) for m_ in range(len(Z)))
            accg(mu, -w)
        accg(corner[1], -Z[0][0, 0])
        for u in range(N): accg(border[u][1], -(Z[0][0, u + 1] + Z[0][u + 1, 0]))
        continue
    for (a, b), (t, mu, k0) in C[ci][1].items(): accg(mu, -Z[a, b])
dense = np.concatenate([np.arange(0.002, 200, 0.002), np.arange(200, float(E("TFAR", "20000")), 0.05)])
viol = []
for c0 in range(0, len(dense), 200000):
    ts = dense[c0:c0 + 200000]; gv = np.zeros(len(ts))
    for b, cf in gco.items():
        if b[0] == 'one': gv += cf
        elif b[0] == 'cos': gv += cf * np.cos(ts)
        elif b[0] == 'sinc': gv += cf * np.sinc(ts * math.sqrt(float(b[1])) / np.pi)
        elif b[0] == 'sincA': gv += cf * np.sinc(ts * math.sqrt(fl(S.irr[b[1]])) / np.pi)
        else: gv += cf * spherical_jn(b[1], ts * float(b[2])) * spherical_jn(b[1], ts * float(b[3]))
    bad = np.where(gv < -1e-9)[0]
    if len(bad):
        loc = bad[(gv[bad] <= np.roll(gv, 1)[bad]) & (gv[bad] <= np.roll(gv, -1)[bad])]
        viol += [(gv[k], ts[k]) for k in loc]
viol.sort(); mult["viol"] = viol
log("dense check: %d local violations, worst %s" % (len(viol), viol[:3]))
pickle.dump(mult, open(out, "wb")); log("saved", out)
if viol: np.save(out + ".extra.npy", np.array(sorted(set([t + dd for _, t in viol for dd in (-0.08, -0.03, 0.0, 0.03, 0.08)] + (list(np.load(E("EXTRA", ""))) if E("EXTRA", "") else [])))))
