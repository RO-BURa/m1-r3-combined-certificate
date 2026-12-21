"""build_exact.py -- the constraint system of the single-anchored relaxation, in exact rational arithmetic.
Shared by the search (float, cvxpy) and the verifier (exact).  Written with AI Assistant.

Normalisation: delta = density, mu = nu/delta (t > 0), phi(d) = F(d)/delta.  Variables (all finite):
  ('dl',)            delta
  ('phiR', i)        phi(r_i)
  ('M', l, i, j)     i <= j, l = 0..L: Legendre moments of the conditional triple density m_ij(c) = sum (2l+1) M_l P_l(c)
  ('s', b, i)        tail mass of band b on the diagonal of radius i: sum_{l in band b} (2l+1) M_l[ii]
  ('e', k, b)        tail part (band b) of the k-th point evaluation of m
A constraint is (kind, terms, mu, const): kind 'eq' (value = 0), 'le' (value <= 0) or 'psd' (matrix >= 0);
value = const + sum terms[v] x_v + integral(sum mu[basis] f_basis(t)) dmu(t).  For 'psd', terms/mu/const are dicts of
matrix entries (a, b) -> (terms, mu, const).  mu bases: ('one',), ('cos',), ('sinc', q) = sinc(t sqrt q),
('jj', l, a, b) = j_l(a t) j_l(b t) with a <= b."""
from fractions import Fraction as Fr
import math, json, os
import anchored_rows as AR
from flint import arb, ctx
ctx.prec = max(ctx.prec, 200)
def A(x):
    if isinstance(x, arb): return x
    x = Fr(x); return arb(x.numerator) / arb(x.denominator)
def isarb(x): return isinstance(x, arb)

def legendre_all(L, x):
    P = [Fr(1), x]
    for l in range(1, L):
        P.append(((2 * l + 1) * x * P[l] - l * P[l - 1]) / (l + 1))
    return P[:L + 1]

_ALLB = [(25, 32), (33, 48), (49, 64), (65, 96), (97, 128), (129, 256), (257, 512), (513, 1024), (1025, None)]
BANDS = list(_ALLB)
def set_L(L):
    global BANDS
    BANDS[:] = [b for b in _ALLB if b[0] > L]
    assert BANDS[0][0] == L + 1, "L must be one of 24, 32, 48, 64"


def rho_float(c):
    c = float(c); p0, p1 = 1.0, c; out_ = [0.0] * len(BANDS)
    for l in range(1, 1024):
        p0, p1 = p1, ((2 * l + 1) * c * p1 - l * p0) / (l + 1)
        for b, (lo, hi) in enumerate(BANDS):
            if lo <= l + 1 and (hi is None or l + 1 <= hi): out_[b] = max(out_[b], abs(p1))
    out_[-1] = max(out_[-1], math.sqrt(11 / (7 * 1024) / max(1 - c * c, 1e-15)))
    return [Fr(v * (1 + 1e-6) + 1e-12).limit_denominator(10 ** 12) + Fr(1, 10 ** 12) for v in out_]

def addto(d, k, v):
    if isinstance(v, arb):
        o = d.get(k, 0); d[k] = (o if isinstance(o, arb) else A(o)) + v; return
    if v:
        o = d.get(k, 0)
        d[k] = (o + A(v)) if isinstance(o, arb) else o + v

class System:
    def __init__(self, R, K=14, L=24, rows=None, dgrid=Fr(1, 250), dmax=Fr(5, 2), rho_bands=None):
        set_L(L); self.R = [Fr(r) for r in R]; self.n = len(self.R); self.K = K; self.L = L
        self.cons = []; self.npoint = 0; self.points = []   # (i, j, c)
        self.rho = rho_bands     # function (c) -> list of rational upper bounds per band (search: float ok)
        self.rows = rows or []; self.dgrid = dgrid; self.dmax = dmax; self.irr = []
    def M(self, l, i, j): return ('M', l, min(i, j), max(i, j))
    def phi(self, d2, sgn=1):
        """phi at distance sqrt(d2) (d2 > 0): delta + mu[sinc]"""
        return {('dl',): sgn}, {('sinc', Fr(d2)): sgn}
    def point(self, i, j, c):
        """terms of m_ij(c) = sum_{l<=L} (2l+1) M_l P_l(c) + tail; returns terms dict"""
        t = {}
        if not isarb(c): c = Fr(c)
        if (not isarb(c)) and c == 1 and i == j:
            for l in range(self.L + 1): addto(t, self.M(l, i, i), 2 * l + 1)
            for b in range(len(BANDS)): addto(t, ('s', b, i), 1)
            return t
        P = legendre_all(self.L, c) if not isarb(c) else [c.legendre_p(l) for l in range(self.L + 1)]
        for l in range(self.L + 1): addto(t, self.M(l, i, j), (2 * l + 1) * P[l])
        k = self.npoint; self.npoint += 1; self.points.append((i, j, c))
        rb = self.rho(c if not isarb(c) else Fr(float(c.mid())))
        for b in range(len(BANDS)):
            addto(t, ('e', k, b), 1)
            for sg in (1, -1):   # sg*e - rho/2 (s_bi + s_bj) <= 0
                tt = {('e', k, b): sg}; addto(tt, ('s', b, i), -rb[b] / 2); addto(tt, ('s', b, j), -rb[b] / 2)
                self.cons.append(('le', tt, {}, Fr(0), ('err', k, b, sg)))
        return t
    def build(self):
        R, n, K, L = self.R, self.n, self.K, self.L; C = self.cons
        for i in range(n):
            C.append(('eq', {('phiR', i): 1, ('dl',): -1}, {('sinc', R[i] ** 2): -1}, Fr(0), ('phiR', i)))
        C.append(('eq', {('dl',): 1}, {('one',): 1}, Fr(-1), ('mass',)))
        C.append(('eq', {('dl',): 1}, {('sinc', Fr(1)): 1}, Fr(0), ('F1',)))
        C.append(('eq', {}, {('cos',): 1, ('sinc', Fr(1)): -1}, Fr(0), ('kappa',)))
        k = 1
        while self.dgrid * k <= self.dmax:
            d2 = (self.dgrid * k) ** 2
            C.append(('le', {('dl',): -1}, {('sinc', d2): -1}, Fr(0), ('phi>=0', k)))
            C.append(('le', {('dl',): 1}, {('sinc', d2): 1}, Fr(-1), ('phi<=1', k)))
            k += 1
        for ri, (B, fixed) in enumerate(self.rows):   # sum c_d phi(sqrt d) <= B
            t = {}; mu = {}
            for d2, c in fixed.items(): addto(t, ('dl',), c); addto(mu, ('sinc', d2), c)
            C.append(('le', t, mu, -B, ('row', ri)))
        for i in range(n):
            t = self.point(i, i, Fr(1)); addto(t, ('phiR', i), -1); C.append(('eq', t, {}, Fr(0), ('diag', i)))
        for i in range(n):
            for j in range(i, n):
                c = (R[i] ** 2 + R[j] ** 2 - 1) / (2 * R[i] * R[j])
                if -1 < c < 1: C.append(('eq', self.point(i, j, c), {}, Fr(0), ('chord', i, j)))
        ang = lambda p, q, o: (p * p + q * q - o * o) / (2 * p * q)
        for i in range(n):
            for j in range(i, n):
                for kk in range(j, n):
                    a, b, cc = R[i], R[j], R[kk]
                    if a + b <= cc or a + cc <= b or b + cc <= a: continue
                    e1 = self.point(i, j, ang(a, b, cc)); e2 = self.point(i, kk, ang(a, cc, b)); e3 = self.point(j, kk, ang(b, cc, a))
                    for e in (e2, e3):
                        t = dict(e1)
                        for v, c in e.items(): addto(t, v, -c)
                        C.append(('eq', t, {}, Fr(0), ('reroot', i, j, kk)))
        mu = [AR.bern(K, a) for a in range(K + 1)]
        for i in range(n):
            for j in range(i, n):
                for a in range(K + 1):
                    bw = {}
                    for l in range(K + 1): addto(bw, self.M(l, i, j), (2 * l + 1) * mu[a][l])
                    jj = {}
                    for l in range(K + 1): addto(jj, ('jj', l, min(R[i], R[j]), max(R[i], R[j])), (2 * l + 1) * mu[a][l])
                    t = dict(bw); addto(t, ('dl',), -1); C.append(('le', t, {k_: -v for k_, v in jj.items()}, Fr(0), ('U', i, j, a)))
                    C.append(('le', {k_: -v for k_, v in bw.items()}, {}, Fr(0), ('Lo', i, j, a)))
                    t = dict(bw); addto(t, ('phiR', i), -1); C.append(('le', t, {}, Fr(0), ('Si', i, j, a)))
                    t = dict(bw); addto(t, ('phiR', j), -1); C.append(('le', t, {}, Fr(0), ('Sj', i, j, a)))
                    t = {k_: -v for k_, v in bw.items()}; addto(t, ('phiR', i), 1); addto(t, ('phiR', j), 1)
                    C.append(('le', t, {}, Fr(-1), ('V', i, j, a)))
        for b in range(len(BANDS)):
            for i in range(n): C.append(('le', {('s', b, i): -1}, {}, Fr(0), ('s>=0', b, i)))
        # PSD modes
        for l in range(L + 1):
            ent = {}
            off = 1 if l == 0 else 0
            for i in range(n):
                for j in range(n): ent[(i + off, j + off)] = ({self.M(l, i, j): 1}, {}, Fr(0))
            if l == 0:
                ent[(0, 0)] = ({}, {}, Fr(1))
                for i in range(n): ent[(0, i + 1)] = ent[(i + 1, 0)] = ({('phiR', i): 1}, {}, Fr(0))
            C.append(('psd', ent, n + off, None, ('mode', l)))
            if l >= 1:
                ext = R + [Fr(1)]; ent = {}
                for a in range(n + 1):
                    for b in range(n + 1):
                        t = {self.M(l, a, b): -1} if (a < n and b < n) else {}
                        ent[(a, b)] = (t, {('jj', l, min(ext[a], ext[b]), max(ext[a], ext[b])): 1}, Fr(0))
                C.append(('psd', ent, n + 1, None, ('bridge', l)))
        return C

    def phiA(self, d2):
        """phi at distance sqrt(d2), d2 an arb: terms, mu with key ('sincA', k) registered in self.irr"""
        key = ('sincA', len(self.irr)); self.irr.append(d2)
        return {('dl',): Fr(1)}, {key: Fr(1)}
    def sphere(self, p0, K, DLO):
        """discrete Bachoc-Vallentin type block: anchor a, occupied p on S(a, rho), points X_{u,k} on S(a, rho) at
        distance s_u = R[j_u] from p, k = 0..K-1 equally spaced around the axis ap."""
        R = self.R; rho = R[p0]; C = self.cons
        circ = []
        for j in range(self.n):
            h = (2 * rho * rho - R[j] ** 2) / (2 * rho); s2 = rho * rho - h * h
            if s2 > Fr(1, 10000): circ.append((j, h, s2))
        N = len(circ); H = K // 2
        cosA = [(2 * arb.pi() * D / K).cos() for D in range(H + 1)]
        sig = [A(c[2]).sqrt() for c in circ]
        def q(u, v, D): return ('q', p0, min(u, v), max(u, v), D)
        Tc = [self.point(p0, p0, circ[u][1] / rho) for u in range(N)]
        for u in range(N):
            t = {q(u, u, 0): Fr(1)}
            for v_, c_ in Tc[u].items(): addto(t, v_, -c_)
            C.append(('eq', t, {}, Fr(0), ('sphdiag', p0, u)))
        geo = {}; Wa = {}; Wb = {}; PHI = {}
        for u in range(N):
            for v in range(u, N):
                for D in range(H + 1):
                    if u == v and D == 0: continue
                    ju, hu, _ = circ[u]; jv, hv, _ = circ[v]
                    ss = sig[u] * sig[v] * cosA[D]
                    ca = (ss + A(hu * hv)) / A(rho * rho); cb = (ss + A((hu - rho) * (hv - rho))) / A(R[ju] * R[jv])
                    d2 = A(circ[u][2] + circ[v][2] + (hu - hv) ** 2) - 2 * ss
                    Wa[(u, v, D)] = self.point(p0, p0, ca); Wb[(u, v, D)] = self.point(ju, jv, cb); PHI[(u, v, D)] = self.phiA(d2)
        for u in range(N):
            Wa[(u, u, 0)] = self.point(p0, p0, Fr(1)); Wb[(u, u, 0)] = self.point(circ[u][0], circ[u][0], Fr(1)); PHI[(u, u, 0)] = ({}, {('one1',): Fr(1)})
        # Boolean atoms
        from itertools import combinations
        for (u, v, D), wa in Wa.items():
            if u == v and D == 0: continue
            ju = circ[u][0]; jv = circ[v][0]
            P = {}
            for x in "ABpq": P[frozenset(x)] = ({}, {}, Fr(1))
            P[frozenset("AB")] = ({('phiR', p0): Fr(1)}, {}, Fr(0)); P[frozenset("Ap")] = ({('phiR', p0): Fr(1)}, {}, Fr(0))
            P[frozenset("Bp")] = ({('phiR', ju): Fr(1)}, {}, Fr(0)); P[frozenset("Aq")] = ({('phiR', p0): Fr(1)}, {}, Fr(0))
            P[frozenset("Bq")] = ({('phiR', jv): Fr(1)}, {}, Fr(0)); P[frozenset("pq")] = (PHI[(u, v, D)][0], PHI[(u, v, D)][1], Fr(0))
            P[frozenset("ABp")] = (Tc[u], {}, Fr(0)); P[frozenset("ABq")] = (Tc[v], {}, Fr(0))
            P[frozenset("Apq")] = (wa, {}, Fr(0)); P[frozenset("Bpq")] = (Wb[(u, v, D)], {}, Fr(0))
            P[frozenset("ABpq")] = ({q(u, v, D): Fr(1)}, {}, Fr(0)); P[frozenset()] = ({}, {}, 1 / Fr(DLO))
            full = "ABpq"
            for r_ in range(5):
                for U in combinations(full, r_):
                    U = frozenset(U); t = {}; mu = {}; cst = Fr(0)
                    for r2 in range(len(U), 5):
                        for Vv in combinations(full, r2):
                            Vv = frozenset(Vv)
                            if not U <= Vv: continue
                            sg = (-1) ** (len(Vv) - len(U)); tt, mm, cc = P[Vv]
                            for k_, c_ in tt.items(): addto(t, k_, -sg * c_)
                            for k_, c_ in mm.items(): addto(mu, k_, -sg * c_)
                            cst -= sg * cc
                    C.append(('le', t, mu, cst, ('sphbool', p0, u, v, D, tuple(sorted(U)))))
        # PSD families (entries for u <= v; the matrices are symmetric)
        def lin(*parts):
            t = {}; mu = {}; cst = Fr(0)
            for sg, (tt, mm, cc) in parts:
                for k_, c_ in tt.items(): addto(t, k_, sg * c_)
                for k_, c_ in mm.items(): addto(mu, k_, sg * c_)
                cst += sg * cc
            return (t, mu, cst)
        Z = lambda d: (d, {}, Fr(0))
        fams = []
        ent = {k: Z({q(*k): Fr(1)}) for k in Wa}
        fams.append(('Q', ent, (({('phiR', p0): Fr(1)}, {}, Fr(0))), [(Tc[u], {}, Fr(0)) for u in range(N)]))
        ent = {k: lin((1, Z(Wa[k])), (-1, Z({q(*k): Fr(1)}))) for k in Wa}
        fams.append(('Wa', ent, ({('phiR', p0): Fr(-1)}, {}, Fr(1)), [lin((1, Z({('phiR', p0): Fr(1)})), (-1, Z(Tc[u]))) for u in range(N)]))
        ent = {k: lin((1, Z(Wb[k])), (-1, Z({q(*k): Fr(1)}))) for k in Wa}
        fams.append(('Wb', ent, ({('phiR', p0): Fr(-1)}, {}, Fr(1)), [lin((1, Z({('phiR', circ[u][0]): Fr(1)})), (-1, Z(Tc[u]))) for u in range(N)]))
        ent = {}
        for k in Wa:
            ph = PHI[k] if k[0] != k[1] or k[2] != 0 else ({}, {}, Fr(1))
            if len(ph) == 2: ph = (ph[0], ph[1], Fr(0))
            ent[k] = lin((1, ph), (-1, Z(Wa[k])), (-1, Z(Wb[k])), (1, Z({q(*k): Fr(1)})))
        fams.append(('U', ent, ({('phiR', p0): Fr(1)}, {}, 1 / Fr(DLO) - 2),
                     [lin((1, ({}, {}, Fr(1))), (-1, Z({('phiR', p0): Fr(1)})), (-1, Z({('phiR', circ[u][0]): Fr(1)})), (1, Z(Tc[u]))) for u in range(N)]))
        for name, ent, corner, border in fams:
            C.append(('sph', ent, (N, K), (corner, border), ('sphpsd', p0, name)))
        return N

def wong_rows(path):
    doc = AR.load(path); out = []
    for row in doc["rows"]:
        b, fixed, masks, _ = AR.finite_rows([row])
        out.append((b, fixed))
    return out
