#!/usr/bin/env python3
"""
verify_combined.py -- rigorous check of an upper bound for m_1(R^3) that combines two independent families of inequalities:

  (W) lattice windows with congruence classes, hypermetric cuts, F(1) = 0 and F'(1) = 0
      (the author's earlier repository github.com/RO-BURa/m1-r3-below-one-seventh, certificate cert_m3_twoscale.json);
  (A) finite Boolean rows and an anchored-shell block (K. T. Wong, arXiv:2612.19123, certificate certs/sharp.json).

Usage:   verify_combined.py combined.json          (the two certificates named in combined.json must sit next to it)

Common setting.  Let S be a measurable, unit-avoiding, L Z^3-periodic set of density delta > 0, f = 1_S on the torus,
and for every dual vector m let nu_m = |f^(m)|^2 >= 0 (Parseval: sum_m nu_m = delta, nu_0 = delta^2).  Put t_m = 2 pi |m| / L.
Both certificates are statements about the same numbers nu_m (periodic sets suffice for m_1, see Lemma 2.1 of Wong and the
note in m1-r3-below-one-seventh):

  (W) gives, after steps (1)-(3) of verify_m3.py (window maxima mu_w, congruence classes, cuts),
          G1' delta + sum_d C'(d) F(d) <= sum_w mu_w,     F(d) = sum_m nu_m sinc(t_m d);
      i.e.  sum_m nu_m KW(t_m) <= sum_w mu_w - G1' delta  with  KW(t) = sum_d C'(d) sinc(t d).
  (A) Wong's measure is mu = (1/delta) sum_m nu_m delta_{|m|/L}, so his inequality  int Psi_i dmu <= B_i  for a row or block i
      reads  sum_m nu_m Psi_i(t_m / 2 pi) <= delta B_i, where Psi_i(t/2pi) = sum c sinc(t d) + sum c j_l(a t) j_l(b t).
      Validity of each row (all legal masks nonnegative) and of each block (Proposition 5.5: (C1), (C2) with exact
      positive semidefiniteness, dominance for 24 < l <= 1024 and the tail beyond, (C3) orbit balance) is re-checked here
      with Wong's own exact routines (anchored_rows.py).  Those checks do not depend on the weight given to a row or block.
  Unit avoidance:  F(1) = sum nu_m sinc(t_m) = 0;   F >= 0 has a minimum at 1, so F'(1) = 0, i.e. sum nu_m cos(t_m) = 0.

Combination.  For weights theta_i >= 0 (rows and blocks of (A)) and free beta, kappa:
      K(t) = KW(t) + sum_i theta_i Psi_i(t/2pi) - beta sinc(t) - kappa cos(t),
      sum_m nu_m K(t_m) <= sum_w mu_w - G1' delta + delta sum_i theta_i B_i.
  If K(t) >= gamma for all t > 0 then the left side is >= delta^2 K(0) + gamma (delta - delta^2), hence
      Q(delta) := (K(0) - gamma) delta^2 + (G1' - sum theta_i B_i + gamma) delta - sum_w mu_w <= 0,
  and with K(0) - gamma > 0, sum mu_w >= 0, every B > 0 with Q(B) > 0 is an upper bound for delta.

The kernel inequality K(t) >= gamma is checked with ball arithmetic (python-flint / Arb): a covering of [0, T] by intervals on
which K >= value - |K'| h - M2 h^2 / 2, with M2 an explicit bound for |K''| on [a, oo) (band dependent), and for t >= T an
explicit tail bound.  Derivative bounds used:  |sinc^(m)| <= 1/(m+1);  |j_l^(m)| <= 1/(m+1) (from j_l(x) = (1/2) i^-l
int_{-1}^{1} e^{ixs} P_l(s) ds);  and Rayleigh's formula  j_l(x) = sum_{k<=l} a_k(l) x^{-k-1} s_k(x),  a_k(l) =
(l+k)!/(2^k k! (l-k)!),  |s_k^(i)| <= 1, which gives |j_l^(m)(x)| <= sum_k a_k sum_i C(m,i) (k+1)_i x^{-k-1-i}.

Prepared with an AI Assistant.  Not reviewed by mathematicians.
"""
import sys, os, json, math, time, hashlib
from fractions import Fraction as Fr
from multiprocessing import Pool
import numpy as np
from flint import arb, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import anchored_rows as AR

ctx.prec = 128
t00 = time.time()


def need(cond, msg):
    if not cond:
        raise SystemExit("FAILED: " + msg)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ----------------------------------------------------------------------------------------------------------------
# Part (W): steps (1)-(3) of verify_m3.py (the author's earlier repository), unchanged in substance.
# ----------------------------------------------------------------------------------------------------------------
def windows_part(path):
    cert = json.load(open(path)); N = int(cert["scale"]); need(N > 0, "bad scale")
    def sqd(a, b, div): return sum((x - y) ** 2 for x, y in zip(a, b)) / div
    G1 = 0; Cd = {}; classes = {}; mus = []; nsets = 0
    for wi, W in enumerate(cert["windows"]):
        div = Fr(W["div"]); need(div > 0, "window %d: bad divisor" % (wi + 1))
        P = [tuple(Fr(v) for v in q) for q in W["points"]]; n = len(P)
        need(len(set(P)) == n and n <= 62 and all(len(q) == 3 for q in P), "window %d: bad point list" % (wi + 1))
        Qm = [[sqd(P[i], P[j], div) for j in range(n)] for i in range(n)]
        adj = [0] * n; nunit = 0
        for i in range(n):
            for j in range(n):
                if i != j and Qm[i][j] == 1: adj[i] |= 1 << j; nunit += 1
        byv = [[] for _ in range(n)]; seen = set()
        for T, g, lab in W["terms"]:
            T = [int(v) for v in T]; g = int(g); fs = frozenset(T)
            need(len(T) >= 1 and len(fs) == len(T) and fs not in seen and all(0 <= v < n for v in T), "window %d: bad term %r" % (wi + 1, T)); seen.add(fs)
            mask = 0
            for v in T: mask |= 1 << v
            need(all(not (adj[v] & mask) for v in T), "window %d: term on a non-independent set %r" % (wi + 1, T))
            if len(T) == 1: G1 += g
            elif len(T) == 2: Cd[Qm[T[0]][T[1]]] = Cd.get(Qm[T[0]][T[1]], 0) + g
            else:
                dm = tuple(Qm[a][b] for a in T for b in T); classes.setdefault(int(lab), []).append((len(T), dm, g))
            v = max(T); byv[v].append((mask & ~(1 << v), g))
        rest = [np.array([m_ for m_, _ in L], dtype=np.uint64) for L in byv]; coef = [np.array([g_ for _, g_ in L], dtype=np.int64) for L in byv]
        need(sum(sum(abs(g_) for _, g_ in L) for L in byv) < 2 ** 62, "possible int64 overflow")
        best = 0; cnt = 0; stack = [(0, 0, 0, 0)]
        while stack:
            v0, S, forb, psi = stack.pop(); cnt += 1
            if psi > best: best = psi
            for v in range(v0, n):
                if (forb >> v) & 1: continue
                add = int(coef[v][(rest[v] & np.uint64(~S & ((1 << 64) - 1))) == 0].sum()) if len(coef[v]) else 0
                stack.append((v + 1, S | (1 << v), forb | adj[v], psi + add))
        mus.append(best); nsets += cnt
        print("  window %d: %d points, %d unit pairs, %d independent sets, mu = %.10f  (%.0fs)" % (wi + 1, n, nunit // 2, cnt, best / N, time.time() - t00), flush=True)
    for lab, mem in classes.items():
        need(lab >= 0 and all(m_[0] == mem[0][0] and m_[1] == mem[0][1] for m_ in mem), "class %d: members are not congruent" % lab)
        need(sum(m_[2] for m_ in mem) == 0, "class %d: coefficients do not sum to zero" % lab)
    need(Fr(1) not in Cd, "pair coefficient on a unit pair")
    for ci, c in enumerate(cert.get("cuts", [])):
        div = Fr(c["div"]); P = [tuple(Fr(v) for v in q) for q in c["points"]]; n = len(P); lam = int(c["lam"])
        need(div > 0 and len(set(P)) == n and all(len(q) == 3 for q in P) and lam >= 0, "cut %d: bad data" % (ci + 1))
        need(len(c["b"]) == n and all(isinstance(v, int) and not isinstance(v, bool) for v in c["b"]), "cut %d: b must be integers" % (ci + 1)); b = [int(v) for v in c["b"]]
        G1 -= lam * sum(v * (v - 1) for v in b)
        for i in range(n):
            for j in range(i + 1, n):
                if b[i] * b[j] == 0: continue
                q = sqd(P[i], P[j], div)
                if q == 1: continue
                Cd[q] = Cd.get(q, 0) - lam * 2 * b[i] * b[j]
    print("  congruence classes: %d labels OK;  cuts: %d" % (len(classes), len(cert.get("cuts", []))))
    return Fr(G1, N), {q: Fr(c, N) for q, c in Cd.items() if c}, Fr(sum(mus), N), nsets


# ----------------------------------------------------------------------------------------------------------------
# Spherical Bessel helpers
# ----------------------------------------------------------------------------------------------------------------
def rayleigh(l):
    return [Fr(math.factorial(l + k), 2 ** k * math.factorial(k) * math.factorial(l - k)) for k in range(l + 1)]


def env(l, m, x):
    """upper bound for |j_l^(m)(x)|, x > 0 (Fraction or float), as a float rounded up"""
    s = 0.0
    for k, a in enumerate(rayleigh(l)):
        for i in range(m + 1):
            rf = 1
            for u in range(i): rf *= (k + 1 + u)
            s += float(a) * math.comb(m, i) * rf * float(x) ** (-(k + 1 + i))
    return min(1.0 / (m + 1), s * (1 + 1e-9))


def sinc2(x):
    """upper bound for |sinc''(x)|"""
    if x <= 0: return 1 / 3
    return min(1 / 3, (1 / x + 2 / x ** 2 + 2 / x ** 3) * (1 + 1e-9))


# ----------------------------------------------------------------------------------------------------------------
def main(path):
    cdir = os.path.dirname(os.path.abspath(path))
    doc = AR.load(path)
    need(doc.get("format") == "m1r3-combined-v1", "format")
    wpath = os.path.join(cdir, doc["windows_cert"]); apath = os.path.join(cdir, doc["anchored_cert"])
    need(sha256(wpath) == doc["windows_sha256"], "windows certificate hash mismatch")
    need(sha256(apath) == doc["anchored_sha256"], "anchored certificate hash mismatch")
    S = int(doc["scale"]); need(S > 0, "scale")

    print("Part (W): lattice windows certificate %s" % doc["windows_cert"], flush=True)
    G1, Cd, MU, nsets = windows_part(wpath)

    print("Part (A): anchored certificate %s" % doc["anchored_cert"], flush=True)
    adoc = AR.load(apath)
    need(adoc.get("format") == "r3-seventh-chord-v1", "anchored format")
    rw = doc["row_weights"]; bw = doc["block_weights"]
    need(len(rw) == len(adoc["rows"]) and len(bw) == len(adoc["harmonics"]), "number of weights")
    need(all(type(v) is int and v >= 0 for v in rw + bw), "weights must be nonnegative integers")
    sinc_terms = {}            # squared distance -> coefficient
    prod_terms = {}            # (l, a, b) -> coefficient
    Bsum = Fr(0); nmask = 0
    for i, row in enumerate(adoc["rows"]):
        b, fixed, masks, _ = AR.finite_rows([row])        # checks every legal mask of this row
        nmask += masks; th = Fr(rw[i], S)
        if not th: continue
        Bsum += th * b
        for d2, c in fixed.items(): sinc_terms[d2] = sinc_terms.get(d2, 0) + th * c
    for i, blk in enumerate(adoc["harmonics"]):
        need(AR.rat(blk["w"]) > 0, "block weight")
        b, fixed, prod = AR.shell_block(blk)              # checks (C1), (C2), (C3), dominance and tail
        th = Fr(bw[i], S) * AR.rat(blk["w"])
        if not th: continue
        Bsum += th * b
        for d2, c in fixed.items(): sinc_terms[d2] = sinc_terms.get(d2, 0) + th * c
        for key, c in prod.items(): prod_terms[key] = prod_terms.get(key, 0) + th * c
    print("  %d rows (%d legal masks, all nonnegative) and %d shell block(s) valid;  sum theta_i B_i = %.10f  (%.0fs)" % (len(adoc["rows"]), nmask, len(adoc["harmonics"]), float(Bsum), time.time() - t00), flush=True)

    # combined kernel
    for q, c in Cd.items(): sinc_terms[q] = sinc_terms.get(q, 0) + c
    beta, kappa, gamma = Fr(int(doc["beta"]), S), Fr(int(doc["kappa"]), S), Fr(int(doc["gamma"]), S)
    sinc_terms[Fr(1)] = sinc_terms.get(Fr(1), 0) - beta
    sinc_terms = {q: c for q, c in sinc_terms.items() if c}
    prod_terms = {k: c for k, c in prod_terms.items() if c}
    K0 = sum(sinc_terms.values()) + sum(c for (l, _, _), c in prod_terms.items() if l == 0) - kappa
    print("Kernel: %d sinc terms, %d Bessel products;  K(0) = %.10f,  beta = %.9f, kappa = %.3e, gamma = %.9f" % (len(sinc_terms), len(prod_terms), float(K0), float(beta), float(kappa), float(gamma)), flush=True)
    need(-abs(kappa) - gamma > 0, "gamma must be smaller than -|kappa|")

    sincs = [(float(c), math.sqrt(float(q)), q, c) for q, c in sinc_terms.items()]
    prods = [(l, float(a), float(b), float(c), a, b, c) for (l, a, b), c in prod_terms.items()]
    # tail: |K(t) + kappa cos t| <= sum |c|/(d t) + sum |c| env0(a t) env0(b t)
    def tailbound(T):
        s = sum(abs(c) / (d * T) for c, d, _, _ in sincs)
        s += sum(abs(c) * env(l, 0, a * T) * env(l, 0, b * T) for l, a, b, c, *_ in prods)
        return s * (1 + 1e-9)
    floor_inf = float(-abs(kappa) - gamma)
    T = 64.0
    while tailbound(T) >= floor_inf: T *= 1.25
    print("  tail: for t >= T = %.1f, |K(t) + kappa cos t| <= %.6f < -|kappa| - gamma = %.6f" % (T, tailbound(T), floor_inf), flush=True)

    # covering of [0, T], split over processes
    nproc = max(1, min(4, os.cpu_count() or 1))
    cuts = [0.0] + [T * (k / nproc) ** 1.0 for k in range(1, nproc)] + [T]
    payload = dict(sincs=[(str(q), str(c)) for _, _, q, c in sincs], prods=[(l, str(a), str(b), str(c)) for l, _, _, _, a, b, c in prods],
                   kappa=str(kappa), gamma=str(gamma))
    with Pool(nproc, initializer=_init, initargs=(payload,)) as pool:
        res = pool.map(_cover, [(cuts[k], cuts[k + 1]) for k in range(nproc)])
    nev = sum(r[0] for r in res); vmin, tmin = min((r[1], r[2]) for r in res)
    print("  kernel inequality K(t) >= gamma verified on [0, %.1f] with %d evaluations (minimum about %.9f at t = %.5f)  (%.0fs)" % (T, nev, vmin, tmin, time.time() - t00), flush=True)

    q2 = K0 - gamma; q1 = G1 - Bsum + gamma
    print("Q(x) = q2 x^2 + q1 x - mu:  q2 = %.10f, q1 = %.10f, mu = %.10f" % (float(q2), float(q1), float(MU)))
    need(q2 > 0 and MU >= 0, "Q does not have the required signs")
    root = (-float(q1) + math.sqrt(float(q1) ** 2 + 4 * float(q2) * float(MU))) / (2 * float(q2))
    B = Fr(max(1, math.ceil(root * 10 ** 9) + 2), 10 ** 9)
    while q2 * B * B + q1 * B - MU <= 0: B += Fr(1, 10 ** 9)
    while B > Fr(1, 10 ** 9) and q2 * (B - Fr(1, 10 ** 9)) ** 2 + q1 * (B - Fr(1, 10 ** 9)) - MU > 0: B -= Fr(1, 10 ** 9)
    need(B > 0 and q2 * B * B + q1 * B - MU > 0, "internal error")
    print("RESULT: every measurable set in R^3 avoiding unit distances has upper density <= %.9f   (verified; total time %.0fs)" % (float(B), time.time() - t00))
    if B < Fr(1, 7): print("        This is smaller than 1/7, so the measurable chromatic number of R^3 is at least 8.")


# ---- worker -------------------------------------------------------------------------------------------------------
G = {}


def _ar(q):
    q = Fr(q); return arb(q.numerator) / arb(q.denominator)


def _init(p):
    G["s"] = [(_ar(c), _ar(q).sqrt(), float(Fr(c)), math.sqrt(float(Fr(q)))) for q, c in p["sincs"]]
    radii = {}
    for l, a, b, c in p["prods"]:
        for r in (a, b): radii[r] = max(radii.get(r, 0), l)
    G["radii"] = [(r, _ar(r), float(Fr(r)), L) for r, L in sorted(radii.items(), key=lambda z: Fr(z[0]))]
    G["ridx"] = {r: i for i, (r, *_) in enumerate(G["radii"])}
    G["p"] = [(l, G["ridx"][a], G["ridx"][b], _ar(c), float(Fr(a)), float(Fr(b)), abs(float(Fr(c)))) for l, a, b, c in p["prods"]]
    G["kap"] = _ar(p["kappa"]); G["gam"] = _ar(p["gamma"]); G["kapf"] = abs(float(Fr(p["kappa"])))
    G["half"] = arb(1) / 2; G["pi"] = arb.pi()


def _jl(x, L):
    """enclosures of j_0..j_{L+1}(x), x > 0 an arb"""
    f = (G["pi"] / (2 * x)).sqrt()
    return [f * x.bessel_j(arb(l) + G["half"]) for l in range(L + 2)]


def _Kd(t):
    ta = arb(t); v = -G["kap"] * ta.cos(); dv = G["kap"] * ta.sin()
    for c, d, _, _ in G["s"]:
        x = d * ta; s = x.sinc(); v += c * s; dv += c * (x.cos() - s) / ta
    J = []; DJ = []
    for r, ra, _, L in G["radii"]:
        x = ra * ta; js = _jl(x, L); J.append(js)
        DJ.append([ra * (l / x * js[l] - js[l + 1]) for l in range(L + 1)])   # d/dt j_l(r t) = r (l/x j_l - j_{l+1})
    for l, i, j, c, *_ in G["p"]:
        v += c * J[i][l] * J[j][l]; dv += c * (DJ[i][l] * J[j][l] + J[i][l] * DJ[j][l])
    return v, dv


_M2cache = {}


def _M2(a):
    """bound for |K''| on [a, oo): band key = largest power of 2 (times 1/64) not above a"""
    key = 0.0 if a < 1 / 64 else 2.0 ** math.floor(math.log2(a))
    if key in _M2cache: return _M2cache[key]
    m = G["kapf"]
    for _, _, cf, d in G["s"]: m += abs(cf) * d * d * sinc2(d * key)
    for l, i, j, _, a_, b_, cf in G["p"]:
        x, y = a_ * key, b_ * key
        if key == 0:
            e0x = e0y = 1.0; e1x = e1y = 0.5; e2x = e2y = 1 / 3
        else:
            e0x, e1x, e2x = env(l, 0, x), env(l, 1, x), env(l, 2, x)
            e0y, e1y, e2y = env(l, 0, y), env(l, 1, y), env(l, 2, y)
        m += cf * (a_ * a_ * e2x * e0y + 2 * a_ * b_ * e1x * e1y + b_ * b_ * e0x * e2y)
    m *= (1 + 1e-9)
    _M2cache[key] = m
    return m


def _cover(seg):
    a, end = seg; wdt = 1e-3; nev = 0; vmin = None; tmin = None; gam = G["gam"]
    while a < end:
        M2 = _M2(a)
        while True:
            w = min(wdt, end - a) if end - a > 1e-12 else wdt
            mid = a + w / 2; v, dv = _Kd(mid); nev += 1
            hw = arb(w) / 2 + arb(1e-15) * (1 + abs(mid))
            lb = v - abs(dv) * hw - arb(M2) * hw * hw / 2
            if lb > gam: break
            wdt = w / 2
            if wdt < 1e-10: raise SystemExit("FAILED: kernel inequality cannot be verified near t=%.6f (value %s)" % (mid, v))
        fv = float(v.mid())
        if vmin is None or fv < vmin: vmin, tmin = fv, mid
        a += w; wdt = min(w * 1.5, 0.25)
    return nev, vmin, tmin


if __name__ == "__main__":
    main(sys.argv[1])
