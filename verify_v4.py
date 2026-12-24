#!/usr/bin/env python3
"""verify_v4.py CERT.json -- exact verification of a Lagrangian certificate for the single-anchored relaxation built by
build_exact.System.  Prepared with an AI Assistant; not reviewed by mathematicians.

For any measurable unit-distance-avoiding set of density delta >= DLO (normalised quantities of build_exact), every
constraint of the system holds.  With multipliers y_eq (free), y_le >= 0 and Z >= 0 (checked exactly),
    C0 + sum_v G_v x_v + int g dmu <= 0,
so  delta <= ( -C0 + sum_{v != delta} |G_v| B_v + eta ) / G_delta  whenever g(t) >= -eta for all t > 0 (mu has mass <= 1)
and |x_v| <= B_v.  Bounds used: |phi| <= 1, |M_l[ij]| <= 1, 0 <= s <= 1, |e_b| <= rho_b, |J_l[ij]| <= 1 (|j_l| <= 1, mu has mass <= 1)."""
import sys, os, json, math, time
from fractions import Fraction as Fr
from multiprocessing import Pool
from flint import arb, ctx
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import anchored_rows as AR, build_exact as BE, kernelcheck as KC
ctx.prec = 200; T0 = time.time()
def need(c, m):
    if not c: raise SystemExit("FAILED: " + m)
def main(path):
    doc = json.load(open(path)); S = int(doc["scale"])
    R = doc["R"]; K = doc["K"]; L = doc["L"]
    BE.set_L(L, (doc.get("SOSSEL") or {}).get("bands")); need(BE.BANDS[0][0] == L + 1, "bands must start right after L")
    rows = BE.wong_rows(os.path.join(HERE, doc["rows_cert"]))      # Wong's exact row checks
    Sys = BE.System(R, K=K, L=L, rows=rows, rho_bands=BE.rho_float, sos=int(doc.get("SOS", 0)), sosall=str(doc.get("SOSALL", "0")) == "1", sostypes=doc.get("SOSTYPES") or None, jbridge=str(doc.get("JBRIDGE", "0")) == "1", soslo=int(doc.get("SOSLO", 0)), lb=int(doc.get("LB", 0)), sossel=doc.get("SOSSEL")); C = Sys.build()
    for spec in [x for x in doc.get("SPH", "").split(",") if x]:
        p0_, K_ = map(int, spec.split(":")); Sys.sphere(p0_, K_, Fr(doc["DLO"]))
    need(Fr(doc.get("DLO", "3/25")) <= Fr(1, 8), "DLO")
    print("system: %d constraints, %d radii, %d point evaluations (%.0fs)" % (len(C), len(R), Sys.npoint, time.time() - T0), flush=True)
    # (1) band coefficients rho_b(c) are valid upper bounds of |P_l(c)| on each band
    for (i, j, c) in Sys.points:
        isA = BE.isarb(c)
        rb = BE.rho_float(c if not isA else Fr(float(c.mid()))); ca = c if isA else arb(c.numerator) / arb(c.denominator)
        for ll in range(BE.BANDS[0][0], 1025):
            p1 = ca.legendre_p(ll)
            for b, (lo, hi) in enumerate(BE.BANDS):
                if lo <= ll and (hi is None or ll <= hi):
                    need(abs(p1) < arb(rb[b].numerator) / arb(rb[b].denominator), "band bound at c=%s l=%d" % (c, ll))
        # l > 1024: |P_l(x)| <= sqrt(11/(7*1024)/(1-x^2))  (Wong's tail bound)
        if isA: need(BE.A(rb[-1]) ** 2 * (1 - ca * ca) > BE.A(Fr(11, 7 * 1024)), "tail bound at c=%s" % c)
        else: need(rb[-1] ** 2 * (1 - c * c) >= Fr(11, 7 * 1024), "tail bound at c=%s" % c)
    print("band bounds checked (%.0fs)" % (time.time() - T0), flush=True)
    # (2) multipliers
    yeq = {int(k): Fr(int(v), S) for k, v in doc["eq"].items()}
    yle = {}
    for k, v in doc["le"].items():
        need(int(v) >= 0, "le multiplier must be >= 0"); yle[int(k)] = Fr(int(v), S)
    Zs = {}
    def ratpsd(M, k):
        Z = [[Fr(int(v), S) for v in r] for r in M]
        need(all(Z[a][b] == Z[b][a] for a in range(len(Z)) for b in range(len(Z))), "Z symmetric")
        need(AR.psd(Z), "Z not PSD (constraint %s)" % k); return Z
    for k, M in doc["psd"].items():
        if C[int(k)][0] == 'sph': Zs[int(k)] = [ratpsd(Mm, k) for Mm in M]
        else: Zs[int(k)] = ratpsd(M, k)
    print("multipliers: %d eq, %d le, %d psd (all PSD, exact) (%.0fs)" % (len(yeq), len(yle), len(Zs), time.time() - T0), flush=True)
    G = {}; g = {}; C0 = Fr(0)
    def mul(a, b): return BE.A(a) * BE.A(b) if (BE.isarb(a) or BE.isarb(b)) else a * b
    def acc(t, mu, k0, w):
        nonlocal C0
        for v, c in t.items(): BE.addto(G, v, mul(w, c))
        for b, c in mu.items(): BE.addto(g, b, mul(w, c))
        C0 = (BE.A(C0) + BE.A(mul(w, k0))) if (BE.isarb(C0) or BE.isarb(w) or BE.isarb(k0)) else C0 + w * k0
    def WQ(K):
        H = K // 2
        return [[(1 if (D == 0 or 2 * D == K) else 2) * (2 * arb.pi() * m_ * D / K).cos() / K for D in range(H + 1)] for m_ in range(H + 1)]
    for ci, c in enumerate(C):
        if c[0] == 'eq' and ci in yeq: acc(c[1], c[2], c[3], yeq[ci])
        elif c[0] == 'le' and ci in yle: acc(c[1], c[2], c[3], yle[ci])
        elif c[0] == 'sph' and ci in Zs:
            Zl = Zs[ci]; ent, (N, Kc) = c[1], c[2]; corner, border = c[3]; W = WQ(Kc)
            for (u, v, D), (t, mu, k0) in ent.items():
                w = arb(0)
                for m_ in range(len(Zl)):
                    o = 1 if m_ == 0 else 0
                    z = Zl[m_][u + o][v + o] + (Zl[m_][v + o][u + o] if u != v else 0)
                    if z: w += W[m_][D] * BE.A(z)
                acc(t, mu, k0, -w)
            acc(corner[0], corner[1], corner[2], -Zl[0][0][0])
            for u in range(N): acc(border[u][0], border[u][1], border[u][2], -(Zl[0][0][u + 1] + Zl[0][u + 1][0]))
        elif c[0] == 'psd' and ci in Zs:
            Z = Zs[ci]
            for (a, b), (t, mu, k0) in c[1].items(): acc(t, mu, k0, -Z[a][b])
    Gd = BE.A(G.pop(('dl',), 0)); need(Gd > 0, "coefficient of delta must be positive")
    rho_of = {}
    for k, (i, j, c) in enumerate(Sys.points): rho_of[k] = BE.rho_float(c)
    def bound(v):
        if v[0] == 'e': return rho_of[v[1]][v[2]]
        return Fr(1)
    resid = BE.A(0)
    for v, c in G.items(): resid += BE.A(c).abs_upper() * BE.A(bound(v))
    # (3) kernel: g(t) >= -eta for t > 0
    eta = Fr(int(doc["eta"]), S); need(eta >= 0, "eta")
    c_one = BE.A(g.pop(('one',), 0)); c_cos = BE.A(g.pop(('cos',), 0))
    need(not any(b[0] not in ('sinc', 'sincA', 'jj') for b in g), "unknown kernel basis")
    sincs = [(BE.A(b[1]), BE.A(c)) for b, c in g.items() if b[0] == 'sinc'] + [(Sys.irr[b[1]], BE.A(c)) for b, c in g.items() if b[0] == 'sincA']
    prods = {(b[1], b[2], b[3]): BE.A(c) for b, c in g.items() if b[0] == 'jj'}
    kappa = -c_cos; gamma = -c_one - BE.A(eta)
    print("identity: G_delta = %.12f, C0 = %.10f, residual bound %.3e;  kernel: %d sinc, %d products, const %.6e, cos %.6e"
          % (float(Gd), float(C0), float(resid), len(sincs), len(prods), float(c_one), float(c_cos)), flush=True)
    need(-abs(kappa) - gamma > 0, "tail: need const + eta > |cos coefficient|")
    up = lambda x: float(x.abs_upper().mid()) * (1 + 1e-12) + 1e-300
    sl = [(up(c), float(q.mid()) ** 0.5 * (1 - 1e-12), q, c) for q, c in sincs]
    pl = [(l, float(a), float(b), up(c), a, b, c) for (l, a, b), c in prods.items()]
    def tailbound(T):
        s_ = sum(c / (d * T) for c, d, _, _ in sl) + sum(c * KC.env(l, 0, a * T) * KC.env(l, 0, b * T) for l, a, b, c, *_ in pl)
        return s_ * (1 + 1e-9)
    floor_inf = float((-abs(kappa) - gamma).lower().mid()) if hasattr(kappa, 'lower') else float(-abs(kappa) - gamma)
    T = 64.0
    while tailbound(T) >= floor_inf: T *= 1.25
    print("  tail: t >= %.1f handled (%.3e < %.3e)" % (T, tailbound(T), floor_inf), flush=True)
    ser = lambda x: (x.mid().str(80, radius=False), x.rad().str(5, radius=False))
    payload = dict(sincs=[(ser(q), ser(c)) for _, _, q, c in sl], prods=[(l, str(a), str(b), ser(c)) for l, _, _, _, a, b, c in pl],
                   kappa=ser(kappa), gamma=ser(gamma))
    nproc = max(1, min(4, os.cpu_count() or 1)); cuts = sorted(set([0.0] + [min(T, 2.0 * k) for k in range(1, 201)] + [400.0 + (T - 400.0) * k / 40 for k in range(1, 41)])); cuts = [c for c in cuts if c <= T]
    if cuts[-1] < T: cuts.append(T)
    with Pool(nproc, initializer=_init2, initargs=(payload,)) as pool:
        res = pool.map(KC._cover, [(cuts[k], cuts[k + 1]) for k in range(len(cuts) - 1)], chunksize=1)
    vmin, tmin = min((r[1], r[2]) for r in res)
    print("  kernel g(t) >= -eta verified on [0, %.1f], %d evaluations (min of K about %.9f at t = %.4f) (%.0fs)" % (T, sum(r[0] for r in res), vmin, tmin, time.time() - T0), flush=True)
    B = (-BE.A(C0) + resid + BE.A(eta)) / Gd
    Bf = float(B.upper().mid()) if hasattr(B, 'upper') else float(B)
    Bd = Fr(math.ceil(Bf * 10 ** 9 + 1), 10 ** 9); need(BE.A(Bd) > B, "rounding")
    print("RESULT: every measurable set in R^3 avoiding unit distances has upper density <= %.9f   (verified; %.0fs)" % (float(Bd), time.time() - T0))
def _init2(p):
    from fractions import Fraction as F_
    de = lambda t: arb(t[0], t[1])
    G = KC.G
    G["s"] = []
    for qs, cs in p["sincs"]:
        q = de(qs); c = de(cs); G["s"].append((c, q.sqrt(), float(c.mid()), float(q.mid()) ** 0.5))
    radii = {}
    for l, a, b, c in p["prods"]:
        for r in (a, b): radii[r] = max(radii.get(r, 0), l)
    G["radii"] = [(r, KC._ar(r), float(F_(r)), Lm) for r, Lm in sorted(radii.items(), key=lambda z: F_(z[0]))]
    G["ridx"] = {r: i for i, (r, *_) in enumerate(G["radii"])}
    G["p"] = [(l, G["ridx"][a], G["ridx"][b], de(c), float(F_(a)), float(F_(b)), float(de(c).abs_upper().mid()) * (1 + 1e-12)) for l, a, b, c in p["prods"]]
    G["kap"] = de(p["kappa"]); G["gam"] = de(p["gamma"]); G["kapf"] = float(de(p["kappa"]).abs_upper().mid()) * (1 + 1e-12)
    G["half"] = arb(1) / 2; G["pi"] = arb.pi()
if __name__ == "__main__": main(sys.argv[1])
