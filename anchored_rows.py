"""anchored_rows.py -- validity checks for the anchored-shell certificate rows of K. T. Wong.

The functions below are copied without change from verify_chi8_rational.py of
K. T. Wong, "The measurable chromatic number of three-dimensional Euclidean space
is at least eight", arXiv:2612.19123, Zenodo doi:10.5281/zenodo.24761764
(code licensed CC BY 4.0 / MIT). Only the parts that check one finite row
(legal masks) and one shell block (Proposition 5.5: positive semidefiniteness,
dominance, tail, orbit balance) and return its constant and radial profile
are kept. The density inversion and the radial floor of the original verifier
are not used here: the combined verifier does its own kernel check.
"""
import json
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from pathlib import Path


def must(ok, msg):
    if not ok:
        raise ValueError(msg)


def isqrt(n):
    must(type(n) is int and n >= 0, "isqrt")
    lo, hi = 0, 1 << ((n.bit_length() + 1) // 2 + 1)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid * mid <= n:
            lo = mid
        else:
            hi = mid
    return lo


def comb(n, k):
    must(type(n) is int and type(k) is int and 0 <= k <= n, "comb")
    k = min(k, n - k)
    out = 1
    for i in range(k):
        out = out * (n - i) // (i + 1)
    return out


def fact(n):
    out = 1
    for i in range(2, n + 1):
        out *= i
    return out


def ce(a, b):
    return -((-a) // b)


def iceil(q):
    return ce(q.numerator, q.denominator)



def psd(rows):
    h = len(rows)
    if any(len(r) != h for r in rows):
        return False
    if any(rows[i][j] != rows[j][i] for i in range(h) for j in range(i)):
        return False
    a = [list(map(Q, r)) for r in rows]
    for k in range(h):
        pivot = a[k][k]
        if pivot < 0:
            return False
        if not pivot:
            if any(a[k][j] for j in range(k + 1, h)):
                return False
            continue
        for i in range(k + 1, h):
            z = a[i][k] / pivot
            for j in range(k + 1, h):
                a[i][j] -= z * a[k][j]
    return True


def ceil_sqrt(x):
    den = 10**9
    u = isqrt(x.numerator * den * den // x.denominator)
    return Q(u + int(u * u * x.denominator < x.numerator * den * den), den)


@lru_cache(None)
def bern(k, i):
    out = []
    for ell in range(k + 1):
        ev, mv = Q(0), Q(1)
        for j in range(ell + 1):
            ev += (-1)**(ell + j) * comb(ell, j) * comb(ell + j, j) * mv
            mv *= Q(i + j + 1, k + j + 2)
        out.append(ev)
    return tuple(out)


@lru_cache(None)
def leg_table(t, cap, exact):
    p, q = t.numerator, t.denominator
    old, now, den = 1, 2 * p, 2 * q
    values = [Q(1)]
    for ell in range(1, cap + 1):
        if ell <= exact:
            values.append(Q(now, den))
        else:
            values.append(Q((abs(now) * 10**10 + den - 1) // den, 10**10))
        nxt, rem = divmod(2 * (2 * ell + 1) * p * now - 4 * ell * q * q * old, ell + 1)
        must(rem == 0, "Legendre recurrence")
        old, now, den = now, nxt, den * 2 * q
    return tuple(values)


def rat(x):
    if type(x) is int:
        return Q(x)
    must(type(x) is str, "rational token")
    return Q(x)


def integer(x):
    must(type(x) is int, "integer token")
    return x


def finite_rows(rows):
    beta = Q(0)
    fixed = defaultdict(Q)
    masks = 0
    keys = set()
    for row in rows:
        verts = [tuple(map(rat, p)) for p in row["vertices"]]
        n = len(verts)
        pairs = list(combinations(range(n), 2))
        A, B = row["A"], row["B"]
        must(2 <= n <= 20 and len(A) == n and len(B) == len(pairs), row["tag"])
        must(all(type(z) is int for z in A + B) and integer(row.get("C0", 0)) == 0, row["tag"])
        w, scale = rat(row["w"]), rat(row.get("scale2", 1))
        must(w > 0 and scale > 0 and all(len(p) == 3 for p in verts), row["tag"])
        beta += w * sum(A)
        edge = [0] * n
        inc = [[] for _ in verts]
        for (i, j), b in zip(pairs, B):
            d2 = scale * sum((x - y)**2 for x, y in zip(verts[i], verts[j]))
            must(d2 > 0, "coincident vertices")
            keys.add(d2)
            if d2 == 1:
                edge[j] |= 1 << i
            if b:
                inc[j].append((1 << i, b))
                fixed[d2] -= w * b
        def visit(start, mask, value):
            nonlocal masks
            masks += 1
            must(value >= 0, f"{row['tag']}: negative legal mask {mask:#x}")
            for j in range(start, n):
                if not mask & edge[j]:
                    delta = A[j] + sum(c for bit, c in inc[j] if mask & bit)
                    visit(j + 1, mask | (1 << j), value + delta)
        visit(0, 0, 0)
    return beta, fixed, masks, keys


def shell_block(row):
    S, R, k = integer(row["scale"]), tuple(map(rat, row["R"])), integer(row["degree"])
    n = len(R)
    must(row.get("kind") == "block" and S > 0 and 0 <= k <= 14, "block")
    must(len(set(R)) == n and min(R) > 0 and Q(1) not in R, "radii")
    must(not row.get("rings"), "this verifier proves the ring-free eight/sharp blocks")
    def vec(x):
        must(len(x) == n and all(type(z) is int for z in x), "vector")
        return [Q(z, S) for z in x]
    def mat(M, pos=False):
        must(len(M) == n, "matrix")
        v = [vec(r) for r in M]
        must(all(v[i][j] == v[j][i] and (not pos or v[i][j] >= 0)
                 for i in range(n) for j in range(n)), "matrix")
        return v
    tau, T = vec(row["tau"]), mat(row["T"])
    must(max(tau) < 0, "trace")
    H = [mat(a, True) for a in row["upper"]]
    V = [mat(a, True) for a in row["lower"]]
    must(len(H) == len(V) == k + 1, "Bernstein degree")
    zeros = [[[0] * n for _ in range(n)] for _ in range(k + 1)]
    def oriented(key):
        raw = row.get(key, zeros)
        must(len(raw) == k + 1, key)
        ans = [[vec(r) for r in M] for M in raw]
        must(all(len(M) == n and all(z >= 0 for r in M for z in r) for M in ans), key)
        return ans
    F, X, Y = [oriented(u) for u in ("occ_single", "vac_mixed", "occ_empty")]
    j0 = row["joint0"]
    must(len(j0) == n + 1 and all(type(v) is int for v in j0), "joint0")
    W = {}
    for key, raw in row["jointW"].items():
        ell = int(key)
        must(str(ell) == key and 1 <= ell <= 64, "canonical mode key")
        must(len(raw) == n + 1 and all(len(r) == n + 1 and all(type(v) is int for v in r)
                                        for r in raw), "jointW")
        W[ell] = [[Q(v, S) for v in r] for r in raw]
        must(psd(W[ell]), f"W[{ell}] is not PSD")
    E = {ell: [r[:n] for r in w[:n]] for ell, w in W.items()}
    angles = [[(a * a + b * b - 1) / (2 * a * b) for b in R] for a in R]
    must(all(T[i][j] == 0 or abs(angles[i][j]) < 1 for i in range(n) for j in range(n)), "unit chord")
    mu = [bern(k, a) for a in range(k + 1)]
    exact, cutoff = max([k + 1, *E, 24]), 1024
    grid = {(i, j): leg_table(angles[i][j], cutoff, exact)
            for i in range(n) for j in range(n) if T[i][j]}
    rel, balance, fund = defaultdict(list), defaultdict(Q), [Q(0)] * n
    for i, j, kk, w in row.get("triplets", []):
        must(all(type(v) is int for v in (i, j, kk, w)) and 0 <= i <= j < n and 0 <= kk < n, "role")
        u = (R[i]**2 + R[j]**2 - R[kk]**2) / (2 * R[i] * R[j])
        must(abs(u) < 1, "triangle")
        if not w:
            continue
        weight = Q(w, S)
        balance[tuple(sorted((i, j, kk)))] += weight
        entry = (weight if i == j else weight / 2, u, leg_table(u, cutoff, exact))
        rel[i, j].append(entry)
        if i != j:
            rel[j, i].append(entry)
    for i, j, kk, a0, a1, a2 in row.get("trifund", []):
        must(all(type(v) is int for v in (i, j, kk, a0, a1, a2))
             and 0 <= i <= j <= kk < n and min(a0, a1, a2) >= 0, "fund")
        balance[i, j, kk] -= Q(a0 + a1 + a2, S)
        for at, v in ((i, a0), (j, a1), (kk, a2)):
            fund[at] += Q(v, S)
    must(all(v <= 0 for v in balance.values()), "positive third-moment demand")
    # The zero mode below is the uncentered shell moment. Its tangent completion
    # is the dual of subtracting h h^T, where h_i = alpha(r_i)/rho, not rho.
    def mode(ell):
        return [[(T[i][j] * grid[i, j][ell] if (i, j) in grid else 0)
                 + sum(w * p[ell] for w, _, p in rel.get((i, j), ()))
                 - (tau[i] if i == j else 0)
                 + (sum(mu[a][ell] * (H[a][i][j] - V[a][i][j]
                        + (F[a][i][j] + F[a][j][i] - X[a][i][j] - X[a][j][i]
                           - Y[a][i][j] - Y[a][j][i]) / 2)
                    for a in range(k + 1)) if ell <= k else 0)
                 for j in range(n)] for i in range(n)]
    m0 = mode(0)
    must(psd(m0), "uncentered zero mode")
    tangent = [[Q(v, S) for v in j0]] + [[Q(j0[i + 1], S)] + m0[i] for i in range(n)]
    must(psd(tangent), "zero-mode tangent; this is the h h^T completion")
    for ell in range(1, exact + 1):
        v = mode(ell)
        if ell in E:
            must(psd(E[ell]), f"debit {ell}")
            v = [[v[i][j] + E[ell][i][j] for j in range(n)] for i in range(n)]
        must(psd(v), f"angular mode {ell}")
    for i in range(n):
        terms = [(j, abs(T[i][j])) for j in range(n) if T[i][j]]
        third = [(abs(w), u, p) for j in range(n) for w, u, p in rel.get((i, j), ())]
        for ell in range(exact + 1, cutoff + 1):
            must(sum(z * grid[i, j][ell] for j, z in terms)
                 + sum(z * p[ell] for z, _, p in third) <= -tau[i], f"dominance {i},{ell}")
        must(sum(z * ceil_sqrt(Q(11, 7 * cutoff) / (1 - angles[i][j]**2)) for j, z in terms)
             + sum(z * ceil_sqrt(Q(11, 7 * cutoff) / (1 - u * u)) for z, u, _ in third)
             <= -tau[i], f"tail {i}")
    linear = [2 * Q(j0[i + 1], S) + tau[i] - fund[i] for i in range(n)]
    beta = Q(j0[0], S)
    for a in range(k + 1):
        for i in range(n):
            for j in range(n):
                linear[i] += -F[a][i][j] + X[a][i][j] + Y[a][i][j]
                linear[j] += Y[a][i][j]
                beta += X[a][i][j] + Y[a][i][j]
    fixed, prod = defaultdict(Q), defaultdict(Q)
    for radius, coeff in zip(R, linear):
        fixed[radius * radius] += coeff
    for ell in range(k + 1):
        for i in range(n):
            for j in range(n):
                coeff = -(2 * ell + 1) * sum(mu[a][ell] * (H[a][i][j] - X[a][i][j])
                                              for a in range(k + 1))
                if coeff:
                    a, b = sorted((R[i], R[j]))
                    prod[ell, a, b] += coeff
    ext = (*R, Q(1))
    for ell, matW in W.items():
        for i, a in enumerate(ext):
            for j, b in enumerate(ext):
                coeff = -(2 * ell + 1) * matW[i][j]
                if coeff:
                    u, v = sorted((a, b))
                    prod[ell, u, v] += coeff
    return beta, fixed, prod



def load(path):
    def pairs(obj):
        out = {}
        for k, v in obj:
            must(k not in out, f"duplicate key {k}")
            out[k] = v
        return out
    def no_float(s):
        raise ValueError(f"floating literal {s}")
    return json.loads(Path(path).read_text(encoding="utf-8"),
                      object_pairs_hook=pairs, parse_float=no_float, parse_constant=no_float)

