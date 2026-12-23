"""prune.py TAG EXTRA_IN EXTRA_OUT [thr] -- keep only extra t-points that carry measure in TAG's solution.
Rebuilds the t-grid exactly as search_v4.py does (env TSTEP, TMAX, TFAR, NFAR).  Written with AI Assistant."""
import sys, os, numpy as np, scipy.sparse as sp
E = lambda k, d: os.environ.get(k, d)
tag, ein, eout = sys.argv[1:4]; thr = float(sys.argv[4]) if len(sys.argv) > 4 else 1e-8
TMAX = float(E("TMAX", "120"))
base = np.concatenate([np.arange(float(E("TSTEP", "0.04")), 40, float(E("TSTEP", "0.04"))), np.arange(40, TMAX, 1.0), np.geomspace(TMAX, float(E("TFAR", "20000")), int(E("NFAR", "600")))])
ex = np.load(ein); tg = np.unique(np.concatenate([base, ex])); nt = len(tg)
x = np.load(tag + ".pkl.sol.npz")["x"]; NV = len(x) - nt - 1; mu = x[NV:NV + nt]
print("nt", nt, "NV", NV, "mass", mu.sum(), "inf", x[-1])
keep = set(np.round(base, 12))
sel = [t for t, m in zip(tg, mu) if m > thr and round(t, 12) not in keep]
new = np.array(sorted(set(sel)))
print("extra %d -> %d" % (len(ex), len(new)))
np.save(eout, new)
