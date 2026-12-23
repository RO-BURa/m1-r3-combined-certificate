"""solve_cl2.py OUT -- like solve_cl.py, but first compresses the dense measure columns.
Rows that use many measure columns only see them through a few directions V (from the
row-normalized Gram matrix); new variables y = V^T mu are added with equality rows.
CTOL sets the cut on sqrt(eigenvalue).  x and z are mapped back to the original layout,
so PHASE=post works unchanged.  Written with AI Assistant."""
import sys, json, numpy as np, scipy.sparse as sp, clarabel, time, os
out = sys.argv[1]; T0 = time.time(); ctol = float(os.environ.get("CTOL", "1e-7"))
A = sp.load_npz(out + ".A.npz").tocsc(); pr = np.load(out + ".prob.npz"); b = pr["b"]; q = pr["q"]
m, n = A.shape
cn = np.diff(A.indptr); S = np.where(cn > 1000)[0]
AS = A[:, S].tocsr(); rn = np.diff(AS.indptr); R = np.where(rn >= 50)[0]
B = AS[R]; nr = np.sqrt(np.asarray(B.multiply(B).sum(1)).ravel())
G = (B.T @ sp.diags(1 / nr**2) @ B).toarray(); w, V = np.linalg.eigh(G); o = np.argsort(-w); w = w[o]; V = V[:, o]
k = int((np.sqrt(np.maximum(w, 0)) > ctol).sum()); V = V[:, :k]
print("dense cols %d, rows %d, kept directions %d (ctol %g)" % (len(S), len(R), k, ctol), flush=True)
mask = np.zeros(m, bool); mask[R] = True
Acoo = A.tocoo(); colS = np.zeros(n, bool); colS[S] = True
keep = ~(mask[Acoo.row] & colS[Acoo.col])
A0 = sp.csr_matrix((Acoo.data[keep], (Acoo.row[keep], Acoo.col[keep])), shape=(m, n))
BV = (AS[R] @ V)                                  # |R| x k dense
Ynew = sp.csr_matrix((BV.ravel(), (np.repeat(R, k), np.tile(np.arange(k), len(R)))), shape=(m, k))
top = sp.hstack([A0, Ynew])
Vt = sp.csr_matrix((-V.T.ravel(), (np.repeat(np.arange(k), len(S)), np.tile(S, k))), shape=(k, n))
bot = sp.hstack([Vt, sp.identity(k)])
A2 = sp.vstack([top, bot]).tocsc(); b2 = np.concatenate([b, np.zeros(k)]); q2 = np.concatenate([q, np.zeros(k)])
del A, Acoo, A0, top, bot, AS, B, G
print("A nnz %d (%.0fs)" % (A2.nnz, time.time() - T0), flush=True)
cones = []
for t, d in pr["ctypes"]:
    cones.append(clarabel.ZeroConeT(int(d)) if t == 0 else clarabel.NonnegativeConeT(int(d)) if t == 1 else clarabel.PSDTriangleConeT(int(d)))
cones.append(clarabel.ZeroConeT(k))
st = clarabel.DefaultSettings(); st.verbose = os.environ.get("VERB", "0") == "1"
for kk, v in json.loads(str(pr["sopt"])).items(): setattr(st, kk, v)
if os.environ.get("DSM"): st.direct_solve_method = os.environ["DSM"]; st.max_threads = int(os.environ.get("NTH", "4"))
if os.environ.get("STOL"): st.tol_gap_rel = st.tol_feas = float(os.environ["STOL"])
sol = clarabel.DefaultSolver(sp.csc_matrix((n + k, n + k)), q2, A2, b2, cones, st).solve()
x = np.array(sol.x)[:n]; z = np.array(sol.z)[:m]
np.savez(out + ".sol.npz", x=x, z=z, status=str(sol.status))
print("solver status", sol.status, "obj", float(np.dot(q, x)), "%.0fs" % (time.time() - T0), flush=True)
