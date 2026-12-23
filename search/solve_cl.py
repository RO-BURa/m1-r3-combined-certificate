"""solve_cl.py OUT -- run Clarabel on the problem saved by search_v4.py (PHASE=build), save x, z.  Written with AI Assistant."""
import sys, json, numpy as np, scipy.sparse as sp, clarabel, time, os
out = sys.argv[1]; T0 = time.time()
A = sp.load_npz(out + ".A.npz").tocsc(); pr = np.load(out + ".prob.npz"); b = pr["b"]; q = pr["q"]
cones = []
for t, d in pr["ctypes"]:
    cones.append(clarabel.ZeroConeT(int(d)) if t == 0 else clarabel.NonnegativeConeT(int(d)) if t == 1 else clarabel.PSDTriangleConeT(int(d)))
st = clarabel.DefaultSettings(); st.verbose = os.environ.get("VERB", "0") == "1"
for k, v in json.loads(str(pr["sopt"])).items(): setattr(st, k, v)
n = A.shape[1]
sol = clarabel.DefaultSolver(sp.csc_matrix((n, n)), q, A, b, cones, st).solve()
np.savez(out + ".sol.npz", x=np.array(sol.x), z=np.array(sol.z), status=str(sol.status))
print("solver status", sol.status, "obj", -float(np.dot(q, np.array(sol.x))) if False else "", "%.0fs" % (time.time() - T0), flush=True)
