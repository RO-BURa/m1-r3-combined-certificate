"""mksel.py MULT.pkl OUT.json FRAC -- pairs whose SOS-block duals carry all but FRAC of the total trace, per type (U, Lo),
plus every pair above a small floor. System parameters are read from the pkl. Written with AI Assistant."""
import pickle, json, sys, numpy as np
import build_exact as BE
m = pickle.load(open(sys.argv[1], 'rb')); frac = float(sys.argv[3])
S = BE.System(m['R'], K=m['K'], L=m['L'], rows=BE.wong_rows('sharp.json'), rho_bands=BE.rho_float, sos=m.get('SOS', 0),
              sosall=str(m.get('SOSALL', '0')) == '1', sostypes=m.get('SOSTYPES') or None, jbridge=str(m.get('JBRIDGE', '0')) == '1',
              soslo=int(m.get('SOSLO', 0)), lb=int(m.get('LB', 0)), sossel=m.get('SOSSEL'))
C = S.build(); tr = {}
for ci, Z in m['psd']:
    tag = C[ci][-1]
    if tag[0] in ('sosU', 'sosLo'):
        k = (tag[0][3:], tag[2], tag[3]); tr[k] = tr.get(k, 0.0) + float(np.trace(np.array(Z)))
out = {}
for typ in ('U', 'Lo'):
    v = sorted([(x, k) for k, x in tr.items() if k[0] == typ], reverse=True); tot = sum(x for x, _ in v); cum = 0; sel = []
    for x, k in v:
        if cum < (1 - frac) * tot or x > float(sys.argv[4] if len(sys.argv) > 4 else 1e-4) * v[0][0]: sel.append([k[1], k[2]]); cum += x
    out[typ] = sel; print(typ, len(sel), 'of', len(v))
json.dump(out, open(sys.argv[2], 'w'))
