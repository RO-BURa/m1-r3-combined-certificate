"""bstat.py MULT.pkl -- dual mass of Bernstein rows per (type, pair), and SOS trace per pair.  Written with AI Assistant."""
import pickle, json, sys, numpy as np
import build_exact as BE
m = pickle.load(open(sys.argv[1], 'rb'))
S = BE.System(m['R'], K=m['K'], L=m['L'], rows=BE.wong_rows('sharp.json'), rho_bands=BE.rho_float, sos=m.get('SOS', 0),
              sosall=str(m.get('SOSALL', '0')) == '1', sostypes=m.get('SOSTYPES') or None, jbridge=str(m.get('JBRIDGE', '0')) == '1',
              soslo=int(m.get('SOSLO', 0)), lb=int(m.get('LB', 0)), sossel=m.get('SOSSEL'))
C = S.build(); b = {}; s = {}
for ci, sg, y in m['le']:
    tag = C[ci][-1]
    if tag[0] in ('U', 'Lo', 'Si', 'Sj', 'V'): k = (tag[0], tag[1], tag[2]); b[k] = b.get(k, 0) + y
for ci, Z in m['psd']:
    tag = C[ci][-1]
    if tag[0] in ('sosU', 'sosLo'): k = (tag[0][3:], tag[2], tag[3]); s[k] = s.get(k, 0) + float(np.trace(np.array(Z)))
for typ in ('U', 'Lo', 'Si', 'Sj', 'V'):
    v = sorted([(x, k) for k, x in b.items() if k[0] == typ], reverse=True)
    print(typ, 'bern pairs', len(v), 'total', sum(x for x, _ in v), 'top', [(round(x, 5), k[1], k[2]) for x, k in v[:8]])
for typ in ('U', 'Lo'):
    v = sorted([(x, k) for k, x in s.items() if k[0] == typ], reverse=True)
    print(typ, 'sos pairs', len(v), 'total', sum(x for x, _ in v), 'min', v[-3:] if v else None)
pickle.dump((b, s), open(sys.argv[1] + '.bstat', 'wb'))
