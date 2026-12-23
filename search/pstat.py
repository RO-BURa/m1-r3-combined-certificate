"""pstat.py MULT.pkl -- dual trace of PSD blocks grouped by tag (bridge per l, mode per l, ...).  Written with AI Assistant."""
import pickle, sys, numpy as np, collections
import build_exact as BE
m = pickle.load(open(sys.argv[1], 'rb'))
S = BE.System(m['R'], K=m['K'], L=m['L'], rows=BE.wong_rows('sharp.json'), rho_bands=BE.rho_float, sos=m.get('SOS', 0),
              sosall=str(m.get('SOSALL', '0')) == '1', sostypes=m.get('SOSTYPES') or None, jbridge=str(m.get('JBRIDGE', '0')) == '1',
              soslo=int(m.get('SOSLO', 0)), lb=int(m.get('LB', 0)), sossel=m.get('SOSSEL'))
C = S.build(); tr = collections.defaultdict(float)
for ci, Z in m['psd']:
    tag = C[ci][-1]; tr[(tag[0], tag[1]) if tag[0] in ('bridge', 'mode') else (tag[0],)] += float(np.trace(np.array(Z)))
for k in sorted(tr): print(k, '%.3e' % tr[k])
le = collections.defaultdict(float)
for ci, sg, y in m['le']: le[C[ci][-1][0]] += y
eq = collections.defaultdict(float)
for ci, y in m['eq']: eq[C[ci][-1][0]] += abs(y)
print('le', {k: '%.2e' % v for k, v in le.items()}); print('eq', {k: '%.2e' % v for k, v in eq.items()})
