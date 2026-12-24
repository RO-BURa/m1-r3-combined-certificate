import pickle, sys, numpy as np, collections
import build_exact as BE
m = pickle.load(open(sys.argv[1], 'rb'))
S = BE.System(m['R'], K=m['K'], L=m['L'], rows=BE.wong_rows('sharp.json'), rho_bands=BE.rho_float, sos=m.get('SOS', 0),
              sosall=str(m.get('SOSALL', '0')) == '1', sostypes=m.get('SOSTYPES') or None, jbridge=str(m.get('JBRIDGE', '0')) == '1',
              soslo=int(m.get('SOSLO', 0)), lb=int(m.get('LB', 0)), sossel=m.get('SOSSEL'))
C = S.build()
rr = collections.defaultdict(float); cnt = collections.Counter()
for ci, y in m['eq']:
    tag = C[ci][-1]
    if tag[0] == 'reroot': rr[tag[1:]] += abs(y)
    cnt[tag[0]] += 1
tot = collections.Counter(c[-1][0] for c in C if c[0] == 'eq')
print('eq counts with dual', dict(cnt)); print('eq totals', dict(tot))
v = sorted(rr.values(), reverse=True); print('reroot triples', len(v), 'with dual>1e-6', sum(x > 1e-6 for x in v), 'top', np.round(v[:10], 4), 'sum', sum(v))
print('points', S.npoint)
le = collections.Counter(C[ci][-1][0] for ci, sg, y in m['le'] if y > 1e-9); print('le active', dict(le))
pickle.dump(rr, open(sys.argv[1] + '.rr', 'wb'))
