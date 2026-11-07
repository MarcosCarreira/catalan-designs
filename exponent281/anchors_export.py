"""Collect the fitted anchors (outputs of opt_mid.py and opt_first_mid.py, tau = 0.73) as physical theta vectors.
Writes anchors295_rebuilt.json and compares it with anchors295.json (the file used by certfields295.py)."""
import json, re, numpy as np
from fractions import Fraction as Fr
import qpbase as B, litsrc
from litdata import load
TAU = 0.73
def xgrid(n):
    th = np.linspace(0, np.pi, n)[1:-1]; x = np.cos(th); e = np.logspace(-9, -1.3, 300)
    x = np.unique(np.concatenate([x, 1 - e, -1 + e, e, -e])); return x[np.abs(x) > 1e-12]
out = dict(tau=TAU, large=[], first=[])
# large case (main trial, Cert590)
Pc, P, Vc, V = load(); B.K = len(Pc)
Bp, Bv = B.basis(P), B.basis(V); tp, tv = B.theta0(Pc, P), B.theta0(Vc, V)
xf = xgrid(60000); sf = xf[(xf > 0) & (xf < 1)]
Dp = 1/np.maximum(np.abs(B.Tfeat(Bp, xf[::20])).max(0), 1e-300)
Dv = 1/np.maximum(np.maximum(np.abs(B.Sfeat(Bv, xf[::20])).max(0), np.abs(B.Tfeat(Bv, sf[::20])).max(0)), 1e-300)
for a in (0.102, 0.3, 1.0):
    d = json.load(open('mid_a%.4f_z%g.json' % (a, TAU)))
    out['large'].append(dict(a=a, thp=list(tp + np.array(d['dp'])*Dp), thv=list(tv + np.array(d['dv'])*Dv)))
# first case (FirstStrongTrial)
txt = litsrc.read('CatalanMeasure/FirstStrongTrial/Data.lean')
def blk(name):
    i = txt.index('def %s :' % name); j = txt.index(':=', i) + 2; k = txt.index('\ndef ', j); return txt[j:k]
ints = lambda s: [int(t) for t in re.findall(r'-?\d+', s)]
def tails(s):
    o = []
    for m in re.finditer(r'⟨([^⟩]*)⟩', s):
        qv = re.findall(r'\((-?\d+(?:\s*/\s*\d+)?) : ℚ\)', m.group(1)); o.append(tuple(Fr(a.replace(' ', '')) for a in qv))
    return o
Pc, P, Vc, V = ints(blk('Pc')), tails(blk('P')), ints(blk('Vc')), tails(blk('V'))
assert all(t[1] == 0 and t[3] == 0 for t in P + V)
B.K = len(Pc); Bp, Bv = B.basis(P), B.basis(V)
tp = 2*np.array(list(np.array(Pc)/1e8) + [float(t[2]) for t in P]); tv = np.array(list(np.array(Vc)/1e8) + [float(t[2]) for t in V])
xf = xgrid(40000); sf = xf[(xf > 0) & (xf < 1)]
Dp = 1/np.maximum(np.abs(B.Tfeat(Bp, xf[::20])).max(0), 1e-300)
Dv = 1/np.maximum(np.maximum(np.abs(B.Sfeat(Bv, xf[::20])).max(0), np.abs(B.Tfeat(Bv, sf[::20])).max(0)), 1e-300)
for a in (0.1, 0.2, 0.3, 0.45, 0.7, 1.0):
    d = json.load(open('fmid_a%.4f_z%g.json' % (a, TAU)))
    out['first'].append(dict(a=a, thp=list(tp + np.array(d['dp'])*Dp), thv=list(tv + np.array(d['dv'])*Dv)))
json.dump(out, open('anchors295_rebuilt.json', 'w'))
import os
if os.path.exists('anchors295.json'):
    a = json.load(open('anchors295.json'))
    d = max(np.abs(np.array(x[t]) - np.array(y[t])).max() for k in ('large', 'first') for x, y in zip(a[k], out[k]) for t in ('thp', 'thv'))
    print('largest difference from anchors295.json: %.1e (floating-point level; the certified data is anchors295.json)' % d)
print('large', [x['a'] for x in out['large']], 'first', [x['a'] for x in out['first']], len(out['large'][0]['thp']), len(out['first'][0]['thp']))
