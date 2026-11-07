"""Constrained case (Litsey's first trial, FirstStrongTrial/Data.lean) at D58 with the column field
a*log(1+s): re-optimise and evaluate the slope with the two-endpoint inequality at rate U_0.
Usage: opt_first.py a"""
import sys, os, site, re, time, json
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), site.getusersitepackages()]
import numpy as np, cvxpy as cp
from fractions import Fraction as Fr
import qpbase as B
from litdata import Seq
TAU = float(sys.argv[1]) if len(sys.argv) > 1 else 0.73
ANCH = [float(x) for x in sys.argv[2].split(',')] if len(sys.argv) > 2 else [0.2, 1.0]
import litsrc
txt = litsrc.read('CatalanMeasure/FirstStrongTrial/Data.lean')
def blk(name):
    i = txt.index('def %s :' % name); j = txt.index(':=', i) + 2; k = txt.index('\ndef ', j); return txt[j:k]
ints = lambda s: [int(t) for t in re.findall(r'-?\d+', s)]
def tails(s):
    out = []
    for m in re.finditer(r'⟨([^⟩]*)⟩', s):
        qv = re.findall(r'\((-?\d+(?:\s*/\s*\d+)?) : ℚ\)', m.group(1)); out.append(tuple(Fr(a.replace(' ', '')) for a in qv))
    return out
Pc, P, Vc, V = ints(blk('Pc')), tails(blk('P')), ints(blk('Vc')), tails(blk('V'))
LAM = 168493357/1e8
B.K = len(Pc)
t0 = time.time()
Bp, Bv = B.basis(P), B.basis(V)
tp = 2*np.array(list(np.array(Pc)/1e8) + [float(t[2]) for t in P])      # physical p = 2 * stored
tv = np.array(list(np.array(Vc)/1e8) + [float(t[2]) for t in V])
Gp, Gv = B.gram(Bp), B.gram(Bv)
N0 = tp@Gp@tp + 0.5*tv@Gv@tv
def xgrid(n):
    th = np.linspace(0, np.pi, n)[1:-1]; x = np.cos(th); e = np.logspace(-9, -1.3, 300)
    x = np.unique(np.concatenate([x, 1 - e, -1 + e, e, -e])); return x[np.abs(x) > 1e-12]
Wx = lambda x: 11/29*np.log(np.abs(x)) + 3/29*np.log(1-x) - 49/58*np.log(1+x*x) + LAM*(5/29 - 2*x*x/(1+x*x))
Wy = lambda s, a: 9/58*np.log(s) + 3/58*np.log(1-s) + a*np.log1p(TAU*s)
Xf = lambda x, a_, b_: Wx(x) - 2*B.Tfeat(Bp, x)@a_ - B.Sfeat(Bv, x)@b_
Yf = lambda s, b_, a: Wy(s, a) + 2*B.Tfeat(Bv, s)@b_
xf = xgrid(40000); sf = xf[(xf > 0) & (xf < 1)]
X0, Y0 = Xf(xf, tp, tv).max(), Yf(sf, tv, 0).max()
print('first trial: norm %.6f (cap 0.67761)  supX %.6f (cap -1.15854)  supY %.6f (cap -1.32981)' % (N0, X0, Y0), flush=True)
Dp = 1/np.maximum(np.abs(B.Tfeat(Bp, xf[::20])).max(0), 1e-300)
Dv = 1/np.maximum(np.maximum(np.abs(B.Sfeat(Bv, xf[::20])).max(0), np.abs(B.Tfeat(Bv, sf[::20])).max(0)), 1e-300)
Lp, Lv = B.sqrtpsd(Gp*np.outer(Dp, Dp)), B.sqrtpsd(Gv*np.outer(Dv, Dv))
gp, gv = (Gp@tp)*Dp, (Gv@tv)*Dv
TPf, SVf, TVf = B.Tfeat(Bp, xf)*Dp, B.Sfeat(Bv, xf)*Dv, B.Tfeat(Bv, sf)*Dv
X0f, Y0f = Xf(xf, tp, tv), Yf(sf, tv, 0)
def norm(dp, dv):
    a_, b_ = tp + dp*Dp, tv + dv*Dv; return a_@Gp@a_ + 0.5*b_@Gv@b_
def fit(a):
    fn = 'fmid_a%.4f_z%g.json' % (a, TAU)
    if os.path.exists(fn):
        d = json.load(open(fn)); return np.array(d['dp']), np.array(d['dv'])
    xi = np.arange(0, len(xf), 15); si = np.arange(0, len(sf), 15)
    for it in range(4):
        dp, dv = cp.Variable(len(Bp)), cp.Variable(len(Bv)); tX, tY = cp.Variable(), cp.Variable()
        cons = [X0f[xi] - 2*TPf[xi]@dp - SVf[xi]@dv <= tX, Y0f[si] + a*np.log1p(TAU*sf[si]) + 2*TVf[si]@dv <= tY, cp.abs(dp) <= 0.2, cp.abs(dv) <= 0.2]
        obj = 2*gp@dp + cp.sum_squares(Lp@dp) + 0.5*(2*gv@dv + cp.sum_squares(Lv@dv)) + (1 - a)*(tX + tY)
        pr = cp.Problem(cp.Minimize(obj), cons); pr.solve(solver=cp.CLARABEL)
        X, Y = X0f - 2*TPf@dp.value - SVf@dv.value, Y0f + a*np.log1p(TAU*sf) + 2*TVf@dv.value
        print('a %.4f it %d %s N %.6f X %.6f Y %.6f (%.0fs)' % (a, it, pr.status, norm(dp.value, dv.value), X.max(), Y.max(), time.time() - t0), flush=True)
        json.dump(dict(a=a, tau=TAU, dp=list(dp.value), dv=list(dv.value)), open(fn, 'w'))
        if X.max() - tX.value < 1e-7 and Y.max() - tY.value < 1e-7: break
        def newpts(val, lev): return np.where((val[1:-1] >= val[:-2]) & (val[1:-1] >= val[2:]) & (val[1:-1] > lev - 1e-4))[0] + 1
        xi = np.unique(np.concatenate([xi, newpts(X, tX.value)])); si = np.unique(np.concatenate([si, newpts(Y, tY.value)]))
    return dp.value, dv.value
L = np.log(2); a0, a1 = 41/58, 76/29; U0 = 563964709/250000000 + 57783/2500/58**2; Lm = LAM*5/29
n1, F0 = 0.67761, -1.15854 - 1.32981          # his first trial: certified norm and field caps
anch = [(0.0, np.zeros(len(Bp)), np.zeros(len(Bv)), F0, n1)]
for a in ANCH:
    dp, dv = fit(a)
    F = (X0f - 2*TPf@dp - SVf@dv).max() + (Y0f + a*np.log1p(TAU*sf) + 2*TVf@dv).max()
    anch.append((a, dp, dv, F, None)); print('anchor %.4f: N %.6f F %.6f' % (a, norm(dp, dv), F), flush=True)
def req(al):
    for (a0_, p0_, v0_, F0_, n0_), (a1_, p1_, v1_, F1_, _) in zip(anch[:-1], anch[1:]):
        if a0_ - 1e-12 <= al <= a1_ + 1e-12:
            s = (al - a0_)/(a1_ - a0_); dp, dv = (1-s)*p0_ + s*p1_, (1-s)*v0_ + s*v1_
            N = norm(dp, dv) if not (a0_ == 0 and s == 0) else n1
            if a0_ == 0: N = norm(dp, dv) - norm(0*dp, 0*dv) + n1     # his certified norm cap at the base trial
            F = (1-s)*F0_ + s*F1_
            return ((-(a0 - .5) + (a1 - 1)*al - al*al)*L + N + (1 - al)*F + al*Lm + U0 - L/2)/al
als = np.linspace(1e-3, 1, 4000); cr = np.array([req(a) for a in als])
print('first case, TAU %g, anchors %s: c_first = %.5f at alpha %.4f' % (TAU, ANCH, cr.max(), als[cr.argmax()]))
