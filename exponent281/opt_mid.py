"""Scout: large case (doubled interaction) of Litsey's 295 version with intermediate trials.  For each
anchor a in ANCH the D58 main trial is re-fitted with objective N + (1 - a)(sup X + sup Y_a) + a sup R,
Y_a carrying the column field a log(1 + TAU s), R the residual field on G58.  Between anchors the trial is
the convex combination (norm exact, caps by the chord).  Prints the slope requirement on [alpha1, 1]."""
import sys, json, time, os, numpy as np, cvxpy as cp
import qpbase as B
from litdata import load, Seq, Xf, Yf, F1f, GD
TAU = float(sys.argv[1]) if len(sys.argv) > 1 else 0.73
ANCH = [float(x) for x in sys.argv[2].split(',')] if len(sys.argv) > 2 else [51/500, 0.25, 1.0]
t0 = time.time()
Pc, P, Vc, V = load(); B.K = len(Pc)
Bp, Bv = B.basis(P), B.basis(V); tp, tv = B.theta0(Pc, P), B.theta0(Vc, V)
Gp, Gv = B.gram(Bp), B.gram(Bv)
p0, v0 = Seq(Pc, P), Seq(Vc, V)
def xgrid(n):
    th = np.linspace(0, np.pi, n)[1:-1]; x = np.cos(th); e = np.logspace(-9, -1.3, 300)
    x = np.unique(np.concatenate([x, 1 - e, -1 + e, e, -e])); return x[np.abs(x) > 1e-12]
xf = xgrid(60000); sf = xf[(xf > 0) & (xf < 1)]; rf = xf[(xf <= -19501e-5) | (xf >= 98749e-6)]
Dp = 1/np.maximum(np.abs(B.Tfeat(Bp, xf[::20])).max(0), 1e-300)
Dv = 1/np.maximum(np.maximum(np.abs(B.Sfeat(Bv, xf[::20])).max(0), np.abs(B.Tfeat(Bv, sf[::20])).max(0)), 1e-300)
Lp, Lv = B.sqrtpsd(Gp*np.outer(Dp, Dp)), B.sqrtpsd(Gv*np.outer(Dv, Dv)); gp, gv = (Gp@tp)*Dp, (Gv@tv)*Dv
X0 = Xf(p0, v0, xf); Y0 = Yf(v0, sf, 0.0); R0f = F1f(p0, rf)
TPf, SVf, TVf, TPr = B.Tfeat(Bp, xf)*Dp, B.Sfeat(Bv, xf)*Dv, B.Tfeat(Bv, sf)*Dv, B.Tfeat(Bp, rf)*Dp
def fields(dp, dv, a):
    return (X0 - 4*TPf@dp - SVf@dv, Y0 + a*np.log1p(TAU*sf) + 2*TVf@dv, R0f - 2*TPr@dp)
def norm(dp, dv):
    a_, b_ = tp + dp*Dp, tv + dv*Dv; return 2*a_@Gp@a_ + 0.5*b_@Gv@b_
def fit(a):
    fn = 'mid_a%.4f_z%g.json' % (a, TAU)
    if os.path.exists(fn):
        d = json.load(open(fn)); return np.array(d['dp']), np.array(d['dv'])
    xi = np.arange(0, len(xf), 15); si = np.arange(0, len(sf), 15); ri = np.arange(0, len(rf), 15)
    for it in range(4):
        dp, dv = cp.Variable(len(Bp)), cp.Variable(len(Bv)); tX, tY, tR = cp.Variable(), cp.Variable(), cp.Variable()
        obj = 2*(2*gp@dp + cp.sum_squares(Lp@dp)) + 0.5*(2*gv@dv + cp.sum_squares(Lv@dv)) + (1 - a)*(tX + tY) + a*tR
        cons = [X0[xi] - 4*TPf[xi]@dp - SVf[xi]@dv <= tX, Y0[si] + a*np.log1p(TAU*sf[si]) + 2*TVf[si]@dv <= tY,
                R0f[ri] - 2*TPr[ri]@dp <= tR, cp.abs(dp) <= 0.1, cp.abs(dv) <= 0.1]
        pr = cp.Problem(cp.Minimize(obj), cons); pr.solve(solver=cp.CLARABEL)
        X, Y, R = fields(dp.value, dv.value, a)
        print('a %.4f it %d %s N %.6f X %.6f Y %.6f R %.6f  obj %.6f (%.0fs)' % (a, it, pr.status, norm(dp.value, dv.value), X.max(), Y.max(), R.max(),
              norm(dp.value, dv.value) + (1-a)*(X.max()+Y.max()) + a*R.max(), time.time()-t0), flush=True)
        if X.max() - tX.value < 1e-7 and Y.max() - tY.value < 1e-7 and R.max() - tR.value < 1e-7: break
        def newpts(val, lev): return np.where((val[1:-1] >= val[:-2]) & (val[1:-1] >= val[2:]) & (val[1:-1] > lev - 1e-4))[0] + 1
        xi = np.unique(np.concatenate([xi, newpts(X, tX.value)])); si = np.unique(np.concatenate([si, newpts(Y, tY.value)])); ri = np.unique(np.concatenate([ri, newpts(R, tR.value)]))
        json.dump(dict(a=a, tau=TAU, dp=list(dp.value), dv=list(dv.value)), open(fn, 'w'))
    return dp.value, dv.value
def u1coef(dp):
    th = tp + dp*Dp; u = th[0]
    for j, b in enumerate(Bp[B.K:], start=B.K): u += (b[2]*b[1]).real*th[j]
    return u
yy = np.linspace(1e-6, 1, 200001)
def nearcap(dp): return (-(53/58)*np.log1p(yy*yy) + (47/58)*np.log(yy) - u1coef(dp)*yy).max()
L = np.log(2); c07, c26 = 41/58, 76/29; T296 = 563964709/250000000 + 57783/2500/58**2
anch = []
for a in ANCH:
    dp, dv = fit(a); X, Y, R = fields(dp, dv, a)
    nc = nearcap(dp); anch.append((a, dp, dv, X.max() + Y.max(), R.max(), nc))
    print('anchor %.4f: N %.6f F %.6f R %.6f near %.6f (u_1 %.6f)' % (a, norm(dp, dv), anch[-1][3], anch[-1][4], nc, u1coef(dp)), flush=True)
def req(al):
    pairs = list(zip(anch[:-1], anch[1:])) or [(anch[0], anch[0])]
    for (a0, p0_, v0_, F0_, R0_, n0_), (a1, p1_, v1_, F1_, R1_, n1_) in pairs:
        if a0 - 1e-12 <= al <= a1 + 1e-12:
            s = 0.0 if a1 == a0 else (al - a0)/(a1 - a0); N = norm((1-s)*p0_ + s*p1_, (1-s)*v0_ + s*v1_)
            F = (1-s)*F0_ + s*F1_; R = (1-s)*R0_ + s*R1_; nc = (1-s)*n0_ + s*n1_
            k = L - R + nc; tt = np.clip(k/(2*L), 0, al); sec = tt*k - tt*tt*L      # second-kind fraction t in [0, alpha]
            return ((-(c07 - .5) + (c26 - 1)*al - al*al)*L + N + (1 - al)*F + al*R + sec + T296 - L/2)/al
als = np.linspace(ANCH[0], ANCH[-1], 2000) if len(ANCH) > 1 else np.array(ANCH); cr = np.array([req(a) for a in als])
print('TAU %g anchors %s: c_large = %.5f at alpha %.4f ; at alpha1 %.5f' % (TAU, ANCH, cr.max(), als[cr.argmax()], cr[0]))
