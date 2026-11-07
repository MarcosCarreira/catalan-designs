"""Litsey 65cfcc2, new Sec. 7 (Route I), design (58,9,3,5,3): re-fit of the reference pair (R, C) with our
column field alpha log(1 + TAU s), and the slope requirement of the near case.  Floating point (a scout for
the certificate, not a certificate).  No arguments.

His anchor-0 cells are kept; their weights are rescaled in groups of GS consecutive cells
(w = w0 * (b + group factor), w >= 0), masses b = 1 - alpha (any admissible pair gives a valid bound, so a
restricted family is allowed).  At each alpha in ALPHAS: convex QP with cutting planes (cvxpy, Clarabel),
objective -refQuad + (1 - alpha)(row cap + column cap), column cap with the field.  Between consecutive
anchors (alpha = 0 is his anchor 0 with his certified caps) the pair is the convex combination: intercept
exact, caps by the chord, mass square zero.  Budget as in CompletedGasTangent.capBudget.  Our anchors' caps
get the certification margin of his anchor-0 caps (scout convention).
Output: ri_refit.log (screen), ri_refit_t<TAU>_g<GS>.json.  Expected duration: 10-20 minutes."""
import os, sys, time, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
import numpy as np, cvxpy as cp
import ri_data as D, ri_fields as F, ri_energy as RE
TAU = 0.73
ALPHAS = [0.0025, 0.005, 0.0075, 0.01, 0.0125, 0.015, 0.0175, 0.02, 0.025, 0.035, 0.05, 0.075, 51 / 500]
GS = 4
_LOG = open(os.path.join(HERE, 'ri_refit.log'), 'a')
_print = print
def print(*a, **k):
    s = ' '.join(str(x) for x in a); _print(s, flush=True); _LOG.write(time.strftime('%H:%M:%S ') + s + '\n'); _LOG.flush()
t0 = time.time(); L2 = np.log(2)
R0, C0 = D.cells('row', 0), D.cells('col', 0); nR, nC = len(R0[0]), len(C0[0])
if not os.path.exists('emats0.npz'):
    _a, _ = RE.Emat(R0, R0); _b, _ = RE.Emat(R0, F.dil2(C0)); _c, _ = RE.Emat(C0, C0)
    np.savez('emats0.npz', ERR=_a, ERC=_b, ECC=_c)
_E = np.load('emats0.npz'); ERR, ECC, ERC = _E['ERR'], _E['ECC'], _E['ERC']
H = np.block([[-ERR / 2, ERC / 2], [ERC.T / 2, -ECC]]); w0 = np.concatenate([R0[2], C0[2]])
anchI = lambda w: w @ H @ w
def Lvec(c):
    lo, hi = c[0], c[1]; Y = (lo[:, None] + hi[:, None]) / 2 + (hi - lo)[:, None] / 2 * F.GL_X[None, :]
    return (np.log(np.abs(D.physX(Y))) * F.GL_W[None, :]).sum(1) / 2
LR = Lvec(R0); EMPTY = (np.zeros(0),) * 3
pos, neg = F.xgrid(3000); xf = np.concatenate([pos, neg])
sf = np.unique(np.concatenate([np.linspace(1e-6, 1 - 1e-8, 20001), np.logspace(-9, -2, 300), 1 - np.logspace(-9, -2, 300)]))
RB = np.concatenate([F.rowfield(pos, EMPTY, EMPTY, 1), F.rowfield(neg, EMPTY, EMPTY, -1)]); YX = xf + 1 / xf
RF = np.hstack([LR[None, :] + D.potmat(R0, YX), -D.potmat(F.dil2(C0), YX)])
CB = 9 / 58 * np.log(sf) + 3 / 58 * np.log1p(-sf); CF = np.hstack([-LR[None, :] - D.potmat(R0, 2 * sf), 2 * D.potmat(C0, sf)])
# groups: sort cells by position within rows and within columns
def groups(c, off):
    o = np.argsort((c[0] + c[1]) / 2); g = np.zeros(len(o), int); g[o] = np.arange(len(o)) // GS; return g + off
gR = groups(R0, 0); gC = groups(C0, gR.max() + 1); g = np.concatenate([gR, gC]); nG = g.max() + 1
G = np.zeros((nR + nC, nG)); G[np.arange(nR + nC), g] = 1
W = w0[:, None] * G                               # w = b w0 + W z
mR = W[:nR].sum(0); mC = W[nR:].sum(0)            # mass functionals
A = np.vstack([mR, mC]); _, _, Vt = np.linalg.svd(A); N2 = Vt[2:].T     # z = N2 y keeps both masses
M = W @ N2; Q = M.T @ H @ M; ev, U = np.linalg.eigh((Q + Q.T) / 2); Lq = (U * np.sqrt(np.clip(ev, 0, None))).T
print('groups %d, variables %d, smallest eigenvalue %.2e  (%.0fs)' % (nG, M.shape[1], ev.min(), time.time() - t0), flush=True)
out = {}
for AA in ALPHAS:
    b = 1 - AA; wb = b * w0; gq = 2 * M.T @ H @ wb
    xi = np.arange(0, len(xf), 10); si = np.arange(0, len(sf), 10)
    for it in range(10):
        y = cp.Variable(M.shape[1]); tX, tY = cp.Variable(), cp.Variable(); w = wb + M @ y
        obj = cp.sum_squares(Lq @ y) + gq @ y + (1 - AA) * (tX + tY)
        cons = [RB[xi] + RF[xi] @ w <= tX, CB[si] + AA * np.log1p(TAU * sf[si]) + CF[si] @ w <= tY, w >= 0]
        pr = cp.Problem(cp.Minimize(obj), cons); pr.solve(solver=cp.CLARABEL)
        wv = np.maximum(wb + M @ y.value, 0); rv = RB + RF @ wv; cv = CB + AA * np.log1p(TAU * sf) + CF @ wv
        J = anchI(wv) + (1 - AA) * (rv.max() + cv.max())
        print('alpha %.4f it %d %s anchI %.6f row %.6f col %.6f J %.6f (%.0fs)' % (AA, it, pr.status, anchI(wv), rv.max(), cv.max(), J, time.time() - t0), flush=True)
        if rv.max() - tX.value < 1e-7 and cv.max() - tY.value < 1e-7: break
        def newpts(val, lev): return np.where((val[1:-1] >= val[:-2]) & (val[1:-1] >= val[2:]) & (val[1:-1] > lev - 1e-5))[0] + 1
        xi = np.unique(np.concatenate([xi, newpts(rv, tX.value), [rv.argmax()]])); si = np.unique(np.concatenate([si, newpts(cv, tY.value), [cv.argmax()]]))
    out[AA] = dict(J=J, w=list(wv), row=rv.max(), col=cv.max(), anchI=anchI(wv))
    json.dump(dict(tau=TAU, GS=GS, anchors={str(k): v for k, v in out.items()}), open('ri_refit_t%g_g%d.json' % (TAU, GS), 'w'))
# requirement: anchor 0 (his certified) and the scouted anchors
r0, c0 = (RB + RF @ w0).max(), (CB + CF @ w0).max()
T296 = 563964709 / 250000000 + 57783 / 2500 / 58**2; S0 = -5526387 / 1e6; I_his = 2367346 / 1e6; Mk = -0.976
gasI = I_his - anchI(w0); marg = S0 - (r0 + c0)
anc = [(0.0, w0, S0)] + [(a, np.array(out[a]['w']), out[a]['row'] + out[a]['col'] + marg) for a in ALPHAS]
def budget(al):
    for (a0, wa, Sa), (a1, wb_, Sb) in zip(anc[:-1], anc[1:]):
        if a0 <= al <= a1 + 1e-15:
            t = (al - a0) / (a1 - a0); w = (1 - t) * wa + t * wb_; S = (1 - t) * Sa + t * Sb
            return anchI(w) + gasI + (1 - al) * S + al * Mk + L2 * (75/58 * (1 - al) + (1 - al)**2 / 2 + 53/58 * al) + T296 - L2 / 2
for a0, a1 in zip([0.0] + ALPHAS[:-1], ALPHAS):
    als = np.linspace(a0, a1, 101)[1:]; cr = [budget(a) / a for a in als]
    print('tau %g GS %d: alpha in [%.4f, %.4f]: requirement max %.5f (at %.4f), end %.5f' % (TAU, GS, a0, a1, max(cr), als[int(np.argmax(cr))], cr[-1]), flush=True)
allr = [budget(a) / a for a in np.linspace(1e-5, ALPHAS[-1], 4000)]
json.dump(dict(tau=TAU, GS=GS, c_near=max(allr), anchors={str(k): v for k, v in out.items()}), open('ri_refit_t%g_g%d.json' % (TAU, GS), 'w'))
print('near case, TAU %g: c_near = %.5f  (Litsey without the field: 3.5943; his references with the field: %.5f)' % (TAU, max(allr), 3.594322 + np.log1p(TAU)))
