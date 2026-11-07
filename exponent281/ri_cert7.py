"""Litsey's 295 version (commit 65cfcc2), new Sec. 7 (Route I), design (58,9,3,5,3): certification of the
near case with our column field alpha log(1 + TAU s) at the re-fitted reference pairs of ri_refit.py
(ri_refit_t0.73_g4.json).  No arguments, 1 worker.

For each anchor alpha_j (alpha_0 = 0 is his anchor 0 with his certified values):
  * weights rounded to multiples of 2^-52 (exact doubles); the largest column weight is corrected so that
    both masses equal the same dyadic b_j (the bound holds for any common mass b; the retained mass
    square -3/2 (1 - alpha - b)^2 log 2 <= 0 is dropped);
  * reference intercept anchI_j = -refQuad: enclosure from the certified pair energies (ri_energy_cert.py);
  * free row caps (both signs) and the free column cap with the field alpha_j log(1 + TAU s): certified
    covers (ri_cert.py: Taylor bounds with explicit second-derivative bounds, quasi-convex near cells,
    explicit bound on 0 < |x| <= 1e-6), target = floating-point maximum + 1e-5, raised by 1e-5 on failure.
Between anchors the pair is the convex combination: anchI exactly by f((1-t)u + t v) = (1-t) f(u) + t f(v)
- t(1-t) f(v - u) with an enclosure of f(v - u); caps by the chord (fields affine in the pair, the field
term interpolates exactly).  Budget (CompletedGasTangent.capBudget, his constants): gasI <= 2.367346 -
anchI_0, markCap <= -0.976, T296.  The near slope c_near is the smallest c with budget <= -T296 + log 2 / 2
+ c alpha on (0, 51/500] (exact quadratics on each interval, interval coefficients).
Output: ri_cert7.log, ri_cert7_results.json (read by certify_check295.py).  Restartable per anchor.
Expected duration: 15-30 minutes."""
import os, sys, time, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
import numpy as np
from fractions import Fraction as Fr
from mpmath import iv, mpf
import ri_data as D, ri_fields as F, ri_cert as RC, ri_energy_cert as EC
iv.dps = 30
TAU = Fr(73, 100)
SRC = 'ri_refit_t0.73_g4.json'
OUT = 'ri_cert7_results.json'
LOG = open('ri_cert7.log', 'a')
t0 = time.time()
def say(*a):
    s = time.strftime('%H:%M:%S ') + ' '.join(str(x) for x in a); print(s, flush=True); LOG.write(s + '\n'); LOG.flush()
R0, C0 = D.cells('row', 0), D.cells('col', 0); nR = len(R0[0])
if not os.path.exists('ri_emats_cert.npz'): EC.build()
E = dict(np.load('ri_emats_cert.npz'))
def dyadic(w):
    q = np.round(np.maximum(w, 0) * 2.0 ** 52) / 2.0 ** 52
    wR, wC = q[:nR].copy(), q[nR:].copy()
    sR = sum(Fr(x) for x in wR); sC = sum(Fr(x) for x in wC)
    k = int(np.argmax(wC)); wC[k] = float(Fr(wC[k]) + sR - sC)
    assert Fr(wC[k]) == Fr(q[nR + k]) + sR - sC and sum(Fr(x) for x in wC) == sR
    return wR, wC, sR
def rowcap(B, sign, T0):
    T = T0
    for k in range(20):
        a, b = (1e-6, 1.0) if sign > 0 else (-1.0, -1e-6)
        ok, n, worst, fl = RC.cover(B.bound, a, b, T, breaks=list(sign * F.RAD), geometric=(1e-6, 1e-2) if sign > 0 else None)
        if ok: return T, n
        say('   row%s: target %.7f fails at %s, raised' % ('+' if sign > 0 else '-', T, fl[:1])); T += 1e-5
    raise RuntimeError('row cap')
def colcap(B, T0):
    T = T0
    for k in range(20):
        ok, n, worst, fl = RC.cover(B.bound, 0.0, 1.0, T)
        if ok: return T, n
        say('   col: target %.7f fails at %s, raised' % (T, fl[:1])); T += 1e-5
    raise RuntimeError('col cap')
res = json.load(open(OUT)) if os.path.exists(OUT) else {}
src = json.load(open(SRC))['anchors']
alphas = sorted(src, key=float)
say('ri_cert7: %d anchors from %s' % (len(alphas), SRC))
A0lo, A0hi = EC.anchI(E, R0[2], C0[2])
say('anchor 0 (his): anchI in [%.10f, %.10f]' % (A0lo, A0hi))
for key in alphas:
    if key in res: say('anchor %s: done (caps %.7f %.7f %.7f)' % (key, res[key]['row+'], res[key]['row-'], res[key]['col'])); continue
    al = Fr(key).limit_denominator(100000)
    w = np.array(src[key]['w']); wR, wC, b = dyadic(w)
    R = (R0[0], R0[1], wR); C = (C0[0], C0[1], wC)
    lo, hi = EC.anchI(E, wR, wC)
    pos, neg = F.xgrid(4000); s = np.linspace(1e-7, 1 - 1e-9, 40001)
    fr = {1: F.rowfield(pos, R, C, 1).max(), -1: F.rowfield(neg, R, C, -1).max()}
    fc = (F.colfield(s, R, C) + float(al) * np.log1p(float(TAU) * s)).max()
    out = dict(alpha=str(al), b=str(b), anchI_lo=lo, anchI_hi=hi, wR=[float(x) for x in wR], wC=[float(x) for x in wC])
    for sg in (1, -1):
        B = RC.RowBound(sg, R, C); tl = B.tail0(1e-6)
        T, n = rowcap(B, sg, fr[sg] + 1e-5); assert tl <= T
        out['row+' if sg > 0 else 'row-'] = T
        say('anchor %s: row%s cap %.7f (float %.7f, %d cells, tail %.3f)  (%.0fs)' % (key, '+' if sg > 0 else '-', T, fr[sg], n, tl, time.time() - t0))
    Bc = RC.ColBound(R, C, float(al), float(TAU)); T, n = colcap(Bc, fc + 1e-5); out['col'] = T
    say('anchor %s: col cap %.7f (float %.7f, %d cells); anchI in [%.9f, %.9f]  (%.0fs)' % (key, T, fc, n, lo, hi, time.time() - t0))
    res[key] = out; json.dump(res, open(OUT, 'w'))
# ---- the near requirement
L = iv.log(iv.mpf(2)); I = lambda x: iv.mpf(x.numerator) / x.denominator if isinstance(x, Fr) else iv.mpf(x)
T296 = I(Fr(563964709, 250000000) + Fr(57783, 2500) / 58**2)
gasI = I(Fr(2367346, 1000000)) - iv.mpf(A0lo)
M = I(Fr(-976, 1000))
an = [(Fr(0), R0[2], C0[2], iv.mpf([A0lo, A0hi]), I(Fr(-5526387, 1000000)))]
for key in alphas:
    o = res[key]
    an.append((Fr(o['alpha']), np.array(o['wR']), np.array(o['wC']), iv.mpf([o['anchI_lo'], o['anchI_hi']]),
               iv.mpf(max(o['row+'], o['row-'])) + iv.mpf(o['col'])))
def coeffs(i):
    (a0, R_, C_, A_, S_), (a1, R1, C1, A1, S1) = an[i], an[i + 1]
    ql, qh = EC.anchI(E, R1 - R_, C1 - C_); q = iv.mpf([ql, qh])
    h = I(a1 - a0); s0, s1 = -I(a0) / h, 1 / h                     # t = s0 + s1 alpha
    # anchI(t) = A_ + t (A1 - A_ - q) + t^2 q ;  S(t) = S_ + t (S1 - S_)
    k1, k2 = A1 - A_ - q, q
    P0 = A_ + k1 * s0 + k2 * s0 * s0; P1 = k1 * s1 + 2 * k2 * s0 * s1; P2 = k2 * s1 * s1
    f0, f1 = S_ + (S1 - S_) * s0, (S1 - S_) * s1
    c0 = P0 + gasI + f0 + L * (I(Fr(75, 58)) + I(Fr(1, 2))) + T296 - L / 2
    c1 = P1 + f1 - f0 + M + L * (-I(Fr(75, 58)) - 1 + I(Fr(53, 58)))
    c2 = P2 - f1 + L / 2
    return c0, c1, c2
def qmax(A0, A1, A2, lo, hi):
    vals = [float((A0 + A1 * I(t) + A2 * I(t) ** 2).b) for t in (lo, hi)]
    if A2.b < 0:
        v = -A1 / (2 * A2)
        if float(v.b) >= float(lo) and float(v.a) <= float(hi): vals.append(float((A0 - A1 * A1 / (4 * A2)).b))
    elif A2.a < 0 < A2.b:
        J = iv.mpf([float(lo), float(hi)]); vals.append(float((A0 + A1 * J + A2 * J * J).b))
    return max(vals)
CO = [coeffs(i) for i in range(len(an) - 1)]
say('budget at alpha = 0: %.3e (his: about -4e-7)' % float(CO[0][0].b))
def ok(c, Mp=16):
    for i, (c0, c1, c2) in enumerate(CO):
        a0, a1 = an[i][0], an[i + 1][0]
        for k in range(Mp):
            lo, hi = a0 + (a1 - a0) * Fr(k, Mp), a0 + (a1 - a0) * Fr(k + 1, Mp)
            if qmax(c0, c1 - I(c), c2, lo, hi) > 0: return False
    return True
lo_, hi_ = Fr(3), Fr(5)
assert ok(hi_)
for _ in range(36):
    mid = (lo_ + hi_) / 2
    if ok(mid): hi_ = mid
    else: lo_ = mid
c_near = Fr(int(hi_ * 10**6) + 1, 10**6)
assert ok(c_near)
res['c_near'] = str(c_near); json.dump(res, open(OUT, 'w'))
say('near case CERTIFIED: budget <= -T296 + log2/2 + c alpha on (0, %s] with c_near = %s = %.6f' % (alphas[-1], c_near, float(c_near)))
