"""Litsey's 295 version (commit 65cfcc2), design (58,9,3,5,3) with Davis' nodes (paper Sec. 5): certify
   sup_y ( w(y) + 58 (1 - y) log(1/TAU) ) <= W  (no arguments, 1 worker).

w(y) <= max over the keyhole contour Gamma_r of Phi_y(z) = (10 - 58 y) log|z| + 6 log|1 - z| + 53 g_E(z)
(Litsey's keyhole lemma, paper Sec. 5; for r >= 1 the circle alone, same proof), with
g_E = (1/130) arccosh((|P - 1| + |P + 1|)/2) and P Davis' polynomial of degree 130
(Davis/Trimmed130IntegerData.lean, read as text).  The term 58 (1 - y) log(1/TAU) bounds the factor
TAU^-(n-1-k) per replaced column k of  |det Q| <= TAU^(m(m-1)/2) prod_k TAU^-(n-1-k) prod_l (1 + TAU s_l)^m
(dual Cauchy identity; n - 1 - k <= n (1 - y), y = k/n).
Ingredients of the bound:
  * P has 130 real roots in (-1, 1); each is enclosed in a dyadic bracket whose end signs are checked in
    exact integer arithmetic; with the leading coefficient, P = lead * prod (z - root).
  * On an arc of |z| = r with theta in [pi u1, pi u2] (0 <= u1 < u2 <= 1), and for c in a bracket,
    |z - c|^2 = r^2 - 2 r c cos(theta) + c^2 is linear in cos(theta) and convex in c, so its maximum is at
    one of the four corners.  The same holds for |t - c| on a real interval.  Hence
    sup |P| <= |lead| prod_k (max corner distance), and (|P-1| + |P+1|)/2 <= |P| + 1 for complex z,
    = max(|P|, 1) for real z; arccosh is increasing.
  * For fixed z, Phi_y + 58 (1 - y) log(1/TAU) is affine in y, so on a y-cell its maximum is at an end.
Arithmetic: the corner bounds are evaluated in IEEE double precision; every bound has EPS = 1e-9 added,
which exceeds the accumulated rounding error (130 logarithms of numbers in [1e-20, 10], each with
relative error below 1e-15, and the root brackets rounded outward to doubles) by several orders.
Cells: 100 y-cells of width 1/100, one radius per cell (numerical choice, dyadic); arcs and segments are
subdivided until every bound is below W.  Output on screen and in certify_w58.log; certify_w58_results.json.
Expected duration: a few minutes."""
import sys, os, site, time, json, re
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), site.getusersitepackages()]
from fractions import Fraction as Fr
import numpy as np
import litsrc
HERE = os.path.dirname(os.path.abspath(__file__))
TAU = Fr(73, 100)
W = 56.21                                  # target for sup_y (w(y) + 58 (1 - y) log(1/TAU))
NY = 100
EPS = 1e-9
LOG = os.path.join(HERE, 'certify_w58.log')
def say(*a):
    s = time.strftime('%H:%M:%S ') + ' '.join(str(x) for x in a); print(s, flush=True)
    with open(LOG, 'a') as fh: fh.write(s + '\n')

t = litsrc.read('CatalanMeasure/GenD/Signed/Davis/Trimmed130IntegerData.lean')
DEN = int(re.search(r'def coefficientDenominator : ℤ := (\d+)', t).group(1))
i0 = t.index('def integerCoefficients'); A = [int(s) for s in re.findall(r'-?\d+', t[t.index('[', i0): t.index(']', i0)])]
DEG = len(A) - 1
import math
LLEAD = math.log(abs(A[-1])) - math.log(DEN)

def sgn_at(x):
    """sign of P(x) at a rational x = a/b, exact: sum A_i a^i b^(DEG - i)"""
    x = Fr(x); a, b = x.numerator, x.denominator
    v = 0
    for i in range(DEG, -1, -1): v = v * a + A[i] * b ** (DEG - i)
    return (v > 0) - (v < 0)
def brackets():
    import mpmath as mp
    mp.mp.dps = 100
    PC = [mp.mpf(c) / DEN for c in reversed(A)]
    xs = [Fr(-1) + Fr(k, 2 ** 15) for k in range(2 ** 16 + 1)]
    vals = [mp.polyval(PC, mp.mpf(x.numerator) / x.denominator) for x in xs]
    out = []
    for a, b, fa, fb in zip(xs[:-1], xs[1:], vals[:-1], vals[1:]):
        if fa * fb >= 0: continue
        sa, sb = sgn_at(a), sgn_at(b)
        assert sa * sb < 0, 'bracket not confirmed in exact arithmetic'
        for _ in range(48):
            m = (a + b) / 2; sm = sgn_at(m)
            if sm == 0: a = b = m; break
            if sm == sa: a = m
            else: b = m
        out.append((a, b))
    return out

def arc_bounds(r, u1, u2):
    """vector of upper bounds of 6 log|1 - z| + 53 g_E(z) on the arcs theta in [pi u1, pi u2]"""
    co = [np.cos(np.pi * u1)[:, None], np.cos(np.pi * u2)[:, None]]
    d2 = None
    for c in (CL, CH):
        for cc in co:
            v = r * r - 2 * r * c[None, :] * cc + c[None, :] ** 2
            d2 = v if d2 is None else np.maximum(d2, v)
    logM = LLEAD + 0.5 * np.log(d2).sum(1)
    g = np.arccosh(1 + np.exp(logM)) / 130
    l1 = 0.5 * np.log(np.maximum(r * r - 2 * r * co[0][:, 0] + 1, r * r - 2 * r * co[1][:, 0] + 1))
    return 6 * l1 + 53 * g + EPS
def seg_bounds(a, b, sg):
    """vector of upper bounds of 6 log|1 - t| + 53 g_E(t) on t in sg*[a, b] (0 < a < b <= 1)"""
    lo, hi = (a, b) if sg > 0 else (-b, -a)
    d = None
    for x in (lo, hi):
        for c in (CL, CH):
            v = np.abs(x[:, None] - c[None, :])
            d = v if d is None else np.maximum(d, v)
    logM = LLEAD + np.log(d).sum(1)
    g = np.arccosh(np.maximum(np.exp(logM), 1)) / 130
    d1 = np.maximum(np.abs(1 - lo), np.abs(1 - hi))
    return 6 * np.log(d1) + 53 * g + EPS

def cover_circle(r, need):
    """subdivide [0, 1] (theta = pi u) until every arc bound <= need; returns (ok, arcs, max bound)"""
    u = np.linspace(0, 1, 4097); a, b = u[:-1], u[1:]; n = 0; worst = -np.inf
    while len(a):
        B = arc_bounds(r, a, b); n += len(a)
        okm = B <= need
        if okm.any(): worst = max(worst, B[okm].max())
        a, b = a[~okm], b[~okm]
        if len(a) and (b - a).min() < 1e-13: return False, n, B[~okm].max()
        if n > 5e6: return False, n, B[~okm].max()
        m = (a + b) / 2; a, b = np.concatenate([a, m]), np.concatenate([m, b])
    return True, n, worst
def cover_segments(r, ys, Lt):
    """real segments t in [r, 1] and [-1, -r] with the y-dependent terms; bound <= W"""
    n = 0; worst = -np.inf
    for sg in (1, -1):
        u = np.linspace(r, 1, 2049); a, b = u[:-1], u[1:]
        while len(a):
            Bs = seg_bounds(a, b, sg); n += len(a)
            B = np.full(len(a), -np.inf)
            for y in ys:
                for tt in (a, b):
                    B = np.maximum(B, (10 - 58 * y) * np.log(tt) + Bs + 58 * (1 - y) * Lt + EPS)
            okm = B <= W
            if okm.any(): worst = max(worst, B[okm].max())
            a, b = a[~okm], b[~okm]
            if len(a) and (b - a).min() < 1e-13: return False, n, B[~okm].max()
            m = (a + b) / 2; a, b = np.concatenate([a, m]), np.concatenate([m, b])
    return True, n, worst

def gE_point(z):
    z = np.asarray(z, complex)
    P = np.sign(A[-1]) * np.exp(LLEAD + np.log(z[..., None] - RM[None, :]).sum(-1))
    s = np.sqrt(P * P - 1 + 0j); return np.log(np.maximum(np.abs(P + s), np.abs(P - s))) / 130
def profiles(rs):
    th = np.linspace(0, np.pi, 3001); out = {}
    for r in rs:
        z = r * np.exp(1j * th[1:]); cm = (6 * np.log(np.abs(1 - z)) + 53 * gE_point(z)).max()
        segs = []
        if r < 1:
            tt = np.linspace(r, 1 - 1e-9, 1501)
            segs = [(tt, 6 * np.log(1 - tt) + 53 * gE_point(tt + 0j)), (tt, 6 * np.log(1 + tt) + 53 * gE_point(-tt + 0j))]
        out[r] = (cm, segs)
    return out

if __name__ == '__main__':
    os.chdir(HERE); t0 = time.time()
    BR = brackets()
    say('certify_w: %d root brackets (degree %d), width <= %.1e  (%.0fs)' % (len(BR), DEG, max(float(b - a) for a, b in BR), time.time() - t0))
    assert len(BR) == DEG, 'not all roots enclosed'
    CL = np.array([np.nextafter(float(a), -np.inf) for a, b in BR]); CH = np.array([np.nextafter(float(b), np.inf) for a, b in BR])
    RM = (CL + CH) / 2
    Lt = float(np.log(1 / float(TAU))) + 1e-15
    rs = [k / 512 for k in range(150, 717, 2)]                        # radii 0.293 .. 1.40, dyadic
    PR = profiles(rs)
    say('numerical profiles for %d radii  (%.0fs)' % (len(rs), time.time() - t0))
    worst = -np.inf; fails = 0; rows = []
    for k in range(NY):
        ys = (k / NY, (k + 1) / NY)
        best = None
        for r in rs:
            cm, segs = PR[r]; m = -np.inf
            for y in ys:
                v = (10 - 58 * y) * np.log(r) + cm
                for tt, vv in segs: v = max(v, ((10 - 58 * y) * np.log(tt) + vv).max())
                m = max(m, v + 58 * (1 - y) * Lt)
            if best is None or m < best[0]: best = (m, r)
        m, r = best
        yterm = max((10 - 58 * y) * np.log(r) + 58 * (1 - y) * Lt for y in ys) + EPS
        ok1, n1, b1 = cover_circle(r, W - yterm)
        ok2, n2, b2 = cover_segments(r, ys, Lt) if r < 1 else (True, 0, -np.inf)
        cell = max(b1 + yterm, b2); worst = max(worst, cell); fails += (not ok1) + (not ok2)
        rows.append(dict(y=[k / NY, (k + 1) / NY], r=r, ok=bool(ok1 and ok2), bound=float(cell), arcs=int(n1), segs=int(n2)))
        say('y in [%.2f, %.2f]  r = %.6f  numerical %.4f  certified %.4f  ok=%s  (%d arcs, %d segments, %.0fs)' %
            (ys[0], ys[1], r, m, cell, ok1 and ok2, n1, n2, time.time() - t0))
    json.dump(dict(W=repr(W), fails=fails, worst=float(worst), cells=rows), open('certify_w58_results.json', 'w'), indent=1)
    say('sup_y (w(y) + 58 (1-y) log(1/TAU)) <= %.5f ; target W = %s ; GATE_FAILS = %d' % (worst, W, fails))
