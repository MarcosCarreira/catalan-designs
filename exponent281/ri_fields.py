"""Scout (floating point): Litsey's Route I fields (RouteI/CapFields.lean, data CapSourceData.lean, commit
65cfcc2) for an arbitrary reference pair (R, C).  Cells are (lo, hi, w) arrays in the Y = x + 1/x
coordinate (rows) and in s (columns).  Gas, auxiliary measures and kappa are his, fixed."""
import numpy as np
import ri_data as D
L2 = np.log(2.0)
GL_X, GL_W = np.polynomial.legendre.leggauss(64)
def gas(sign):
    lo, hi, w = D.cells('row', 0)
    k = lo >= 0 if sign > 0 else lo < 0
    return lo[k], hi[k], w[k]
GP, GN = gas(1), gas(-1)
KAPPA = {1: 29557 / 200000, -1: 5489 / 100000}
EPS = 27 / 250; Q = np.exp(-EPS / 2); RR = Q * Q
NORM = (1 + 4 * RR + RR * RR) / (1 - RR) ** 2
STR = 3 * (1 + RR) / (2 * (1 - RR) * NORM); CURV = 1 / (2 * NORM)
SIG = np.array(D._list('sigN'), float) / 1e17; RAD = np.exp(-SIG)
def aux(sign):
    nm = 'pa' if sign > 0 else 'na'
    I, J, P = (np.array(D._list(nm + x), float) for x in 'IJP')
    g = (1 - GP[2].sum()) if sign > 0 else (53 / 58 - GN[2].sum())
    return I.astype(int), np.pi * J / 93, g * P / P.sum()
AUX = {1: aux(1), -1: aux(-1)}
def kser(z, phase):
    """sum_k coef_k z^k cos(k phase), coef_k = -q^k (1 + A k + B k^2)/k, closed form"""
    w = Q * z * np.exp(1j * phase)
    return -np.real(-np.log(1 - w) + STR * w / (1 - w) + CURV * w / (1 - w) ** 2)
def radialA(sign, x):
    I, ph, w = AUX[sign]; r = RAD[I][None, :]; xx = np.asarray(x, float)[:, None]
    ax = np.abs(xx); psi = np.where(r < ax, r / np.where(xx == 0, 1, xx), xx / r)
    v = np.log(np.maximum(ax, r)) + kser(psi, ph[None, :])
    if sign < 0: v = v + kser(r * xx, ph[None, :])
    return (w[None, :] * v).sum(1)
def phys(c, f):
    lo, hi, w = c; Y = (lo[:, None] + hi[:, None]) / 2 + (hi - lo)[:, None] / 2 * GL_X[None, :]
    return (w * (f(D.physX(Y)) * GL_W[None, :]).sum(1) / 2).sum()
# reflection polynomial R900 + Eref900 of the positive gas
_mk = None
def R900(x):
    global _mk
    if _mk is None:
        lo, hi, w = GP; Y = (lo[:, None] + hi[:, None]) / 2 + (hi - lo)[:, None] / 2 * GL_X[None, :]
        X = D.physX(Y); W = (w[:, None] * GL_W[None, :] / 2).ravel(); X = X.ravel()
        _mk = np.array([(W * X ** k).sum() for k in range(1, 901)])
        prim = lambda u: u ** 900 / 900 + u ** 901 / 901
        _R900_E = (w / (hi - lo) * (prim(D.physX(lo)) - prim(D.physX(hi))) / 901).sum()
        _mk = (_mk, _R900_E)
    m, E = _mk; x = np.asarray(x, float); out = np.zeros_like(x); p = np.ones_like(x)
    for k in range(1, 901):
        p = p * x; out += m[k - 1] * p / k
    return out + E
def pot(c, y): return D.pot(c, y)
def dil2(c): return (2 * c[0], 2 * c[1], c[2])
def rowfield(x, R, C, sign):
    """free row field at x (sign = sign of x), reference pair (R, C)"""
    x = np.asarray(x, float); G = GP if sign > 0 else GN; Y = x + 1 / x
    v = (phys(R, lambda u: np.log(np.abs(u))) + phys(G, lambda u: np.log(np.abs(u))) - KAPPA[sign]
         + pot(G, Y) + pot(R, Y) - pot(dil2(C), Y)
         + (G[2].sum() + 11 / 29) * np.log(np.abs(x)) - 39 / 29 * np.log1p(x * x) + 3 / 29 * np.log1p(-x)
         + radialA(sign, x))
    if sign > 0: v = v + R900(x)
    return v
def colfield(s, R, C):
    return -phys(R, lambda u: np.log(np.abs(u))) + 2 * pot(C, s) - pot(R, 2 * s) + 9 / 58 * np.log(s) + 3 / 58 * np.log1p(-s)
def Hfun(u):
    au = np.abs(u); return np.where(au > 0, u * u * np.log(np.where(au > 0, au, 1)) / 2 - 0.75 * u * u, 0.0)
def energy(A, B):
    """iint log|y - y'| dA dB for cell lists"""
    a1, b1, w1 = (z[:, None] for z in A); a2, b2, w2 = (z[None, :] for z in B)
    I = -(Hfun(b1 - b2) - Hfun(b1 - a2) - Hfun(a1 - b2) + Hfun(a1 - a2))
    return (w1 * w2 * I / ((b1 - a1) * (b2 - a2))).sum()
def refquad(R, C): return energy(R, R) / 2 + energy(C, C) - energy(R, dil2(C))
def xgrid(n=4000):
    e = np.logspace(-9, -0.3, n)
    pos = np.unique(np.concatenate([e, 1 - e, np.linspace(0.001, 0.999, n)])); pos = pos[(pos > 0) & (pos < 1)]
    neg = -np.unique(np.concatenate([e, 1 - e, np.linspace(0.001, 0.999, n), [1.0]])); neg = neg[(neg < 0) & (neg >= -1)]
    return pos, neg
