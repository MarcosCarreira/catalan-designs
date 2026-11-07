"""Litsey 65cfcc2, Route I source data (RouteI/CapSourceData.lean, read as text): reference row and
column cells at anchors 0 and 1, gas cells; float evaluation of the column field."""
import re, numpy as np
import litsrc
SRC = 'CatalanMeasure/GenD/Signed/RouteI/CapSourceData.lean'
_T = None
def _list(name):
    global _T
    if _T is None: _T = litsrc.read(SRC)
    i = _T.index('def %s : List ℤ := raw_ints%% [' % name); j = _T.index(']', i)
    return [int(s) for s in re.findall(r'-?\d+', _T[_T.index('[', i) + 1:j])]
def cells(kind, a):
    A, B, P = (np.array(_list('%s%d%s' % (kind, a, x)), dtype=float) for x in 'ABP')
    m = 1.0 if a == 0 else 49 / 50
    return A / 1e12, B / 1e12, m * P / P.sum()
def F(u):
    u = np.asarray(u, float); au = np.abs(u)
    return np.where(au > 0, u * np.log(np.where(au > 0, au, 1)) - u, 0.0)
def potmat(c, y):
    """matrix (points x cells) of the average of log|y - t| over each cell, stable for thin cells"""
    lo, hi = c[0][None, :], c[1][None, :]; y = np.asarray(y, float)[:, None]
    h = hi - lo; m = (lo + hi) / 2; d = y - m
    with np.errstate(divide='ignore', invalid='ignore'):
        far = h < 1e-4 * np.abs(d)
        v_far = np.log(np.abs(d)) - h * h / (24 * d * d)
        v_near = (F(y - lo) - F(y - hi)) / h
    return np.where(far, v_far, v_near)
def pot(c, y):
    """sum over cells of mass-weighted average of log|y - t| over [lo, hi]"""
    y = np.asarray(y, float); sh = y.shape
    return (potmat(c, y.ravel()) * c[2][None, :]).sum(1).reshape(sh)
def physX(Y):
    Y = np.asarray(Y, float); s = np.sqrt(np.maximum(Y * Y - 4, 0))
    return np.where(Y >= 0, 2 / (Y + s), -2 / (-Y + s))
def LR(c, n=64):
    """int log|X| dR by Gauss-Legendre per cell"""
    lo, hi, w = c; g, gw = np.polynomial.legendre.leggauss(n)
    Y = (lo[:, None] + hi[:, None]) / 2 + (hi - lo)[:, None] / 2 * g[None, :]
    return (w * (np.log(np.abs(physX(Y))) * gw[None, :]).sum(1) / 2).sum()
def colfield(a, s):
    R, C = cells('row', a), cells('col', a)
    return -LR(R) + 2 * pot(C, s) - pot(R, 2 * s) + 9 / 58 * np.log(s) + 3 / 58 * np.log1p(-s)
