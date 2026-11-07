"""Enclosures of the pair energies E_ij = (1/(h_i h_j)) iint log|y - y'| of his anchor-0 cells (rows in Y,
columns dilated by 2), as (mid, radius) matrices.  Cell ends are his integers / 10^12 (exact rationals).
Pairs with rho = (h_i + h_j)/(2|m_i - m_j|) <= 1/10: avg log|D + u - v| = log|D| - <e^2>/2 - <e^4>/4 - ...
with e = (u - v)/D, <e^2> = (h_i^2 + h_j^2)/(12 D^2), <e^4> = ((h_i^4 + h_j^4)/80 + h_i^2 h_j^2/24)/D^4; all odd
moments vanish and the remaining terms are negative, of total size <= rho^6/(6 (1 - rho^2)).
Other pairs: the closed form -[H(b1-b2) - H(b1-a2) - H(a1-b2) + H(a1-a2)]/(h_i h_j), H(u) = u^2 log|u|/2 - 3u^2/4,
in mpmath interval arithmetic (40 digits) from the exact rational ends.  Float rounding of the series part
is covered by a relative margin 1e-14."""
import re, numpy as np
from fractions import Fraction as Fr
from mpmath import iv
import ri_data as D
iv.dps = 40
def exact_cells(kind):
    A, B, P = (D._list('%s0%s' % (kind, x)) for x in 'ABP')
    return [Fr(a, 10**12) for a in A], [Fr(b, 10**12) for b in B]
def Q(x): return iv.mpf(x.numerator) / x.denominator
def Hiv(u):
    if u == 0: return iv.mpf(0)
    U = Q(u); return U * U * iv.log(abs(U)) / 2 - iv.mpf(3) / 4 * U * U
def emat(A, B):
    """A, B: (list lo, list hi) exact"""
    a1 = np.array([float(x) for x in A[0]]); b1 = np.array([float(x) for x in A[1]])
    a2 = np.array([float(x) for x in B[0]]); b2 = np.array([float(x) for x in B[1]])
    m1, h1 = (a1 + b1) / 2, b1 - a1; m2, h2 = (a2 + b2) / 2, b2 - a2
    Dd = m1[:, None] - m2[None, :]; rho = (h1[:, None] + h2[None, :]) / 2 / np.abs(Dd)
    with np.errstate(divide='ignore', invalid='ignore'):
        e2 = (h1[:, None] ** 2 + h2[None, :] ** 2) / (12 * Dd ** 2)
        e4 = ((h1[:, None] ** 4 + h2[None, :] ** 4) / 80 + h1[:, None] ** 2 * h2[None, :] ** 2 / 24) / Dd ** 4
        mid = np.log(np.abs(Dd)) - e2 / 2 - e4 / 4
        rad = rho ** 6 / (6 * (1 - rho ** 2)) + 1e-14 * (np.abs(mid) + 1)
    near = ~(rho <= 0.1)
    I, J = np.nonzero(near)
    for i, j in zip(I, J):
        A1, B1, A2, B2 = A[0][i], A[1][i], B[0][j], B[1][j]
        v = -(Hiv(B1 - B2) - Hiv(B1 - A2) - Hiv(A1 - B2) + Hiv(A1 - A2)) / (Q(B1 - A1) * Q(B2 - A2))
        mid[i, j] = float(v.mid); rad[i, j] = float(v.delta) / 2 + 1e-15 * (abs(float(v.mid)) + 1)
    return mid, rad, len(I)
def build(fn='ri_emats_cert.npz'):
    Rx, Cx = exact_cells('row'), exact_cells('col')
    C2 = ([2 * x for x in Cx[0]], [2 * x for x in Cx[1]])
    out = {}
    for nm, (A, B) in (('RR', (Rx, Rx)), ('CC', (Cx, Cx)), ('RC', (Rx, C2))):
        m, r, n = emat(A, B); out[nm + '_mid'] = m; out[nm + '_rad'] = r; print(nm, 'near pairs', n, flush=True)
    np.savez(fn, **out); return out
def anchI(E, wR, wC):
    """enclosure (lo, hi) of -refQuad = -(wR ERR wR / 2 + wC ECC wC - wR ERC wC)"""
    q = lambda A, x, y: x @ A @ y
    mid = -(q(E['RR_mid'], wR, wR) / 2 + q(E['CC_mid'], wC, wC) - q(E['RC_mid'], wR, wC))
    rad = (q(E['RR_rad'], np.abs(wR), np.abs(wR)) / 2 + q(E['CC_rad'], np.abs(wC), np.abs(wC)) + q(E['RC_rad'], np.abs(wR), np.abs(wC)))
    rad += 1e-14 * (q(np.abs(E['RR_mid']), np.abs(wR), np.abs(wR)) + q(np.abs(E['CC_mid']), np.abs(wC), np.abs(wC)) + q(np.abs(E['RC_mid']), np.abs(wR), np.abs(wC)))
    return mid - rad, mid + rad
if __name__ == '__main__':
    import time; t0 = time.time(); E = build(); print('%.0fs' % (time.time() - t0))
    R, C = D.cells('row', 0), D.cells('col', 0)
    print('anchI(anchor 0) in [%.10f, %.10f]' % anchI(E, R[2], C[2]))
