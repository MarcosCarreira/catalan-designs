"""Stable pair energies of uniform cells: E[i,j] = (1/(h_i h_j)) iint_{cell i x cell j} log|y - y'|.
Near pairs (gap below 2 max width): exact second difference of H(u) = u^2 log|u|/2 - 3u^2/4 in 40-digit
arithmetic.  Far pairs: 12-point Gauss-Legendre in each cell (log is smooth there)."""
import numpy as np, mpmath as mp
mp.mp.dps = 40
def Hmp(u):
    return u * u * mp.log(abs(u)) / 2 - mp.mpf(3) / 4 * u * u if u != 0 else mp.mpf(0)
g, gw = np.polynomial.legendre.leggauss(12)
def Emat(A, B, sym=False):
    a1, b1 = A[0], A[1]; a2, b2 = B[0], B[1]
    m1, h1 = (a1 + b1) / 2, b1 - a1; m2, h2 = (a2 + b2) / 2, b2 - a2
    y1 = m1[:, None] + h1[:, None] / 2 * g[None, :]; y2 = m2[:, None] + h2[:, None] / 2 * g[None, :]
    E = np.zeros((len(a1), len(a2)))
    for i in range(len(a1)):
        d = np.abs(y1[i][:, None, None] - y2[None, :, :])        # 12 x nB x 12
        E[i] = np.einsum('a,abc,c->b', gw, np.log(d), gw) / 4
    gap = np.maximum(a2[None, :] - b1[:, None], a1[:, None] - b2[None, :])
    near = gap < 2 * np.maximum(h1[:, None], h2[None, :])
    I, J = np.nonzero(near)
    for i, j in zip(I, J):
        A1, B1, A2, B2 = (mp.mpf(float(v)) for v in (a1[i], b1[i], a2[j], b2[j]))
        v = -(Hmp(B1 - B2) - Hmp(B1 - A2) - Hmp(A1 - B2) + Hmp(A1 - A2)) / ((B1 - A1) * (B2 - A2))
        E[i, j] = float(v)
    return E, len(I)
