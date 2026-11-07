"""Shared QP pieces (basis, Gram matrix, field features) for the D58 trial sequences."""
import numpy as np
S40 = 2.0**40
K = 160

def basis(tail):
    """basis list: ('m',k) or ('t',z,a) meaning b(k)=Re(a z^k)"""
    B = [('m', k) for k in range(1, K + 1)]
    for t in tail:
        z = complex(t[0], t[1])
        B.append(('t', z, 1.0))
        if t[1] != 0 or t[3] != 0:
            B.append(('t', z, 1j))
    return B

def theta0(cs, tail):
    th = list(np.array(cs, float) / S40)
    for t in tail:
        th.append(float(t[2]))
        if t[1] != 0 or t[3] != 0:
            th.append(float(t[3]))
    return np.array(th)

def gram(B):
    n = len(B); G = np.zeros((n, n))
    for i, bi in enumerate(B):
        for j in range(i, n):
            bj = B[j]
            if bi[0] == 'm' and bj[0] == 'm':
                g = 1.0 / bi[1] if bi[1] == bj[1] else 0.0
            elif bi[0] == 'm' or bj[0] == 'm':
                m, t = (bi, bj) if bi[0] == 'm' else (bj, bi)
                g = (t[2] * t[1] ** m[1]).real / m[1]
            else:
                a, z, b, w = bi[2], bi[1], bj[2], bj[1]
                g = -0.5 * (a * b * np.log(1 - z * w) + a * np.conj(b) * np.log(1 - z * np.conj(w))).real
            G[i, j] = G[j, i] = g
    return G

def Tfeat(B, x):
    F = np.zeros((len(x), len(B)))
    Tm, Tk = np.ones_like(x), x.copy()
    for k in range(1, K + 1):
        F[:, k - 1] = Tk / k
        Tm, Tk = Tk, 2 * x * Tk - Tm
    for j, b in enumerate(B[K:], start=K):
        F[:, j] = (-0.5 * b[2] * np.log(1 - 2 * x * b[1] + b[1] ** 2)).real
    return F

def Sfeat(B, x):
    F = np.zeros((len(x), len(B)))
    for k in range(1, K + 1):
        F[:, k - 1] = x ** k / k
    for j, b in enumerate(B[K:], start=K):
        F[:, j] = (-b[2] * np.log(1 - x * b[1])).real
    return F

def sqrtpsd(G):
    w, U = np.linalg.eigh(G); w = np.clip(w, 0, None)
    return (U * np.sqrt(w)).T
