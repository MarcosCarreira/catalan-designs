"""Certified upper bounds (double precision with explicit error margins) for Litsey's Route I free row
field F_sigma(x) and free column field C(s) (+ alpha log(1 + tau s)) at an arbitrary reference pair (R, C)
of nonnegative cell weights on his anchor-0 cells (RouteI/CapFields.lean: rowField with Flavor.free,
colField).  Gas, auxiliary entries and kappa are his (CapSourceData.lean).

Bound on an x-cell [x1, x2] (one sign, not containing 0 or an auxiliary radius):
  F(x) <= F_T(xm) + |F_T'(xm)| r + M2 r^2 / 2 + (near cells) + err,  r = (x2 - x1)/2,
where F_T is the field without the "near" potential cells.  A potential cell [a, b] of weight w at
Y = x + 1/x is "near" if its distance d to the Y-image of the x-cell is below K times the length of that
image; its potential pot(Y) = avg_{t in [a,b]} log|Y - t| is decreasing for Y <= (a+b)/2 and increasing
after (quasi-convex), so for w > 0 it is at most max(pot(Y1), pot(Y2)) and for w < 0 the term is at most
-|w| pot(clamp((a+b)/2, [Y1, Y2])).  For a far cell |pot'| <= 1/d and |pot''| <= 1/d^2, and
d^2/dx^2 pot(Y(x)) = pot'' Y'^2 + pot' Y''.  Auxiliary entry: g(z) = sum_k coef_k z^k cos(k phi) =
-Re[-log(1-w) + A w/(1-w) + B w/(1-w)^2], w = q z e^{i phi}; |g''(z)| <= q^2 [1/(1-p)^2 + 2A/(1-p)^3
+ B (2p+4)/(1-p)^4], p = q max|z|, with z = x/r, r/x or r x.  R900: m_k >= 0, |R900''| <= sum m_k (k-1)
|x|^{k-2} at the largest |x|.  The logarithms: exact second derivatives bounded at the worse end.
Errors: every float evaluation carries an absolute error budget (relative 1e-13 of the magnitudes
involved, F-difference cancellation eps |F| / h), summed into err."""
import numpy as np
import ri_data as D, ri_fields as F
EPSR = 1e-13
K_NEAR = 6.0
L2 = np.log(2.0)
def Fu(u):
    au = np.abs(u); return np.where(au > 0, u * np.log(np.where(au > 0, au, 1.0)) - u, 0.0)
def pot_val(lo, hi, Y):
    """matrix (len(Y) x cells) of pot values and absolute error bounds"""
    Y = np.asarray(Y, float)[:, None]; h = hi - lo; m = (lo + hi) / 2; d = Y - m
    with np.errstate(divide='ignore', invalid='ignore'):
        thin = h < 1e-4 * np.abs(d)
        ld = np.log(np.abs(d))
        # thin: avg log|d - u| = log|d| + avg log(1 - u/d) in [log|d| - (h/|d|)^2/6, log|d|]
        v_thin = ld - (h / d) ** 2 / 24
        e_thin = (h / d) ** 2 / 12 + EPSR * (np.abs(ld) + 1)
        fa, fb = Fu(Y - lo), Fu(Y - hi)
        v_n = (fa - fb) / h
        e_n = 4e-16 * (np.abs(fa) + np.abs(fb)) / h + EPSR * (np.abs(v_n) + 1)
    return np.where(thin, v_thin, v_n), np.where(thin, e_thin, e_n)
def pot_der(lo, hi, Y):
    """pot'(Y) = (log|Y-a| - log|Y-b|)/h for Y outside (far cells)"""
    Y = np.asarray(Y, float)[:, None]; h = hi - lo; m = (lo + hi) / 2; d = Y - m
    with np.errstate(divide='ignore', invalid='ignore'):
        thin = h < 1e-4 * np.abs(d)
        v = np.where(thin, 1 / d, (np.log(np.abs(Y - lo)) - np.log(np.abs(Y - hi))) / h)
    return v

def Lphys(c):
    """L(mu) = sum_cells w avg_cell log|X(Y)|, with an error bound: primitive in X,
    int log X dY = X log X - X + (log X + 1)/X (Y = X + 1/X, 0 < X <= 1); |Y| symmetric"""
    lo, hi, w = c; A, B = np.abs(lo), np.abs(hi); A, B = np.minimum(A, B), np.maximum(A, B)
    XA, XB = D.physX(A), D.physX(B)
    P = lambda X: X * np.log(X) - X + (np.log(X) + 1) / X
    h = B - A
    with np.errstate(divide='ignore', invalid='ignore'):
        v = (P(XB) - P(XA)) / h
        e = 4e-16 * (np.abs(P(XA)) + np.abs(P(XB))) / h
        thin = h < 1e-7
        Xm = D.physX((A + B) / 2)
        # thin cells: log X monotone decreasing in |Y|: value between log X(B) and log X(A)
        v = np.where(thin, (np.log(XA) + np.log(XB)) / 2, v); e = np.where(thin, np.abs(np.log(XA) - np.log(XB)) / 2 + 1e-15, e)
    return float((w * v).sum()), float((w * e).sum() + EPSR * np.abs(w * v).sum())

class Aux:
    """auxiliary entries of one species: value, z-derivative and |g''| bound of the kernel series"""
    def __init__(self, sign):
        I, ph, w = F.AUX[sign]; self.r = F.RAD[I]; self.ph = ph; self.w = w; self.sign = sign
    @staticmethod
    def g(z, ph):
        wq = F.Q * z * np.exp(1j * ph); o = 1 - wq
        val = -np.real(-np.log(o) + F.STR * wq / o + F.CURV * wq / o ** 2)
        der = -np.real(F.Q * np.exp(1j * ph) * (1 / o + F.STR / o ** 2 + F.CURV * (1 + wq) / o ** 3))
        return val, der
    @staticmethod
    def g2(zmax):
        p = F.Q * zmax
        return F.Q ** 2 * (1 / (1 - p) ** 2 + 2 * F.STR / (1 - p) ** 3 + F.CURV * (2 * p + 4) / (1 - p) ** 4)
    def terms(self, x1, x2):
        """for x-cells [x1, x2] (same sign, |x| not crossing any radius): value and derivative at xm,
        M2 bound, error"""
        xm = (x1 + x2) / 2; X = xm[:, None]; ax1 = np.minimum(np.abs(x1), np.abs(x2))[:, None]; ax2 = np.maximum(np.abs(x1), np.abs(x2))[:, None]
        r = self.r[None, :]; ph = self.ph[None, :]; w = self.w[None, :]
        outside = ax1 >= r        # whole cell has |x| >= r (cells never straddle a radius)
        with np.errstate(divide='ignore', invalid='ignore'):
            z = np.where(outside, r / X, X / r)
            dz = np.where(outside, -r / X ** 2, 1 / r)
            zmax = np.where(outside, r / ax1, ax2 / r)
            dzmax = np.where(outside, r / ax1 ** 2, 1 / r)
            d2zmax = np.where(outside, 2 * r / ax1 ** 3, 0.0)
            gv, gd = self.g(z, ph)
            val = np.where(outside, np.log(np.abs(X)), np.log(r)) + gv
            der = np.where(outside, 1 / X, 0.0) + gd * dz
            gd1max = self.g1(zmax)
            M2 = np.where(outside, 1 / ax1 ** 2, 0.0) + self.g2(zmax) * dzmax ** 2 + gd1max * d2zmax
            if self.sign < 0:
                gv2, gd2 = self.g(r * X, ph); val = val + gv2; der = der + gd2 * r
                M2 = M2 + self.g2(r * ax2) * r ** 2
        V = (w * val).sum(1); Dv = (w * der).sum(1); M = (w * M2).sum(1)
        err = EPSR * (np.abs(w * val).sum(1) + 1)
        return V, Dv, M, err
    @staticmethod
    def g1(zmax):
        p = F.Q * zmax
        return F.Q * (1 / (1 - p) + F.STR / (1 - p) ** 2 + F.CURV * (1 + p) / (1 - p) ** 3)

class Cells:
    """signed list of uniform cells in the Y coordinate: potential sum and its bounds on Y-intervals"""
    def __init__(self, lists):
        self.lo = np.concatenate([c[0] for c, s in lists]); self.hi = np.concatenate([c[1] for c, s in lists])
        self.w = np.concatenate([s * c[2] for c, s in lists]); self.m = (self.lo + self.hi) / 2
    def terms(self, Y1, Y2, Ym, dYm, dYmax, d2Ymax, near_all=False):
        """Y-cells [Y1, Y2] (Y1 < Y2), Taylor point Ym with dY/dx at the x-midpoint; returns
        (value of far part at Ym, its x-derivative, M2 of far part, near-part upper bound, err)"""
        lo, hi, w, m = self.lo[None, :], self.hi[None, :], self.w[None, :], self.m[None, :]
        Y1c, Y2c = Y1[:, None], Y2[:, None]
        d = np.maximum(np.maximum(lo - Y2c, Y1c - hi), 0.0)
        near = (d <= K_NEAR * (Y2c - Y1c)) | near_all
        pv, pe = D_pot(self.lo, self.hi, Ym)
        pdv = pot_der(self.lo, self.hi, Ym)
        with np.errstate(divide='ignore', invalid='ignore'):
            M2 = np.abs(w) * (dYmax[:, None] ** 2 / d ** 2 + d2Ymax[:, None] / d)
        far = ~near
        V = np.where(far, w * pv, 0).sum(1); Dv = np.where(far, w * pdv, 0).sum(1) * dYm
        M = np.where(far, M2, 0).sum(1)
        E = np.where(far, np.abs(w) * pe, 0).sum(1)
        hh = (self.hi - self.lo)[None, :]; dd = np.abs(Ym[:, None] - m)
        with np.errstate(divide='ignore', invalid='ignore'):
            thin_err = np.where(hh < 1e-4 * dd, (hh / dd) ** 2 / dd, 0.0)
        self.Derr = (np.where(far, np.abs(w) * (EPSR * np.abs(pdv) + 1e-15 / hh + thin_err), 0).sum(1)) * np.abs(dYm)
        # near part
        p1, e1 = D_pot(self.lo, self.hi, Y1); p2, e2 = D_pot(self.lo, self.hi, Y2)
        Yc = np.clip(m, Y1c, Y2c)
        pc, ec = pot_val_pts(self.lo, self.hi, Yc)
        nb = np.where(w > 0, w * np.maximum(p1 + e1, p2 + e2), w * (pc - ec))
        Nb = np.where(near, nb, 0).sum(1)
        return V, Dv, M, Nb, E
def D_pot(lo, hi, Y): return pot_val(lo, hi, Y)
def pot_val_pts(lo, hi, Yc):
    """pot of cell j at the point Yc[i, j]"""
    h = hi[None, :] - lo[None, :]; mm = (lo + hi)[None, :] / 2; d = Yc - mm
    with np.errstate(divide='ignore', invalid='ignore'):
        thin = h < 1e-4 * np.abs(d)
        v_thin = np.log(np.abs(d)) - (h / d) ** 2 / 24
        fa, fb = Fu(Yc - lo[None, :]), Fu(Yc - hi[None, :])
        v_n = (fa - fb) / h
        e = np.where(thin, (h / d) ** 2 / 12, 4e-16 * (np.abs(fa) + np.abs(fb)) / h) + EPSR * (np.abs(np.where(thin, v_thin, v_n)) + 1)
    return np.where(thin, v_thin, v_n), e

class RowBound:
    def __init__(self, sign, R, C):
        self.sign = sign; G = F.GP if sign > 0 else F.GN
        self.cells = Cells([(G, 1.0), (R, 1.0), (F.dil2(C), -1.0)])
        lr, elr = Lphys(R); lg, elg = Lphys(G)
        self.const = lr + lg - F.KAPPA[sign]; self.econst = elr + elg + 1e-15
        self.mc = G[2].sum() + 11 / 29
        self.aux = Aux(sign)
        if sign > 0:
            F.R900(np.array([0.5]))
            self.mk, self.Eref = F._mk
            self.k = np.arange(1, 901)
    def R900(self, x1, x2):
        xm = (x1 + x2) / 2; mk, k = self.mk, self.k
        P = xm[:, None] ** k[None, :]
        V = (mk[None, :] * P / k[None, :]).sum(1) + self.Eref
        Dv = (mk[None, :] * P / xm[:, None]).sum(1)
        xmax = np.maximum(np.abs(x1), np.abs(x2))
        M = (mk[None, None, :] * 0).sum() + (mk[None, :] * np.maximum(k[None, :] - 1, 0) * xmax[:, None] ** np.maximum(k[None, :] - 2, 0)).sum(1)
        return V, Dv, M, EPSR * (np.abs(V) + 1)
    def logs(self, x1, x2, crude):
        """mc log|x| - 39/29 log(1+x^2) + 3/29 log(1-x): Taylor or (crude) monotone endpoint bounds"""
        xm = (x1 + x2) / 2; ax1 = np.minimum(np.abs(x1), np.abs(x2)); ax2 = np.maximum(np.abs(x1), np.abs(x2))
        V = self.mc * np.log(np.abs(xm)) - 39 / 29 * np.log1p(xm * xm) + 3 / 29 * np.log1p(-xm)
        Dv = self.mc / xm - 39 / 29 * 2 * xm / (1 + xm * xm) - 3 / 29 / (1 - xm)
        M = self.mc / ax1 ** 2 + 39 / 29 * 2 + 3 / 29 / (1 - np.maximum(x1, x2)) ** 2
        Cr = self.mc * np.log(ax2) - 39 / 29 * np.log1p(ax1 * ax1) + 3 / 29 * np.log1p(-np.minimum(x1, x2))
        return V, Dv, M, Cr, EPSR * (np.abs(V) + 3)
    def bound(self, x1, x2, crude=None):
        """upper bounds on the x-cells [x1, x2] (arrays; same sign as self.sign; no radius inside)"""
        x1, x2 = np.asarray(x1, float), np.asarray(x2, float)
        xm = (x1 + x2) / 2; r = (x2 - x1) / 2
        ax1 = np.minimum(np.abs(x1), np.abs(x2))
        Ya, Yb = x1 + 1 / x1, x2 + 1 / x2; Y1, Y2 = np.minimum(Ya, Yb), np.maximum(Ya, Yb)
        Ym = xm + 1 / xm; dYm = 1 - 1 / xm ** 2; dYmax = 1 / ax1 ** 2 - 1; d2Ymax = 2 / ax1 ** 3
        if crude is None: crude = (ax1 < 1e-3) | (np.maximum(x1, x2) > 1 - 1e-3)
        Vc, Dc, Mc, Nc, Ec = self.cells.terms(Y1, Y2, Ym, dYm, dYmax, d2Ymax, near_all=crude[:, None])
        Va, Da, Ma, Ea = self.aux.terms(x1, x2)
        Vl, Dl, Ml, Crl, El = self.logs(x1, x2, crude)
        V = self.const + Vc + Va; Dv = Dc + Da; M = Mc + Ma; E = self.econst + Ec + Ea + El
        if self.sign > 0:
            Vr, Dr, Mr, Er = self.R900(x1, x2); V = V + Vr; Dv = Dv + Dr; M = M + Mr; E = E + Er
        E = E + (self.cells.Derr + EPSR * (np.abs(Dv) + np.abs(Dl) + 1e4)) * r
        taylor = V + Vl + np.abs(Dv + Dl) * r + (M + Ml) * r * r / 2
        crudeb = V + np.abs(Dv) * r + M * r * r / 2 + Crl
        return np.where(crude, crudeb, taylor) + Nc + E + 1e-12
    def tail0(self, eps):
        """upper bound of the field on 0 < |x| <= eps (eps <= 1e-4): potentials by log(|Y| +- T),
        T = largest |cell end|; |Y| in [1/|x|, 1/|x| + |x|]; masses: positive minus negative = m_sigma"""
        c = self.cells; T = max(np.abs(c.lo).max(), np.abs(c.hi).max())
        Wp, Wn = c.w[c.w > 0].sum(), -c.w[c.w < 0].sum(); ms = Wp - Wn
        assert T * eps < 0.5
        pot = ms * eps * eps + Wp * T * eps + Wn * (T * eps) / (1 - T * eps)
        logs = 11 / 29 * np.log(eps) + 3 / 29 * np.log1p(eps)
        I, ph, w = F.AUX[self.sign]; r = F.RAD[I]; zmax = eps / r
        aux = (w * (np.log(r) + Aux.g1(zmax) * zmax + (Aux.g1(r * eps) * r * eps if self.sign < 0 else 0))).sum()
        R9 = 0.0
        if self.sign > 0: R9 = float((self.mk * eps ** self.k / self.k).sum() + self.Eref)
        return self.const + pot + logs + aux + R9 + self.econst + 1e-9

class ColBound:
    """C(s) = -L(R) + 2 U^C(s) - U^R(2s) + 9/58 log s + 3/58 log(1-s) + alpha log(1 + tau s), written in
    Y = 2s: 2 U^C(s) = 2 U^{2#C}(2s) - 2 b log 2 (b = mass of C)"""
    def __init__(self, R, C, alpha, tau):
        self.cells = Cells([(F.dil2(C), 2.0), (R, -1.0)])
        lr, elr = Lphys(R); b = C[2].sum()
        self.const = -lr - 2 * b * L2; self.econst = elr + 1e-15 + EPSR * (abs(b) + 1)
        self.al, self.tau = alpha, tau
    def bound(self, s1, s2, crude=None):
        s1, s2 = np.asarray(s1, float), np.asarray(s2, float); sm = (s1 + s2) / 2; r = (s2 - s1) / 2
        if crude is None: crude = (s1 < 1e-3) | (s2 > 1 - 1e-3)
        one = np.ones_like(sm)
        Vc, Dc, Mc, Nc, Ec = self.cells.terms(2 * s1, 2 * s2, 2 * sm, 2 * one, 2 * one, 0 * one, near_all=crude[:, None])
        al, tau = self.al, self.tau
        V = self.const + Vc + al * np.log1p(tau * sm); Dv = Dc + al * tau / (1 + tau * sm); M = Mc + al * tau * tau
        Vl = 9 / 58 * np.log(sm) + 3 / 58 * np.log1p(-sm); Dl = 9 / 58 / sm - 3 / 58 / (1 - sm)
        Ml = 9 / 58 / s1 ** 2 + 3 / 58 / (1 - s2) ** 2
        with np.errstate(divide='ignore'):
            Crl = 9 / 58 * np.log(s2) + 3 / 58 * np.log1p(-s1)
        E = self.econst + Ec + EPSR * (np.abs(V) + np.abs(Vl) + 3) + (self.cells.Derr + EPSR * (np.abs(Dv) + np.abs(Dl) + 1e4)) * r
        taylor = V + Vl + np.abs(Dv + Dl) * r + (M + Ml) * r * r / 2
        crudeb = V + np.abs(Dv) * r + M * r * r / 2 + Crl
        return np.where(crude, crudeb, taylor) + Nc + E + 1e-12

def cover(fn, a, b, target, n0=4000, minw=1e-14, maxcells=3_000_000, breaks=(), geometric=None):
    """certify fn-bound <= target on [a, b]; breaks: points to split at; geometric: (lo, hi) range using
    log-spaced initial cells.  Returns (ok, cells, max bound, failing cells)"""
    pts = np.unique(np.concatenate([np.linspace(a, b, n0 + 1), [p for p in breaks if a < p < b]]))
    if geometric is not None:
        g0, g1 = geometric
        pts = np.unique(np.concatenate([pts[(pts <= g0) | (pts >= g1)], np.geomspace(g0, g1, 2000)]))
    L, H = pts[:-1], pts[1:]; n = 0; worst = -np.inf; fails = []
    while len(L):
        ub = np.concatenate([fn(L[i:i + 2000], H[i:i + 2000]) for i in range(0, len(L), 2000)]); n += len(L)
        ok = ub <= target
        if ok.any(): worst = max(worst, ub[ok].max())
        L, H = L[~ok], H[~ok]
        if len(L) and (H - L).min() < minw:
            k = np.argmin(H - L); fails.append((L[k], H[k], ub[~ok][k])); return False, n, worst, fails
        if n > maxcells: return False, n, worst, [(L[0], H[0], None)]
        M = (L + H) / 2; L, H = np.concatenate([L, M]), np.concatenate([M, H])
    return True, n, worst, fails
