"""Rigorous upper bounds for one-variable fields by adaptive covers with Taylor models.

A field is a sum of components on a real interval:
  poly   : exact rational polynomial in x
  plogs  : P_e(x) * log|x - e|           (P_e exact rational polynomial)
  poles  : Re[rho * log(x - p)]          (rho, p exact complex rationals; principal branch)
  ipoles : Re[rho / (x - p)]
  xpow   : (Q, S, ab): x^(-S) * Q(x) * (log|a x - b| or 1)   (Laurent groups; used for x >= 1/2)
  steps  : (thr, val): val added for x > thr   (cells are split at thr)
  const  : exact rational, plus cint (an mpmath interval) for transcendental constants
On a cell [c - r, c + r] each component gives a Taylor model sum_k a_k t^k + [-R, R] (|t| <= r),
with a_k exact rationals or mpmath intervals; components that cannot be expanded (a singular
point inside or near the cell) give a one-sided upper bound instead.  The cell bound is
  sup over |t| <= r of the model, bounded by the exact maximum of a_0 + a_1 t + a_2 t^2 at the
  interval midpoints plus the radii, plus sum_{k>=3} |a_k| r^k, plus R.
Exact rationals are used for all polynomial shifts and series coefficients; logarithms, arguments
and square roots use mpmath interval arithmetic (outward rounding).  Cell endpoints are dyadic.
"""
from fractions import Fraction as Fr
from math import gcd
from mpmath import iv, mpf
import mpmath
iv.dps = 40
M = 10                     # Taylor order
QMAX = Fr(1, 2)            # maximal ratio r/|c - singularity| for an expansion

def I(q):
    """exact rational -> interval"""
    q = Fr(q); return iv.mpf(q.numerator) / q.denominator
def up(x):
    """upper end of an interval (or a number) as mpf"""
    return mpf(x._mpi_[1]) if hasattr(x, '_mpi_') else mpf(x)
def lo_(x):
    return mpf(x._mpi_[0]) if hasattr(x, '_mpi_') else mpf(x)
def absup(x):
    return max(abs(up(x)), abs(lo_(x)))

def lcm(a, b): return a // gcd(a, b) * b

class IntPoly:
    """exact polynomial sum A_k x^k / Den with integer A_k"""
    def __init__(self, coeffs):
        coeffs = [Fr(c) for c in coeffs]
        D = 1
        for c in coeffs: D = lcm(D, c.denominator)
        self.D = D; self.A = [int(c * D) for c in coeffs]; self.d = len(self.A) - 1
    def shift(self, m, s):
        """exact Taylor coefficients at c = m / 2^s: returns (R, scale) with
        b_j = R_j * 2^(s j) / scale, scale = 2^(s d) * Den"""
        d = self.d
        R = [self.A[k] << (s * (d - k)) for k in range(d + 1)]
        for i in range(d):
            for k in range(d - 1, i - 1, -1):
                R[k] += m * R[k + 1]
        return R, (1 << (s * d)) * self.D

def dyadic(x):
    x = Fr(x); s = x.denominator.bit_length() - 1
    assert x.denominator == 1 << s, x
    return x.numerator, s

def isI(x): return hasattr(x, '_mpi_')
def toI(x): return x if isI(x) else I(x)
def addc(x, y):
    if isI(x) or isI(y): return toI(x) + toI(y)
    return Fr(x) + Fr(y)
def mulc(x, y):
    if isI(x) or isI(y): return toI(x) * toI(y)
    return Fr(x) * Fr(y)

class TM:
    def __init__(self, a, R=0):
        self.a = list(a) + [Fr(0)] * (M + 1 - len(a)); self.R = mpf(R)
    def __add__(self, o):
        return TM([addc(x, y) for x, y in zip(self.a, o.a)], self.R + o.R)
    def bound(self, r):
        rr = I(r); s = mpf(0)
        for k, x in enumerate(self.a):
            if isI(x) or x != 0: s += absup(toI(x) * rr**k)
        return s + self.R
    def mul(self, o, r):
        rr = I(r)
        c = [Fr(0)] * (2 * M + 1)
        for i, x in enumerate(self.a):
            if not isI(x) and x == 0: continue
            for j, y in enumerate(o.a):
                if not isI(y) and y == 0: continue
                c[i + j] = addc(c[i + j], mulc(x, y))
        hi = mpf(0)
        for k in range(M + 1, 2 * M + 1):
            if isI(c[k]) or c[k] != 0: hi += absup(toI(c[k]) * rr**k)
        B1, B2 = TM(self.a).bound(r), TM(o.a).bound(r)
        return TM(c[:M + 1], hi + self.R * B2 + o.R * B1 + self.R * o.R)

def poly_tm(P, c, r):
    """Taylor model of an IntPoly at dyadic c, |t| <= r (dyadic): exact coefficients up to M,
    exact tail sum_{j>M} |b_j| r^j as remainder"""
    m, s = dyadic(c); mr, sr = dyadic(r)
    s2 = max(s, sr); m <<= (s2 - s); mr <<= (s2 - sr)
    R, scale = P.shift(m, s2)
    a = [Fr(R[j] << (s2 * j), scale) for j in range(min(M, P.d) + 1)]
    tail = 0
    for j in range(M + 1, P.d + 1):
        tail += abs(R[j]) * mr**j
    rem = up(I(Fr(tail, scale))) if tail else mpf(0)
    return TM(a, rem)

def ciabs(z):
    """|z| for exact complex rational z = (x, y) -> interval"""
    return iv.sqrt(I(z[0])**2 + I(z[1])**2)
def cmul(z, w): return (z[0]*w[0] - z[1]*w[1], z[0]*w[1] + z[1]*w[0])
def cinv(z):
    n = z[0]*z[0] + z[1]*z[1]; return (z[0]/n, -z[1]/n)

def log_tm(d, r):
    """log|x - e| with d = c - e real nonzero; returns TM or None"""
    ad = abs(d); q = Fr(r) / ad
    if q > QMAX: return None
    a = [iv.log(I(ad))] + [Fr((-1)**(k + 1), k) / d**k for k in range(1, M + 1)]
    qi = I(q); rem = up(qi**(M + 1) / ((M + 1) * (1 - qi)))
    return TM(a, rem)

def pole_tm(rho, p, c, r):
    """Re[rho log(x - p)], rho, p exact complex (pairs); d = c - p"""
    d = (Fr(c) - p[0], -p[1]); ad = ciabs(d)
    q = I(r) / ad
    if up(q) > float(QMAX): return None
    a0 = I(rho[0]) * iv.log(ad) - I(rho[1]) * iv.atan2(I(d[1]), I(d[0]))
    a = [a0]; inv = cinv(d); pw = (Fr(1), Fr(0))
    for k in range(1, M + 1):
        pw = cmul(pw, inv)
        z = cmul(rho, pw); a.append(Fr((-1)**(k + 1), k) * z[0])
    rem = up((iv.sqrt(I(rho[0])**2 + I(rho[1])**2)) * q**(M + 1) / ((M + 1) * (1 - q)))
    return TM(a, rem)

def ipole_tm(rho, p, c, r):
    """Re[rho / (x - p)]"""
    d = (Fr(c) - p[0], -p[1]); ad = ciabs(d); q = I(r) / ad
    if up(q) > float(QMAX): return None
    inv = cinv(d); a = []; pw = inv
    for k in range(0, M + 1):
        z = cmul(rho, pw); a.append((-1)**k * z[0]); pw = cmul(pw, inv)
    rem = up(iv.sqrt(I(rho[0])**2 + I(rho[1])**2) / ad * q**(M + 1) / (1 - q))
    return TM(a, rem)

def xpow_tm(S, c, r):
    """x^(-S) at c > 0, |t| <= r, r/c <= 1/8 : binomial series with geometric tail bound"""
    c = Fr(c); q = Fr(r) / c
    if q > Fr(1, 8): return None
    a = []; b = Fr(1)
    for k in range(M + 1):
        a.append(b / c**(S + k))
        b = b * (-(S + k)) / (k + 1)
    # tail: sum_{k>M} binom(S+k-1,k) q^k c^-S ; ratio (S+k)/(k+1) q <= 1/2 needed
    t = abs(b) * q**(M + 1) / c**S
    ratio = Fr(S + M + 1, M + 2) * q
    if ratio >= 1: return None
    return TM(a, up(I(t / (1 - ratio))))

class Field:
    def __init__(self, poly=(), plogs=(), poles=(), ipoles=(), xpow=(), steps=(), const=0, cint=None, xpow_lo=Fr(1, 2)):
        self.poly = IntPoly(poly) if len(poly) else None
        self.plogs = [(IntPoly(P), Fr(e), P) for P, e in plogs]
        self.poles = [((Fr(a), Fr(b)), (Fr(cc), Fr(dd))) for a, b, cc, dd in poles]
        self.ipoles = [((Fr(a), Fr(b)), (Fr(cc), Fr(dd))) for a, b, cc, dd in ipoles]
        self.xpow = [(IntPoly(Q), S, ab) for Q, S, ab in xpow]
        self.steps = [(Fr(t), Fr(v)) for t, v in steps]
        self.const = Fr(const); self.cint = cint if cint is not None else iv.mpf(0)
        self.xpow_lo = Fr(xpow_lo)

    def cell_upper(self, lo, hi):
        lo, hi = Fr(lo), Fr(hi); c = (lo + hi) / 2; r = (hi - lo) / 2
        tm = TM([I(self.const) + self.cint])
        extra = mpf(0)                       # one-sided upper bounds
        for t, v in self.steps:
            if lo < t < hi: return mpmath.inf
            if lo >= t: tm.a[0] = addc(tm.a[0], v)
        if self.poly is not None: tm = tm + poly_tm(self.poly, c, r)
        groups = {}                          # singular point e -> list of (multiplier TM, exact poly or None)
        for P, e, Praw in self.plogs:
            groups.setdefault(e, []).append((poly_tm(P, c, r), Praw))
        for rho, p in self.poles:
            T = pole_tm(rho, p, c, r)
            if T is not None: tm = tm + T; continue
            u = pole_fallback(rho, p, lo, hi)
            if u is None: return mpmath.inf
            extra += u
        for rho, p in self.ipoles:
            T = ipole_tm(rho, p, c, r)
            if T is None: return mpmath.inf
            tm = tm + T
        if self.xpow:
            if lo < self.xpow_lo: return mpmath.inf
            for Q, S, ab in self.xpow:
                X = xpow_tm(S, c, r)
                if X is None: return mpmath.inf
                T = X.mul(poly_tm(Q, c, r), r)
                if ab is None: tm = tm + T; continue
                a_, b_ = ab
                if a_ == 0: tm = tm + T.mul(TM([iv.log(I(abs(b_)))]), r); continue
                tm = tm + T.mul(TM([iv.log(I(abs(a_)))]), r)      # log|a x - b| = log|a| + log|x - b/a|
                groups.setdefault(Fr(b_) / Fr(a_), []).append((T, None))
        for e, L_ in groups.items():
            Lg = log_tm(c - e, r) if c != e else None
            if Lg is not None:
                for Mtm, _ in L_: tm = tm + Mtm.mul(Lg, r)
                continue
            if all(raw is not None for _, raw in L_):
                tot = [Fr(0)] * max(len(raw) for _, raw in L_)
                for _, raw in L_:
                    for k, cf in enumerate(raw): tot[k] += Fr(cf)
                Mt = L_[0][0]
                for Mtm, _ in L_[1:]: Mt = Mt + Mtm
                u = plog_fallback(None, e, tot, Mt, lo, hi, c, r)
            else:
                Mt = L_[0][0]
                for Mtm, _ in L_[1:]: Mt = Mt + Mtm
                u = plog_fallback(None, e, None, Mt, lo, hi, c, r)
            if u is None: return mpmath.inf
            extra += u
        return tm_upper(tm, r) + extra

def tm_upper(tm, r):
    rr = I(r)
    A = [x if hasattr(x, 'a') else I(x) for x in tm.a]
    a0, a1, a2 = A[0], A[1], A[2]
    m1, m2 = (lo_(a1) + up(a1)) / 2, (lo_(a2) + up(a2)) / 2
    cands = [-r, r]
    if m2 < 0:
        tv = -m1 / (2 * m2)
        if abs(tv) <= float(r): cands.append(tv)
    qmax = max(m1 * mpf(t) + m2 * mpf(t)**2 for t in [float(x) for x in cands])
    rad = (up(a1) - lo_(a1)) / 2 * up(rr) + (up(a2) - lo_(a2)) / 2 * up(rr)**2
    s = up(a0) + qmax * (1 + mpf(10)**-25) + abs(qmax) * mpf(10)**-25 + rad * 1.0000001
    for k in range(3, M + 1):
        s += absup(A[k] * rr**k)
    return s + tm.R

def interval_poly(Ptm, r):
    """enclosure [low, high] of a polynomial TM on |t| <= r"""
    B = TM([0] + Ptm.a[1:], Ptm.R).bound(r)
    a0 = I(Ptm.a[0]) if not hasattr(Ptm.a[0], 'a') else Ptm.a[0]
    return lo_(a0) - B, up(a0) + B

def plog_fallback(P, e, Praw, Ptm, lo, hi, c, r):
    if lo <= e <= hi: dmin, dmax = Fr(0), max(hi - e, e - lo)
    else: dmin, dmax = min(abs(lo - e), abs(hi - e)), max(abs(lo - e), abs(hi - e))
    Pl, Pu = interval_poly(Ptm, r)
    Lmax = up(iv.log(I(dmax)))
    if dmin > 0:
        Lmin = lo_(iv.log(I(dmin)))
        return max(Pl * Lmin, Pl * Lmax, Pu * Lmin, Pu * Lmax)
    if Pl > 0: return max(Pl * Lmax, Pu * Lmax)
    if Praw is None: return None
    # P_e(e) == 0 : P_e = (x - e) Q
    val = sum(Fr(cf) * e**k for k, cf in enumerate(Praw))
    if val != 0: return None
    Q = synth_div(Praw, e)
    Qtm = poly_tm(IntPoly(Q), c, r); Ql, Qu = interval_poly(Qtm, r)
    Qb = max(abs(Ql), abs(Qu)); dm = up(I(dmax))
    g = dm * abs(mpmath.log(dm)) if dm <= mpmath.exp(-1) else max(mpmath.exp(-1), dm * mpmath.log(dm))
    return Qb * g * 1.0000001

def synth_div(P, e):
    """P(x) = (x - e) Q(x) + P(e): coefficients of Q"""
    P = [Fr(x) for x in P]; n = len(P) - 1; Q = [Fr(0)] * n; acc = Fr(0)
    for k in range(n, 0, -1):
        acc = acc * e + P[k]; Q[k - 1] = acc
    return Q

def pole_fallback(rho, p, lo, hi):
    pr, pi = p
    # distance range from p to the segment
    if lo <= pr <= hi: dmin2 = pi * pi
    else: dmin2 = min((lo - pr)**2, (hi - pr)**2) + pi * pi
    dmax2 = max((lo - pr)**2, (hi - pr)**2) + pi * pi
    if dmin2 == 0:
        if rho[1] != 0 or rho[0] < 0: return None
        return rho[0] * up(iv.log(I(dmax2))) / 2 if rho[0] > 0 else 0
    Lmin, Lmax = lo_(iv.log(I(dmin2))) / 2, up(iv.log(I(dmax2))) / 2
    if pi != 0:
        A1 = iv.atan2(I(-pi), I(lo - pr)); A2 = iv.atan2(I(-pi), I(hi - pr))
        Amin, Amax = min(lo_(A1), lo_(A2)), max(up(A1), up(A2))
    else:
        A = iv.pi if hi <= pr else iv.mpf(0); Amin, Amax = lo_(A), up(A)
    rr, ri = float(rho[0]), float(rho[1])
    cands = [mpf(rho[0].numerator) / rho[0].denominator * L - mpf(rho[1].numerator) / rho[1].denominator * A
             for L in (Lmin, Lmax) for A in (Amin, Amax)]
    return max(cands) * 1.0000001 + mpf(10)**-30

def cover(field, lo, hi, target, splits=(), maxdepth=60, log=None, minw=Fr(1, 2**62), auto=None, maxcells=400000):
    """certify field <= T on [lo, hi] (dyadic ends), starting with T = target.
    auto = slack: when a failing cell has a centre value above T - slack/2, T is raised to that
    value + slack (cells accepted earlier stay valid).  Returns (ok, ncells, min slack, failures, T)."""
    T = mpf(target)
    # jump points of the field are always cell boundaries (a cell containing one cannot be bounded)
    jumps = [t for t, v in field.steps]
    pts = sorted(set([Fr(lo), Fr(hi)] + [Fr(s) for s in list(splits) + jumps if lo < s < hi]))
    stack = [(a, b) for a, b in zip(pts[:-1], pts[1:])][::-1]
    import time as _t
    n = 0; worst = mpmath.inf; fails = []; tlast = _t.time()
    while stack:
        a, b = stack.pop()
        u = field.cell_upper(a, b)
        n += 1
        if log and _t.time() - tlast > 10:
            tlast = _t.time(); log(n, float(a), float(b), float(u), len(stack))
        if n > maxcells: fails.append((a, b, 'maxcells')); break
        if u <= T:
            worst = min(worst, T - u)
            continue
        if auto is not None:
            m = (a + b) / 2
            try:
                v = point_value(field, m)
                if mpmath.isfinite(up(v)) and up(v) > T - mpf(auto) / 2:
                    T = up(v) + mpf(auto)
                    if log: log(n, float(a), float(b), float(u), len(stack), 'target raised to %.10f at x=%.12g' % (float(T), float(m)))
                    stack.append((a, b)); continue
            except (ValueError, ZeroDivisionError):
                pass
        if b - a < minw:
            fails.append((a, b, u)); continue
        m = (a + b) / 2
        stack.append((m, b)); stack.append((a, m))
    return (not fails), n, worst, fails, T

def point_value(field, x):
    """rigorous enclosure of the field at an exact dyadic point x (no singularity at x)"""
    x = Fr(x); v = I(field.const) + field.cint
    for t, val in field.steps:
        if x > t: v += I(val)
    if field.poly is not None:
        P = field.poly; v += I(Fr(sum(a * x**k for k, a in enumerate(P.A)), P.D))
    for P, e, Praw in field.plogs:
        pv = sum(Fr(cf) * x**k for k, cf in enumerate(Praw))
        if x == e:
            if pv == 0: continue
            raise ValueError('point on a singularity')
        v += I(pv) * iv.log(I(abs(x - e)))
    for rho, p in field.poles:
        d = (x - p[0], -p[1])
        v += I(rho[0]) * iv.log(iv.sqrt(I(d[0])**2 + I(d[1])**2)) - I(rho[1]) * iv.atan2(I(d[1]), I(d[0]))
    for rho, p in field.ipoles:
        d = (x - p[0], -p[1]); n = d[0]**2 + d[1]**2
        v += I((rho[0] * d[0] + rho[1] * d[1]) / n)
    for Q, S, ab in field.xpow:
        t = I(Fr(sum(a * x**k for k, a in enumerate(Q.A)), Q.D)) / I(x)**S
        if ab is not None: t = t * iv.log(I(abs(ab[0] * x - ab[1])))
        v += t
    return v
