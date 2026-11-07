"""Litsey's 295 version (commit 65cfcc2), design (58,9,3,5,3): check the chain with the certified caps of
certify_all295.py (certify_results295.json) and the column weight of certify_w58.py (certify_w58_results.json).
Interval arithmetic (mpmath iv) with exact rational data.  No arguments.

Slope requirements (all at the target T296 of his Literals.lean):
  first   FreeFirstBound, alpha in [0, 1]: his first trial at alpha = 0 (his caps n1, F1), our anchors
          0.1 ... 1; between anchors the convex combination of the trials (norm: exact identity
          N(s) = (1-s) N_i + s N_j - s(1-s) |u_j - u_i|^2, caps by the chord, the field interpolates exactly);
  large   FreeLargeBound, alpha in [51/500, 1]: anchors 51/500, 3/10, 1; second-kind fraction t bounded by
          max_t (t k - t^2 log 2) <= max(k, 0)^2 / (4 log 2), k = log 2 - R + nc;
  near    Sec. 7 (Route I): certified slope from ri_cert7_results.json (ri_cert7.py); if that file is
          missing, the floating-point value of ri_refit_t0.73_g4.json is shown and gate G0 fails.
The slope c2' is the largest requirement, rounded up to 1e-6.  Then:
  alternative  on [0, 51/500], trial = convex combination of his main trial (his caps) and our anchor 51/500:
          energy excess E(alpha) at slope c2'; where E > 0, his phase margin
          F0/2 + U(alpha) - sqrt(H E / 2) - alpha F0/4 >= 0.4752 (T4Instance.phase_margin, phase_rhs_le)
          and his one-margin  1 - alpha + u_2(alpha) - sqrt(E) >= 2 (1 + 1/1000 - (5/6)(48/58)).
Exponent: 53 rho' / 53.16065 (his Bstar = 53 rho / eta), rho' = 58 c2' + W."""
import os, sys, json, re
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from fractions import Fraction as Fr
from mpmath import iv, mpf
import fieldcert as FC, newfields as NF, certfields295 as CF, litsrc
iv.dps = 40
L = iv.log(iv.mpf(2)); c07, c26 = Fr(41, 58), Fr(76, 29)
T296 = FC.I(Fr(563964709, 250000000) + Fr(57783, 2500) / 58**2)
I = FC.I
def up(x): return FC.up(x)
G = []
def gate(name, ok, val=''):
    G.append(ok); print('GATE %-44s %s   %s' % (name, 'PASS' if ok else 'FAIL', val), flush=True)
def nrm_main(u):
    p, v = u; return 2 * NF.normsq(p) + NF.normsq(v) / 2
def nrm_first(u):
    p, v = u; return NF.normsq(p) + NF.normsq(v) / 2
def diff(u, w):
    return NF.seq_add(u[0], w[0], 1, -1), NF.seq_add(u[1], w[1], 1, -1)
def pieces(a0, a1, M):
    return [(a0 + (a1 - a0) * Fr(k, M), a0 + (a1 - a0) * Fr(k + 1, M)) for k in range(M)]
def quad(an, i):
    """interval coefficients (A0, A1, A2) of g(alpha) on anchor interval i (without slope and second-kind
    terms), and the linear second-kind quantity k(alpha) = log 2 - R + nc as (k0, k1)"""
    (a0, N0, F0, X0, n0, D), (a1, N1, F1, X1, n1, _) = an[i], an[i + 1]
    h = I(a1 - a0); s0, s1 = -I(a0) / h, 1 / h                    # s = s0 + s1 alpha
    m0, m1, m2 = N0, N1 - N0 - D, D                                # N = m0 + m1 s + m2 s^2
    N = (m0 + m1 * s0 + m2 * s0 * s0, m1 * s1 + 2 * m2 * s0 * s1, m2 * s1 * s1)
    f0, f1 = F0 + (F1 - F0) * s0, (F1 - F0) * s1                  # F = f0 + f1 alpha
    x0, x1 = X0 + (X1 - X0) * s0, (X1 - X0) * s1
    A0 = -(I(c07) - I(Fr(1, 2))) * L + N[0] + f0 + T296 - L / 2
    A1 = (I(c26) - 1) * L + N[1] + f1 - f0 + x0
    A2 = -L + N[2] - f1 + x1
    k = None
    if n0 is not None and n1 is not None:
        nc0, nc1 = n0 + (n1 - n0) * s0, (n1 - n0) * s1
        k = (L - x0 + nc0, -x1 + nc1)
    return A0, A1, A2, k
def qmax(A0, A1, A2, lo, hi):
    """upper bound of A0 + A1 a + A2 a^2 on [lo, hi]"""
    vals = [FC.up(A0 + A1 * I(t) + A2 * I(t) ** 2) for t in (lo, hi)]
    if FC.up(A2) < 0:
        v = -A1 / (2 * A2)
        if FC.up(v) >= float(lo) and FC.lo_(v) <= float(hi):
            vals.append(FC.up(A0 - A1 * A1 / (4 * A2)))
    elif FC.lo_(A2) < 0 < FC.up(A2):
        vals.append(FC.up(A0 + A1 * iv.mpf([float(lo), float(hi)]) + A2 * iv.mpf([float(lo), float(hi)]) ** 2))
    return max(vals)
def check(an, kind, c, M=64):
    """True if g(alpha) + [second kind] - c alpha <= 0 on every anchor interval; also returns the max"""
    worst = -mpf('inf')
    for i in range(len(an) - 1):
        A0, A1, A2, k = quad(an, i)
        for lo, hi in pieces(an[i][0], an[i + 1][0], M):
            sec = 0
            if kind == 'large':
                ku = max(FC.up(k[0] + k[1] * I(lo)), FC.up(k[0] + k[1] * I(hi)), 0)
                sec = FC.up(iv.mpf(ku) ** 2 / (4 * L)) if ku > 0 else 0
            worst = max(worst, qmax(A0 + sec, A1 - I(c), A2, lo, hi))
    return worst <= 0, worst
def slope_req(an, kind):
    lo, hi = Fr(3), Fr(5)
    assert check(an, kind, hi)[0]
    for _ in range(40):
        mid = (lo + hi) / 2
        if check(an, kind, mid)[0]: hi = mid
        else: lo = mid
    return hi
def excess_bound(an, c, lo, hi):
    """upper bound of the energy excess on [lo, hi] (anchor interval 0), slope c"""
    A0, A1, A2, k = quad(an, 0)
    ku = max(FC.up(k[0] + k[1] * I(lo)), FC.up(k[0] + k[1] * I(hi)), 0)
    sec = FC.up(iv.mpf(ku) ** 2 / (4 * L)) if ku > 0 else 0
    return qmax(A0 + sec, A1 - I(c), A2, lo, hi)
def main(resfile='certify_results295.json'):
    os.chdir(HERE)
    R = json.load(open(resfile))
    bad = [t for t in CF.TASKS if t not in R or not R[t]['ok']]
    gate('G1 all field covers certified', not bad, bad or '%d of %d' % (len(CF.TASKS), len(CF.TASKS)))
    cap = lambda t: iv.mpf(R[t]['target'])
    mx = lambda *ts: iv.mpf(max(FC.up(cap(t)) for t in ts))
    # ---- first case
    u0 = CF.his_first(); fa = sorted(CF.FIRST)
    seqs = [u0] + [CF.first_seq(a) for a in fa]
    an = [(Fr(0), I(Fr(67761, 100000)), I(Fr(-248835, 100000)), I(CF.LAM * Fr(5, 29)), None, None)]
    for a, u in zip(fa, seqs[1:]):
        an.append((a, nrm_first(u), mx('FX-@%s' % a, 'FX+@%s' % a) + cap('FY@%s' % a), I(CF.LAM * Fr(5, 29)), None, None))
    an = [x[:5] + (nrm_first(diff(seqs[k + 1], seqs[k])) if k + 1 < len(seqs) else None,) for k, x in enumerate(an)]
    c_first = slope_req(an, 'first')
    print('first case: anchors %s ; slope requirement %.6f' % ([str(a) for a in fa], float(c_first)), flush=True)
    # ---- large case
    la = sorted(CF.LARGE); lseq = [CF.large_seq(a) for a in la]
    al_ = []
    for k, (a, u) in enumerate(zip(la, lseq)):
        D = nrm_main(diff(lseq[k + 1], u)) if k + 1 < len(la) else None
        al_.append((a, nrm_main(u), mx('LX-@%s' % a, 'LX+@%s' % a) + cap('LY@%s' % a), mx('LR-@%s' % a, 'LR+@%s' % a), cap('LN@%s' % a), D))
    c_large = slope_req(al_, 'large')
    print('large case: anchors %s ; slope requirement %.6f' % ([str(a) for a in la], float(c_large)), flush=True)
    # ---- near case (Sec. 7): floating point
    c_near = None; near_cert = False
    if os.path.exists('ri_cert7_results.json') and 'c_near' in json.load(open('ri_cert7_results.json')):
        c_near = float(Fr(json.load(open('ri_cert7_results.json'))['c_near'])); near_cert = True
        print('near case (Sec. 7, CERTIFIED by ri_cert7.py): %.6f' % c_near, flush=True)
    elif os.path.exists('ri_refit_t0.73_g4.json'):
        c_near = json.load(open('ri_refit_t0.73_g4.json'))['c_near']
        print('near case (Sec. 7, FLOATING POINT from ri_refit.py, not certified): %.6f' % c_near, flush=True)
    gate('G0 near case certified (ri_cert7.py)', near_cert)
    reqs = [float(c_first), float(c_large)] + ([c_near] if c_near is not None else [])
    c2 = Fr(int(max(reqs) * 10**6) + 1, 10**6)
    print('slope c2\' = %s = %.6f' % (c2, float(c2)), flush=True)
    for nm, an_, kind in (('first', an, 'first'), ('large', al_, 'large')):
        ok, w = check(an_, kind, c2)
        gate('G2 %s case at slope c2\'' % nm, ok, 'largest value %.3e' % float(w))
    # ---- alternative on [0, 51/500]
    A = la[0]; um = CF.his_main(); uA = lseq[0]
    alt = [(Fr(0), I(Fr(1547241039, 2000000000)), I(Fr(-253949899, 100000000)), I(Fr(-315531, 5000000)), I(Fr(-7563, 10000)), nrm_main(diff(uA, um))),
           al_[0]]
    t = litsrc.read('CatalanMeasure/GenD/Signed/RouteI/T4Instance.lean')
    i = t.index('def Cl '); Cl = [int(x) for x in re.findall(r'-?\d+', t[t.index('[', i):t.index(']', i)])]
    Ft = [Fr((2 if k == 0 else 1) * Cl[k], 2**31) for k in range(len(Cl))]
    H = sum((Ft[k]**2 * k for k in range(1, len(Ft))), Fr(0))
    def coef(u, K):
        c, tails = u; out = [Fr(0)] * (K + 1); pw = [(Fr(1), Fr(0))] * len(tails)
        for k in range(1, K + 1):
            pw = [NF.cmul(p, z) for p, (z, r) in zip(pw, tails)]
            out[k] = (c[k - 1] if k <= len(c) else Fr(0)) + sum((NF.cmul(r, p)[0] for p, (z, r) in zip(pw, tails)), Fr(0))
        return out
    cm, cA = coef(um[0], 32), coef(uA[0], 32)
    U0 = sum((Ft[k] * cm[k] for k in range(1, 33)), Fr(0)); UA = sum((Ft[k] * cA[k] for k in range(1, 33)), Fr(0))
    print('phase test: H %.6f (his <= 0.7877), U(his trial) %.6f (his >= 0.0879), U(anchor %s) %.6f, u2 %.5f, %.5f' %
          (float(H), float(U0), A, float(UA), float(cm[2]), float(cA[2])), flush=True)
    oneR = 2 * (1 + Fr(1, 1000) - Fr(5, 6) * Fr(48, 58))
    okp = oko = True; worst = mpf('inf')
    for lo, hi in pieces(Fr(0), A, 2000):
        Eu = excess_bound(alt, c2, lo, hi); al = iv.mpf([FC.lo_(I(lo)), FC.up(I(hi))])
        if Eu <= 0: continue
        s = al / I(A); Us = (1 - s) * I(U0) + s * I(UA); u2 = (1 - s) * I(cm[2]) + s * I(cA[2])
        m1 = I(Ft[0]) / 2 + Us - iv.sqrt(I(H) * iv.mpf(Eu) / 2) - al * I(Ft[0]) / 4 - I(Fr(4752, 10000))
        m2 = 1 - al + u2 - iv.sqrt(iv.mpf(Eu)) - I(oneR)
        okp &= FC.lo_(m1) >= 0; oko &= FC.lo_(m2) >= 0; worst = min(worst, FC.lo_(m1))
    gate('G3 alternative: phase margin on [0, 51/500]', okp, 'smallest margin %.5f' % float(worst))
    gate('G4 alternative: one-margin on [0, 51/500]', oko)
    if os.path.exists('certify_w58_results.json'):
        Wd = json.load(open('certify_w58_results.json')); W = Fr(Wd['W'])
        gate('G5 column weight certified', Wd['fails'] == 0, 'W = %s' % Wd['W'])
        rho = 58 * c2 + W
        print('rho\' = 58 c2\' + W = %.6f ; exponent 53 rho\'/53.16065 = %.4f  (Litsey: 295.85, 294.956)' % (float(rho), float(53 * rho / Fr(5316065, 10**5))))
        # Litsey's payment condition PayW' (GenD/PayW.lean): w = 3/5, d0 = 53, delta = 29/10^8, eta = eta295
        eta = Fr(798775, 10**5) + Fr(220607, 10**4) + Fr(57783, 2500) - Fr(1, 1000); w0, d0, de = Fr(3, 5), 53, Fr(29, 10**8)
        def payw(B):
            k = B / rho
            return (w0 < k and d0 <= (k - w0) * (eta + 2 * d0 * (1 - 3 * de)) and 1 < 2 * (w0 - de * (2 * k - w0))
                    and eta < 2 * d0 and d0 + 4 * d0 * de * k < eta * k)
        B = Fr(int(53 * rho / eta * 100), 100)
        while not payw(B): B += Fr(1, 100)
        gate('G6 PayW\' at B = %s (eta = %s)' % (float(B), float(eta)), payw(B), 'threshold 53 rho\'/(eta - 212 delta) = %.6f' % float(53 * rho / (eta - 4 * d0 * de)))
        print('irrationality exponent: mu(G) <= %.2f' % float(B))
    print('GATE_FAILS = %d' % sum(1 for ok in G if not ok))
if __name__ == '__main__':
    main(*sys.argv[1:2])
