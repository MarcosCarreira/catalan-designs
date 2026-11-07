"""Litsey's 295 version (commit 65cfcc2), design (58,9,3,5,3): the fields of our first and large cases
to certify, with targets.  task(name) -> (Field, domain list [(lo, hi)], splits, target as mpf, info).
Trials: the anchors of anchors295.json (tau = 73/100), rounded to multiples of 2^-60 (newfields).
Column field a log(1 + TAU s) = a log TAU + a log|s + 1/TAU|."""
import os, json, re
from fractions import Fraction as Fr
import numpy as np
from mpmath import mpf, iv
import fieldcert as FC, newfields as NF, litsrc
from litdata import load, Seq
HERE = os.path.dirname(os.path.abspath(__file__))
SLACK = mpf('1e-6')
TAU = Fr(73, 100); ETAU = -1 / TAU; LOGTAU = iv.log(FC.I(TAU))
GL, GR = Fr(-798, 4096), Fr(404, 4096)    # dyadic, covering G58 = {x <= -19501/10^5} u {x >= 98749/10^6}
LAM = Fr(168493357, 10**8)
AN = json.load(open(os.path.join(HERE, 'anchors295.json'))); assert abs(AN['tau'] - float(TAU)) < 1e-12
LARGE = {Fr(a['a']).limit_denominator(1000): a for a in AN['large']}
FIRST = {Fr(a['a']).limit_denominator(1000): a for a in AN['first']}
Pc, P, Vc, V = load()                                          # Cert590 (main trial)
_t = litsrc.read('CatalanMeasure/FirstStrongTrial/Data.lean')
def _blk(name):
    i = _t.index('def %s :' % name); j = _t.index(':=', i) + 2; k = _t.index('\ndef ', j); return _t[j:k]
def _tails(s):
    o = []
    for m in re.finditer(r'⟨([^⟩]*)⟩', s):
        qv = re.findall(r'\((-?\d+(?:\s*/\s*\d+)?) : ℚ\)', m.group(1)); o.append(tuple(Fr(a.replace(' ', '')) for a in qv))
    return o
fPc = [int(x) for x in re.findall(r'-?\d+', _blk('Pc'))]; fVc = [int(x) for x in re.findall(r'-?\d+', _blk('Vc'))]
fP, fV = _tails(_blk('P')), _tails(_blk('V'))
def his_first():
    """his first trial, physical p = 2 * stored"""
    return ([Fr(2 * x, 10**8) for x in fPc], [((t[0], t[1]), (2 * t[2], 2 * t[3])) for t in fP]), \
           ([Fr(x, 10**8) for x in fVc], [((t[0], t[1]), (t[2], t[3])) for t in fV])
def his_main(): return NF.seq_litsey(Pc, P), NF.seq_litsey(Vc, V)
def large_seq(a):
    d = LARGE[a]; return NF.seq_from_theta(d['thp'], P, K=len(Pc)), NF.seq_from_theta(d['thv'], V, K=len(Vc))
def first_seq(a):
    d = FIRST[a]; return NF.seq_from_theta(d['thp'], fP, K=len(fPc)), NF.seq_from_theta(d['thv'], fV, K=len(fVc))
def fseq(u):
    """float evaluator of an exact sequence"""
    c, tails = u; s = Seq([0] * len(c), [(z[0], z[1], r[0], r[1]) for z, r in tails], scale=1)
    s.c = np.array([float(x) for x in c]); return s
def gridmax(fn, lo, hi, n=40000):
    x = np.linspace(float(lo), float(hi), n)[1:-1]; e = np.logspace(-12, -1.5, 300)
    x = np.unique(np.concatenate([x, float(lo) + e * (float(hi) - float(lo)), float(hi) - e * (float(hi) - float(lo))]))
    x = x[(x > float(lo)) & (x < float(hi))]; return float(np.nanmax(fn(x)))
def field(parts, plogs=(), poles=(), ipoles=(), const=Fr(0), cint=None):
    poly, pl, ci = NF.combine(parts)
    if cint is not None: ci = ci + cint
    return FC.Field(poly=poly, plogs=plogs, poles=list(poles) + pl, ipoles=ipoles, const=const, cint=ci)
SQ = lambda c: (-2 * c, 0, 0, 1)                                # -c log(1 + x^2)
def _a(s): return Fr(s)
def task(name):
    kind, a = name.split('@'); a = Fr(a)
    if kind[0] == 'L':
        p, v = large_seq(a); pf, vf = fseq(p), fseq(v)
        if kind in ('LX-', 'LX+'):
            f = field([NF.T_parts(p, Fr(-4)), NF.S_parts(v, Fr(-1))], plogs=[([Fr(11, 29)], 0), ([Fr(3, 29)], 1)], poles=[SQ(Fr(39, 29))])
            fn = lambda x: 11/29*np.log(np.abs(x)) + 3/29*np.log(1-x) - 39/29*np.log(1+x*x) - 4*pf.T(x) - vf.S(x)
            dom = [(Fr(-1), Fr(0))] if kind == 'LX-' else [(Fr(0), Fr(1))]; T = max(gridmax(fn, -1, 0), gridmax(fn, 0, 1))
        elif kind == 'LY':
            f = field([NF.T_parts(v, Fr(2))], plogs=[([Fr(9, 58)], 0), ([Fr(3, 58)], 1), ([a], ETAU)], cint=FC.I(a) * LOGTAU)
            fn = lambda s: 9/58*np.log(s) + 3/58*np.log(1-s) + float(a)*np.log1p(float(TAU)*s) + 2*vf.T(s)
            dom = [(Fr(0), Fr(1))]; T = gridmax(fn, 0, 1)
        elif kind in ('LR-', 'LR+'):
            f = field([NF.T_parts(p, Fr(-2))], poles=[SQ(Fr(53, 58))])
            fn = lambda x: -53/58*np.log(1+x*x) - 2*pf.T(x)
            dom = [(Fr(-1), GL)] if kind == 'LR-' else [(GR, Fr(1))]; T = max(gridmax(fn, -1, float(GL)), gridmax(fn, float(GR), 1))
        elif kind == 'LN':
            u1 = NF.first_coeff(p)
            f = FC.Field(poly=[Fr(0), -u1], plogs=[([Fr(47, 58)], 0)], poles=[SQ(Fr(53, 58))])
            fn = lambda y: -53/58*np.log(1+y*y) + 47/58*np.log(y) - float(u1)*y
            dom = [(Fr(0), Fr(1))]; T = gridmax(fn, 0, 1)
        return f, dom, [], mpf(T) + SLACK, {}
    if kind[0] == 'F':
        p, v = first_seq(a); pf, vf = fseq(p), fseq(v)
        if kind in ('FX-', 'FX+'):
            f = field([NF.T_parts(p, Fr(-2)), NF.S_parts(v, Fr(-1))], plogs=[([Fr(11, 29)], 0), ([Fr(3, 29)], 1)],
                      poles=[(Fr(-49, 29), 0, 0, 1)], ipoles=[(0, -2 * LAM, 0, 1)], const=LAM * Fr(5, 29) - 2 * LAM)
            l = float(LAM)
            fn = lambda x: 11/29*np.log(np.abs(x)) + 3/29*np.log(1-x) - 49/58*np.log(1+x*x) + l*(5/29 - 2*x*x/(1+x*x)) - 2*pf.T(x) - vf.S(x)
            dom = [(Fr(-1), Fr(0))] if kind == 'FX-' else [(Fr(0), Fr(1))]; T = max(gridmax(fn, -1, 0), gridmax(fn, 0, 1))
        else:
            f = field([NF.T_parts(v, Fr(2))], plogs=[([Fr(9, 58)], 0), ([Fr(3, 58)], 1), ([a], ETAU)], cint=FC.I(a) * LOGTAU)
            fn = lambda s: 9/58*np.log(s) + 3/58*np.log(1-s) + float(a)*np.log1p(float(TAU)*s) + 2*vf.T(s)
            dom = [(Fr(0), Fr(1))]; T = gridmax(fn, 0, 1)
        return f, dom, [], mpf(T) + SLACK, {}
    raise KeyError(name)
TASKS = (['%s@%s' % (k, a) for a in sorted(LARGE) for k in ('LX-', 'LX+', 'LY', 'LR-', 'LR+', 'LN')] +
         ['%s@%s' % (k, a) for a in sorted(FIRST) for k in ('FX-', 'FX+', 'FY')])
