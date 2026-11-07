"""Parse Litsey's D58 case-2 trial data (Cert590/Data.lean) as text and evaluate
the fields X, Y, F1 and the norm in floating point.  Data are read, never executed."""
import re, sys
from fractions import Fraction as Fr
import numpy as np

S40 = 2.0**40
DATA = 'CatalanMeasure/GenD/DesignInstance/PositiveCert/Data.lean'   # 65cfcc2 location of Cert590

def _block(txt, name):
    i = txt.index('def %s :' % name)
    j = txt.index(':=', i) + 2
    depth = 0
    for k in range(j, len(txt)):
        if txt[k] == '[': depth += 1
        elif txt[k] == ']':
            depth -= 1
            if depth == 0: return txt[j:k+1]
    raise ValueError(name)

def _ints(s):
    return [int(t) for t in re.findall(r'-?\d+', s)]

def _tails(s):
    out = []
    for m in re.finditer(r'⟨([^⟩]*)⟩', s):
        q = re.findall(r'\((-?\d+(?:/\d+)?) : ℚ\)', m.group(1))
        assert len(q) == 4, m.group(0)
        out.append(tuple(Fr(a) for a in q))
    return out

def load(path=DATA):
    import litsrc
    txt = litsrc.read(path)
    Pc = _ints(_block(txt, 'Pc')); Vc = _ints(_block(txt, 'Vc'))
    P = _tails(_block(txt, 'P')); V = _tails(_block(txt, 'V'))
    return Pc, P, Vc, V

class Seq:
    def __init__(self, cs, tail, scale=S40):
        self.c = np.array(cs, float) / scale
        self.z = np.array([complex(t[0], t[1]) for t in tail])
        self.r = np.array([complex(t[2], t[3]) for t in tail])
    def coeff(self, K):
        k = np.arange(1, K + 1)
        u = np.zeros(K); u[:min(K, len(self.c))] = self.c[:K]
        u += (self.r[None, :] * self.z[None, :] ** k[:, None]).sum(1).real
        return u
    def normsq(self):
        # sum_k u_k^2/k, finite part exact up to len(c), geometric part in closed form
        K = len(self.c); k = np.arange(1, K + 1)
        g = (self.r[None, :] * self.z[None, :] ** k[:, None]).sum(1).real
        fin = np.sum((self.c ** 2 + 2 * self.c * g) / k)
        a = np.concatenate([self.r, self.r.conj()]) / 2
        w = np.concatenate([self.z, self.z.conj()])
        geo = -(a[:, None] * a[None, :] * np.log(1 - w[:, None] * w[None, :])).sum().real
        return fin + geo
    def T(self, x):
        x = np.asarray(x, float); out = np.zeros_like(x)
        Tm, Tk = np.ones_like(x), x.copy()
        for k in range(1, len(self.c) + 1):
            out += self.c[k - 1] * Tk / k
            Tm, Tk = Tk, 2 * x * Tk - Tm
        for z, r in zip(self.z, self.r):
            out += (-0.5 * r * np.log(1 - 2 * x * z + z * z)).real
        return out
    def S(self, x):
        x = np.asarray(x, float); out = np.zeros_like(x)
        for k in range(1, len(self.c) + 1):
            out += self.c[k - 1] * x ** k / k
        for z, r in zip(self.z, self.r):
            out += (-r * np.log(1 - x * z)).real
        return out

# design (58,9,3,5,3), case with doubled interaction
AA, BH, GH, GD = 11/29, 3/29, 39/29, 53/58
B0, Q0 = 9/58, 3/58
GSTAR = 401/2500

def Xf(p, v, x):
    return (AA*np.log(np.abs(x)) + BH*np.log(1-x) - GH*np.log(1+x*x)
            - 4*p.T(x) - v.S(x))

def Yf(v, s, a=0.0, z=1.0):
    return B0*np.log(s) + Q0*np.log(1-s) + 2*v.T(s) + a*np.log(1+z*s)

def F1f(p, x):
    return -GD*np.log(1+x*x) - 2*p.T(x)

def grid_pm1(n=200000):
    th = np.linspace(0, np.pi, n)[1:-1]
    x = np.cos(th)
    e = np.logspace(-12, -1, 4000)
    return np.unique(np.concatenate([x, 1-e, -1+e, e, -e]))

if __name__ == '__main__':
    Pc, P, Vc, V = load()
    p, v = Seq(Pc, P), Seq(Vc, V)
    print('lengths', len(Pc), len(P), len(Vc), len(V), flush=True)
    N = 2*p.normsq() + 0.5*v.normsq()
    print('norm 2|p|^2+|v|^2/2 = %.6f   (paper 0.77363)' % N, flush=True)
    x = grid_pm1(); x = x[np.abs(x) > 0]
    X = Xf(p, v, x); print('sup X ~ %.6f at %.5f  (paper -0.96450499)' % (X.max(), x[X.argmax()]), flush=True)
    s = x[(x > 0) & (x < 1)]
    Y = Yf(v, s); print('sup Y ~ %.6f at %.5f  (paper -1.57499400)' % (Y.max(), s[Y.argmax()]), flush=True)
    xr = x[np.abs(x) >= GSTAR]
    F = F1f(p, xr); print('sup F1 ~ %.6f at %.5f  (paper -0.0631062)' % (F.max(), xr[F.argmax()]), flush=True)
    print('u_1 = %.5f (paper >= 0.18)' % p.coeff(1)[0], flush=True)
