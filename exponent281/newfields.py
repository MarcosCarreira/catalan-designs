"""Exact (dyadic-rounded) trial sequences and the new fields as fieldcert.Field objects.

A trial sequence u_k = c_k + Re sum_j r_j z_j^k (k >= 1) is stored as (c: list of Fractions,
tails: list of ((zr, zi), (rr, ri)) Fractions).  Rounding: c_k and r_j to multiples of 2^-60
(z_j are Litsey's rationals, unchanged)."""
import json
from fractions import Fraction as Fr
import numpy as np
from mpmath import iv
import fieldcert as FC

R60 = 2**60
def rnd(x): return Fr(round(float(x) * R60), R60)

def cheb_power(K):
    """integer power-basis coefficients of T_0..T_K"""
    T = [[1], [0, 1]]
    for k in range(2, K + 1):
        a = [0] + [2 * c for c in T[-1]]
        b = T[-2] + [0] * (len(a) - len(T[-2]))
        T.append([x - y for x, y in zip(a, b)])
    return T
_TP = cheb_power(200)

def seq_from_theta(theta, tail_z, K=160):
    c = [rnd(x) for x in theta[:K]]; tails = []; j = K
    for t in tail_z:
        z = (Fr(t[0]), Fr(t[1]))
        if t[1] != 0 or t[3] != 0: r = (rnd(theta[j]), rnd(theta[j + 1])); j += 2
        else: r = (rnd(theta[j]), Fr(0)); j += 1
        tails.append((z, r))
    return c, tails

def seq_litsey(cs, tail, scale=2**40):
    return [Fr(x, scale) for x in cs], [((Fr(t[0]), Fr(t[1])), (Fr(t[2]), Fr(t[3]))) for t in tail]

def seq_add(u, v, a=1, b=1):
    cu, tu = u; cv, tv = v
    n = max(len(cu), len(cv)); cu = cu + [Fr(0)] * (n - len(cu)); cv = cv + [Fr(0)] * (n - len(cv))
    c = [a * x + b * y for x, y in zip(cu, cv)]
    zs = {}
    for z, r in tu: zs[z] = (zs.get(z, (0, 0))[0] + a * r[0], zs.get(z, (0, 0))[1] + a * r[1])
    for z, r in tv: zs[z] = (zs.get(z, (0, 0))[0] + b * r[0], zs.get(z, (0, 0))[1] + b * r[1])
    return c, [(z, (Fr(r[0]), Fr(r[1]))) for z, r in zs.items()]

def cmul(z, w): return (z[0]*w[0] - z[1]*w[1], z[0]*w[1] + z[1]*w[0])
def cinv(z):
    n = z[0]*z[0] + z[1]*z[1]; return (z[0]/n, -z[1]/n)
def ilog_re(rho, w):
    """Re[rho log w] as an interval, w exact complex"""
    a = iv.log(iv.sqrt(FC.I(w[0])**2 + FC.I(w[1])**2)); ar = iv.atan2(FC.I(w[1]), FC.I(w[0]))
    return FC.I(rho[0]) * a - FC.I(rho[1]) * ar

def T_parts(u, w):
    """w * T(u, x) = w sum_k u_k T_k(x)/k : (poly coeffs, poles, const interval)"""
    c, tails = u; poly = [Fr(0)] * (len(c) + 1)
    for k, ck in enumerate(c, start=1):
        if ck == 0: continue
        f = w * ck / k
        for i, a in enumerate(_TP[k]): poly[i] += f * a
    poles = []; const = iv.mpf(0)
    for z, r in tails:
        rho = (-w * r[0] / 2, -w * r[1] / 2)
        p = cmul((1 + z[0]**2 - z[1]**2, 2 * z[0] * z[1]), cinv((2 * z[0], 2 * z[1])))
        poles.append((rho[0], rho[1], p[0], p[1]))
        const += ilog_re(rho, (-2 * z[0], -2 * z[1]))
    return poly, poles, const

def S_parts(u, w):
    """w * S(u, x) = w sum_k u_k x^k / k"""
    c, tails = u; poly = [Fr(0)] + [w * ck / k for k, ck in enumerate(c, start=1)]
    poles = []; const = iv.mpf(0)
    for z, r in tails:
        rho = (-w * r[0], -w * r[1]); p = cinv(z)
        poles.append((rho[0], rho[1], p[0], p[1]))
        const += ilog_re(rho, (-z[0], -z[1]))
    return poly, poles, const

def combine(parts):
    poly = []; poles = []; const = iv.mpf(0)
    for P, Q, C in parts:
        if len(P) > len(poly): poly += [Fr(0)] * (len(P) - len(poly))
        for i, a in enumerate(P): poly[i] += a
        poles += Q; const += C
    return poly, poles, const

def first_coeff(u):
    c, tails = u
    return c[0] + sum(r[0] * z[0] - r[1] * z[1] for z, r in tails)

def normsq(u):
    """sum_k u_k^2 / k as an interval (finite part exact, geometric part in closed form)"""
    c, tails = u; K = len(c)
    fin = Fr(0); pw = [(Fr(1), Fr(0))] * len(tails)
    for k in range(1, K + 1):
        pw = [cmul(p, z) for p, (z, r) in zip(pw, tails)]
        g = sum(cmul(r, p)[0] for p, (z, r) in zip(pw, tails))
        fin += (c[k - 1]**2 + 2 * c[k - 1] * g) / k
    a = [(r[0] / 2, r[1] / 2) for z, r in tails] + [(r[0] / 2, -r[1] / 2) for z, r in tails]
    ws = [z for z, r in tails] + [(z[0], -z[1]) for z, r in tails]
    geo = iv.mpf(0)
    for ai, wi in zip(a, ws):
        for aj, wj in zip(a, ws):
            ww = cmul(wi, wj)
            geo += -ilog_re(cmul(ai, aj), (1 - ww[0], -ww[1]))
    return FC.I(fin) + geo
