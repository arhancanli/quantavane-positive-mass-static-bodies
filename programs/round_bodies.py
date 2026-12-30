#!/usr/bin/env python3
# Tests of the integrated identities (7.21) and (V2) on six round classical bodies, some of them strong. numpy and scipy, about a minute.
#
# The coordinates are harmonic for the space metric h itself, x^a = F(x) n^a, where x is the isotropic radius. F is
# found by solving (u^2 x^2 F')' = 2 u^2 F numerically. Units G = 1.
#   star: u = 1+f, N = (1-f)/(1+f), f = f0/sqrt(1+x^2)            (perfect fluid)
#   dust: u^2 = 1+a/sqrt(1+x^2), N = u^-2                         (extremally charged dust)
#   (I)   (7.21): int ( |Hess x^1|^2/|dx^1| + 16 pi rho |dx^1| ) = 16 pi M
#   (II)  (V2), (7.20) of version 2.0, not needed any more: sum_a int ( |Hess x^a|^2 - Hess x^a(X_a, dlam) + (X_a lam)^2 + 8 pi (S_ij + (rho-S)h_ij/2) X_a^i X_a^j ) = 12 pi M
# The integrals run to the isotropic radius X = 4000. The missing part beyond X was computed by hand from the field far away:
#   (I/16 pi M - 1) X/M = -7/8 (star), -11/8 (dust);  (II/12 pi M - 1) X/M = -5/2 (star), -17/6 (dust).
# Controls: a missing term and a wrong sign have to be rejected.
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp
X = 4000.0
bad = []
def check(name, ok):
    print(('ok      ' if ok else 'FAILED  ') + name, flush=True)
    if not ok:
        bad.append(name)
def body(kind, p):
    s = lambda x: np.sqrt(1 + x * x)
    if kind == 'star':
        u2 = lambda x: (1 + p / s(x))**2
        du2 = lambda x: -2 * (1 + p / s(x)) * p * x / s(x)**3
        dlam = lambda x: p * x / s(x)**3 * (1 / (1 - p / s(x)) + 1 / (1 + p / s(x)))
        return u2, du2, dlam, 2 * p, s
    return lambda x: 1 + p / s(x), lambda x: -p * x / s(x)**3, lambda x: p * x / s(x)**3 / (1 + p / s(x)), p, s
def run(kind, p):
    u2, du2, dlam, M, s = body(kind, p)
    def rhs(t, y):                                                                  # t = log x, y = (F, x F')
        x = np.exp(t)
        return [y[1], 2 * y[0] - y[1] - x * du2(x) / u2(x) * y[1]]
    t0, t1 = np.log(1e-6), np.log(X)
    sol = solve_ivp(rhs, (t0, t1), [1e-6, 1e-6], method='DOP853', rtol=1e-12, atol=1e-16, dense_output=True)
    norm = sol.y[1, -1] / X
    mu, wt = leggauss(60)
    t = np.linspace(t0, t1, 20001)
    x = np.exp(t)
    F, q = sol.sol(t) / norm
    P, Px, Fx = u2(x), du2(x), q / x
    Fxx = (2 * F - 2 * x * Fx - x * x * Px / P * Fx) / x**2
    Fs, Fss = Fx / P, (Fxx / P - Px * Fx / P**2) / P                                  # derivatives with respect to arc length
    R, Rs, l = x * P, (P + x * Px) / P, dlam(x) / P                                   # area radius
    c, b = Fs / R - F * Rs / R**2, Fs * Rs / R - F / R**2                             # c = (F/R)', b = tangential part of the Hessian
    if kind == 'star':
        f = p / s(x)
        rho = 3 * p * s(x)**-5 / (2 * np.pi * np.sqrt(P)**5)
        rad = tan = rho * f / (3 * (1 - f))
    else:
        e = l * l / (8 * np.pi)
        rho, rad, tan = 3 * p * s(x)**-5 / (4 * np.pi * P**3) + e, -e, e
    S = rad + 2 * tan
    matter = 8 * np.pi * ((rad + (rho - S) / 2) * Fs**2 + (tan + (rho - S) / 2) * 2 * F * F / R**2)
    vol = 4 * np.pi * R * R * P * x                                                  # times dt
    hess2 = Fss**2 + 4 * c * c + 2 * b * b
    two = hess2 + (l * Fs)**2 - l * (Fss * Fs + 2 * (F / R) * c) + matter
    m2 = mu[:, None]**2
    w = np.sqrt(m2 * Fs**2 + (1 - m2) * F * F / R**2)
    H1 = m2 * Fss**2 + 2 * c * c * (1 - m2) + 2 * m2 * b * b
    one = wt @ (H1 / w + 16 * np.pi * rho * w) / 2
    simpson = np.ones(len(t))
    simpson[1:-1:2], simpson[2:-1:2] = 4, 2
    simpson *= (t[1] - t[0]) / 3
    total = lambda d: float(simpson @ (d * vol))
    I, II = total(one) / (16 * np.pi * M), total(two) / (12 * np.pi * M)
    no_tangential = total(two + 2 * l * (F / R) * c) / (12 * np.pi * M)
    sign = total(two - 2 * matter) / (12 * np.pi * M)
    m = total(wt @ (rho * w) / 2) / M
    name = '%s %.1f' % (kind, p)
    e1, e2 = (-7 / 8, -5 / 2) if kind == 'star' else (-11 / 8, -17 / 6)
    d1, d2 = ((v - 1) * X / M for v in (I, II))
    print('%s: (I) %.6f, (II) %.6f; difference from 1 times X/M: %.4f, %.4f; int rho |dx^1| = %.4f M' % (name, I, II, d1, d2, m))
    check('(I) and (II) up to the part beyond X, ' + name, abs(d1 - e1) < .02 and abs(d2 - e2) < .04)
    check('control rejected: (II) without the tangential part of Hess x^a(X_a, dlam), %s (%.3f)' % (name, no_tangential), abs(no_tangential - 1) > .02)
    check('control rejected: (II) with the wrong sign of the matter, %s (%.3f)' % (name, sign), abs(sign - 1) > .02)
for p in (.1, .5, .7):
    run('star', p)
for p in (.1, 1., 10.):
    run('dust', p)
print('RESULT ' + ('ALL CHECKS PASSED' if not bad else 'SOME CHECKS FAILED'))
raise SystemExit(1 if bad else 0)
