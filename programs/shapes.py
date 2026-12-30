#!/usr/bin/env python3
# Integrated tests of the curvature identities (V2) and (7.24) on spaces that are not round. numpy only, about a minute.
# (V2) is the identity (7.11) of version 2.0 of the paper. It is not needed for the proof in version 3.0.
#
# 1. Two bodies made of lumps, given by formulas in coordinates that are harmonic by construction: sqrt(k) k^{ij} = A^{ij} with d_i A^{ij} = 0,
#   A = 1 + (delta Lap - d d) psi + V V phi,   V^i = eps^{ikl} e_k d_l,
# psi = sum of a_m sqrt(b_m^2 + |x-y_m|^2), phi = Gaussian. Then k_ij = cofactor matrix of A, sqrt(det k) = det A. The factor u and the lapse N are
# chosen freely, and the stress tensor is read off from the Einstein tensor of the four-dimensional metric, computed from its second derivatives.
#    These k are not scalar-flat, so (V2) has the additional term sum_a R(k) |X_a|^2/4 on the left side here.
# 2. A scalar-flat metric k that is not round and not conformally flat, see scalar_flat(), without the additional term.
# In both cases N and u are chosen freely, so the matter need not be of a physical kind; the identities do not need this.
# Both sides are computed on a ball |x| < R:
# the left side by Gauss quadrature in the ball, the right side by quadrature over the sphere. No limit is taken, so there is no error from a cut-off.
# Units G = 1. Controls: one wrong sign, weight or a missing term. A control has to be rejected.
import numpy as np
from numpy.polynomial.legendre import leggauss
I3 = np.eye(3)
EPS = np.zeros((3, 3, 3))
for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
    EPS[i, j, k], EPS[i, k, j] = 1, -1
bad = []
def check(name, ok):
    print(('ok      ' if ok else 'FAILED  ') + name, flush=True)
    if not ok:
        bad.append(name)

def radial(x, F, top):
    """derivatives up to order top of f(|x|^2/2), F = [f, f', f'', ...]"""
    x2 = np.einsum('ip,jp->ijp', x, x)
    out = [F[0], x * F[1], I3[:, :, None] * F[1] + x2 * F[2]]
    if top == 4:
        x3 = np.einsum('ijp,kp->ijkp', x2, x)
        d1 = np.einsum('ij,kp->ijkp', I3, x)
        out.append((d1 + d1.transpose(0, 2, 1, 3) + d1.transpose(2, 1, 0, 3)) * F[2] + x3 * F[3])
        dd = np.einsum('ij,kl->ijkl', I3, I3)
        dd = dd + dd.transpose(0, 2, 1, 3) + dd.transpose(0, 3, 2, 1)
        d2 = np.einsum('ij,klp->ijklp', I3, x2)
        six = d2 + d2.transpose(0, 2, 1, 3, 4) + d2.transpose(0, 3, 2, 1, 4) + d2.transpose(2, 1, 0, 3, 4) + d2.transpose(3, 1, 2, 0, 4) + d2.transpose(2, 3, 0, 1, 4)
        out.append(dd[..., None] * F[2] + six * F[3] + np.einsum('ijkp,lp->ijklp', x3, x) * F[4])
    return out
def root(x, b, top):                                                                # sqrt(b^2+|x|^2)
    s = np.sqrt(b * b + (x * x).sum(0))
    return radial(x, [s, 1 / s, -s**-3, 3 * s**-5, -15 * s**-7], top)
def inverse_root(x, b):                                                             # 1/sqrt(b^2+|x|^2)
    s = np.sqrt(b * b + (x * x).sum(0))
    return radial(x, [1 / s, -s**-3, 3 * s**-5], 2)
def gauss(x, w, top):
    f = np.exp(-(x * x).sum(0) / (2 * w))
    return radial(x, [f, -f / w, f / w**2, -f / w**3, f / w**4], top)

class Jet:
    def __init__(s, v, d, h):
        s.v, s.d, s.h = v, d, h
    def __add__(s, o):
        return Jet(s.v + o.v, s.d + o.d, s.h + o.h) if isinstance(o, Jet) else Jet(s.v + o, s.d, s.h)
    __radd__ = __add__
    def __mul__(s, o):
        if not isinstance(o, Jet):
            return Jet(s.v * o, s.d * o, s.h * o)
        m = s.d[:, None] * o.d[None]
        return Jet(s.v * o.v, s.v * o.d + o.v * s.d, s.v * o.h + o.v * s.h + m + m.transpose(1, 0, 2))
    __rmul__ = __mul__
    def __sub__(s, o):
        return s + o * -1.0
    def f(s, f0, f1, f2):                                                           # f(s), derivatives given
        return Jet(f0, f1 * s.d, f1 * s.h + f2 * s.d[:, None] * s.d[None])

def geometry(g):
    """inverse, Christoffel symbols G[a,b,c] = Gamma^a_bc and Ricci tensor of a matrix of jets; if it is 4x4, index 3 is the time"""
    n = len(g)
    P = g[0][0].v.shape[0]
    v = np.array([[g[a][b].v for b in range(n)] for a in range(n)])
    d = np.zeros((n, n, n, P))                                                      # d[e,a,b]
    h = np.zeros((n, n, n, n, P))
    for a in range(n):
        for b in range(n):
            d[:3, a, b] = g[a][b].d
            h[:3, :3, a, b] = g[a][b].h
    gi = np.linalg.inv(v.transpose(2, 0, 1)).transpose(1, 2, 0)
    low = (d.transpose(1, 2, 0, 3) + d.transpose(1, 0, 2, 3) - d) / 2                # low[c,a,b] = (d_b g_ca + d_a g_cb - d_c g_ab)/2
    G = np.einsum('cep,eabp->cabp', gi, low)
    dgi = -np.einsum('aqp,eqrp,rbp->eabp', gi, d, gi)
    dlow = (h.transpose(0, 2, 3, 1, 4) + h.transpose(0, 2, 1, 3, 4) - h) / 2         # dlow[e,c,a,b]
    dG = np.einsum('ecqp,qabp->ecabp', dgi, low) + np.einsum('cqp,eqabp->ecabp', gi, dlow)
    ric = np.einsum('ccabp->abp', dG) - np.einsum('bcacp->abp', dG) + np.einsum('ccep,eabp->abp', G, G) - np.einsum('cbep,eacp->abp', G, G)
    return gi, G, ric

BODIES = {
    'two lumps and a wave': dict(psi=[(.35, 1., (1.2, 0, .3)), (.25, .8, (-1., .7, 0))], phi=(.5, .9, (.3, -.4, .2), (1, 2, 2)),
                                 u=[(.4, 1., (1.2, 0, 0)), (.3, .7, (-1, .5, .4))], N=[(.9, 1.1, (.8, 0, 0)), (1.1, 1., (-.5, .3, .1))]),
    'three lumps': dict(psi=[(.5, 1., (0, 1.5, 0)), (.3, 1.2, (1.3, -1, 0)), (.2, .9, (-1, -1, 1))], phi=(-.6, 1.1, (0, .5, -.5), (2, -1, 2)),
                        u=[(.6, 1., (0, 1.5, .2)), (.5, 1., (1, -1, 0))], N=[(1.5, 1.2, (0, 1, 0)), (1.7, 1., (.4, -.6, .3))]),
}
def fields(B, x):
    P = x.shape[1]
    Av, Ad, Ah = I3[:, :, None] * np.ones(P), np.zeros((3, 3, 3, P)), np.zeros((3, 3, 3, 3, P))   # A^{ij}, d_e A^{ij}, d_e d_f A^{ij}
    for a, b, y in B['psi']:
        D = root(x - np.array(y)[:, None], b, 4)
        for T, X, t in ((D[2], 'v', ''), (D[3], 'd', 'e'), (D[4], 'h', 'ef')):
            W = a * (np.einsum('ij,kk%sp->%sijp' % (t, t), I3, T) - np.einsum('ij%sp->%sijp' % (t, t), T))
            if X == 'v': Av = Av + W
            elif X == 'd': Ad = Ad + W
            else: Ah = Ah + W
    c, w, y, e = B['phi']
    M = np.einsum('ikl,k->il', EPS, np.array(e) / 3.)
    D = gauss(x - np.array(y)[:, None], w, 4)
    Av = Av + c * np.einsum('il,jm,lmp->ijp', M, M, D[2])
    Ad = Ad + c * np.einsum('il,jm,lmep->eijp', M, M, D[3])
    Ah = Ah + c * np.einsum('il,jm,lmefp->efijp', M, M, D[4])
    A = [[Jet(Av[i, j], Ad[:, i, j], Ah[:, :, i, j]) for j in range(3)] for i in range(3)]
    cof = lambda i, j: A[(i + 1) % 3][(j + 1) % 3] * A[(i + 2) % 3][(j + 2) % 3] - A[(i + 1) % 3][(j + 2) % 3] * A[(i + 2) % 3][(j + 1) % 3]
    k = [[cof(i, j) for j in range(3)] for i in range(3)]
    zero = Jet(np.zeros(P), np.zeros((3, P)), np.zeros((3, 3, P)))
    u, l = zero + 1.0, zero
    for a, b, y in B['u']:
        u = u + a * Jet(*inverse_root(x - np.array(y)[:, None], b))
    for a, b, y in B['N']:
        l = l + -a * Jet(*inverse_root(x - np.array(y)[:, None], b))
    N = l.f(np.exp(l.v), np.exp(l.v), np.exp(l.v))
    return k, u, l, N, zero, Av

def stresses(h, N, zero):
    """8 pi rho and 8 pi S^{ij} (upper indices) from the Einstein tensor of -N^2 dt^2 + h"""
    g = [[h[i][j] if i < 3 and j < 3 else zero for j in range(4)] for i in range(4)]
    g[3][3] = N * N * -1.0
    gi, _, ric = geometry(g)
    s = np.einsum('abp,abp->p', gi, ric)
    gv = np.array([[g[a][b].v for b in range(4)] for a in range(4)])
    E = ric - s * gv / 2
    hi = gi[:3, :3]
    S = np.einsum('iap,jbp,abp->ijp', hi, hi, E[:3, :3])
    return E[3, 3] / N.v**2, S, np.einsum('abp,abp->p', hi, E[:3, :3]), hi

def scalar_flat(x):
    """k = e^{2w}(dx^2+dy^2) + (x+4)^2 dz^2 with w harmonic in (x,y): R(k) = 0, not round, not conformally flat; harmonic coordinates log(x+4), y, z"""
    P = x.shape[1]
    zero = Jet(np.zeros(P), np.zeros((3, P)), np.zeros((3, 3, P)))
    c = [Jet(x[i], I3[:, i, None] * np.ones(P), np.zeros((3, 3, P))) for i in range(3)]
    w = .3 * (c[0] * c[0] - c[1] * c[1]) + .4 * c[1] + .2 * c[0] * c[1]              # 2w
    e, r = w.f(np.exp(w.v), np.exp(w.v), np.exp(w.v)), c[0] + 4.0
    k = [[e, zero, zero], [zero, e, zero], [zero, zero, r * r]]
    u, l = zero + 1.0, zero
    for a, b, y in [(.5, 1., (.6, .2, 0)), (.3, .8, (-.5, .4, .7))]:
        u = u + a * Jet(*inverse_root(x - np.array(y)[:, None], b))
    for a, b, y in [(.7, 1.1, (.1, -.6, .3)), (.4, .9, (.5, .5, -.5))]:
        l = l + -a * Jet(*inverse_root(x - np.array(y)[:, None], b))
    return k, u, l, l.f(np.exp(l.v), np.exp(l.v), np.exp(l.v)), zero, [r.f(np.log(r.v), 1 / r.v, -1 / r.v**2), c[1], c[2]]

def densities(data, version):
    """integrand of the left side (with respect to d^3x), the variants for the controls, and the vector of the right side"""
    k, u, l, N, zero, coordinates = data
    P = u.v.shape[0]
    if version == 'q':                                                              # the metric k is N^2 h
        w = (l * -2.0).f(np.exp(-2 * l.v), np.exp(-2 * l.v), np.exp(-2 * l.v))
    else:
        w = u * u * u * u
    h = [[w * k[i][j] for j in range(3)] for i in range(3)]
    rho, S, trS, hi = stresses(h, N, zero)                                           # S with upper indices
    ki, G, ric = geometry(k)
    kv = np.array([[k[i][j].v for j in range(3)] for i in range(3)])
    sq = np.sqrt(np.linalg.det(kv.transpose(2, 0, 1)))
    if coordinates is None:
        dx, d2x = I3[:, :, None] * np.ones(P), np.zeros((3, 3, 3, P))
    else:
        dx, d2x = np.array([f.d for f in coordinates]), np.array([f.h for f in coordinates])
    X = np.einsum('ijp,ajp->aip', ki, dx)                                            # X[a,i] = X_a^i
    H = d2x - np.einsum('cijp,acp->aijp', G, dx)                                     # H[a,i,j] = Hess x^a, lower indices
    H2 = np.einsum('aijp,ikp,jlp,aklp->p', H, ki, ki, H)
    n2 = np.einsum('aip,aip->p', X, dx)
    half_grad = np.einsum('aijp,aip,jlp->lp', H, X, ki)                              # gradient of sum_a |X_a|^2/2
    hv = np.array([[h[i][j].v for j in range(3)] for i in range(3)])
    Y = np.einsum('ijp,ajp->aip', hv, X)
    SXX = np.einsum('ijp,aip,ajp->p', S, Y, Y)                                        # sum_a S(X_a, X_a)
    hXX = np.einsum('aip,aip->p', Y, X)                                              # sum_a h(X_a, X_a)
    error = max(np.abs(np.einsum('ijp,aijp->ap', ki, H)).max(), 0)                    # Lap x^a, must be zero
    R = np.einsum('ijp,ijp->p', ki, ric)
    Xl = np.einsum('aip,ip->ap', X, l.d)
    if version == 'q':
        mat = (trS * hXX - SXX) * sq
        left = (H2 + 2 * (Xl**2).sum(0)) * sq - mat
        return [left, left + 2 * mat, left - (Xl**2).sum(0) * sq], half_grad * sq, error, R
    dl, ds = l.d, 2 * u.d / u.v
    Xs = np.einsum('aip,ip->ap', X, ds)
    ip = lambda a, b: np.einsum('ijp,ip,jp->p', ki, a, b)
    cross = np.einsum('aijp,aip,jp->p', H, X, np.einsum('ijp,jp->ip', ki, dl + ds))    # Hess x^a(X_a, grad(lam+sigma))
    not_raised = np.einsum('aijp,aip,jp->p', H, X, dl + ds)                           # the same with d(lam+sigma) in place of the gradient
    quad = (-Xl**2 + 2 * Xs * Xl + Xs**2).sum(0) - (ip(ds, dl) + ip(ds, ds) / 2) * n2
    mat = SXX - trS * hXX / 2
    left = (H2 - cross - quad + mat) * sq
    if coordinates is None:                                                         # these k are not scalar-flat
        left = left + R * n2 / 4 * sq
    flux = (half_grad - np.einsum('ap,aip->ip', Xl + Xs, X)) * sq
    return [left, left - 2 * mat * sq, left + cross * sq, left - trS * hXX / 2 * sq, left + (cross - not_raised) * sq], flux, error, R

def sphere(nt, nf):
    m, w = leggauss(nt)
    f = 2 * np.pi * np.arange(nf) / nf
    M, Fi = np.meshgrid(m, f, indexing='ij')
    s = np.sqrt(1 - M**2)
    return np.array([s * np.cos(Fi), s * np.sin(Fi), M]).reshape(3, -1), np.repeat(w, nf) * 2 * np.pi / nf
def both_sides(data, version, R, nr, nt):
    n, wn = sphere(nt, 2 * nt)
    r, wr = leggauss(nr)
    r, wr = R * (1 + r) / 2, wr * R / 2
    tot, err, curv = 0, 0, 0
    for ri, wi in zip(r, wr):
        D, _, e, Rk = densities(data(ri * n), version)
        err, curv = max(err, e), max(curv, np.abs(Rk).max())
        tot = tot + np.array([(d * wn).sum() for d in D]) * wi * ri * ri
    return tot, flux_at(data, version, R, nt), err, curv
def flux_at(data, version, R, nt):
    n, wn = sphere(nt, 2 * nt)
    return ((densities(data(R * n), version)[1] * n).sum(0) * wn).sum() * R * R

if __name__ == '__main__':
    names = {'k': ('wrong sign of the stresses', 'the term Hess x^a(X_a, grad(lam+sigma)) missing', 'trace weight 1 instead of 1/2',
                   'd(lam+sigma) instead of the gradient, index not raised'),
             'q': ('wrong sign of the stresses', 'factor 1 instead of 2 at (X_a lam)^2')}
    tests = []
    for name, B in BODIES.items():
        data = lambda x, B=B: fields(B, x)[:5] + (None,)
        tests += [(name, data, 'k', 6.0), (name, data, 'q', 6.0)]
    tests += [('scalar-flat k, R = 1', scalar_flat, 'k', 1.0), ('scalar-flat k, R = 2', scalar_flat, 'k', 2.0)]
    for name, data, version, R in tests:
        eq = '(V2)' if version == 'k' else '(7.24)'
        c = both_sides(data, version, R, 36, 28)
        (v, *w), F, err, curv = both_sides(data, version, R, 56, 44)
        print('%s, %s: ball %.10f, sphere %.10f, relative difference %.1e (coarse grid %.1e), largest |R(k)| %.1e'
              % (name, eq, v, F, abs(v / F - 1), abs(c[0][0] / c[1] - 1), curv))
        check('the coordinates are harmonic', err < 1e-12)
        check(eq + ' on the ball, ' + name, abs(v / F - 1) < 1e-9)
        if data is scalar_flat:
            check('R(k) = 0, no additional term is used', curv < 1e-12)
        for q, z in zip(names[version], w):
            check('control rejected: %s (%.4f instead of 1)' % (q, z / F), abs(z / F - 1) > 1e-3)
    for name, B in BODIES.items():
        data = lambda x: fields(B, x)[:5] + (None,)
        a1 = sum(p[0] for p in B['psi'])                                            # G M(k) = a', and a = a'+2b by the choice of N
        b2 = 2 * sum(p[0] for p in B['u'])
        assert abs(sum(p[0] for p in B['N']) - a1 - b2) < 1e-12
        t = [flux_at(data, 'k', R, 24) / (12 * np.pi * a1) - 1 for R in (1e3, 1e4)]
        print('%s: boundary term/(12 pi M(k)) - 1 = %.2e, %.2e at R = 1e3, 1e4' % (name, *t))
        check('boundary term tends to 12 pi M(k), ' + name, abs(t[1]) < 1e-3 and abs(t[0] / t[1] - 10) < .5)
        check('Bochner flux tends to 16 pi M(k), ' + name, abs(flux_at(data, 'q', 1e4, 24) / (16 * np.pi * a1) - 1) < 1e-2)
    print('RESULT ' + ('ALL CHECKS PASSED' if not bad else 'SOME CHECKS FAILED'))
    raise SystemExit(1 if bad else 0)
