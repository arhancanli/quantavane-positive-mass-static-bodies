#!/usr/bin/env python3
# Exact checks of the formulas for rotating bodies (metrics with a shift). Python 3.9 or newer, standard library only, under a minute.
# Functions are represented by value, gradient and Hessian at one point, with random fractions. Units 8 pi G = 1. Numbers in brackets
# are equations of the paper.
#
# Part 1: field equations on maximal slices (7.1), (7.2), (7.3), (7.5) and the pointwise identity (3.11), from the Einstein tensor of
#         the four-dimensional metric.
# Part 2: the operator D with shift: transpose, change of slicing and (4.5), kernel with frozen coefficients (5.6), splittings (5.11),
#         (5.12), identity (8.4), sector (4.2).
# Part 3: boundary terms in the mass formula (7.8).
# Part 4: the rotating examples (1.13): maximal slices, (8.8), momentum linear and density and stresses even in the rotation, angular
#         momentum; the energy condition at sample points for one choice of numbers (floating point).
# Controls: the same tests with one wrong sign or factor. A control has to be rejected at every metric.
# The estimates of the paper are not checked by this program.
import random
from fractions import Fraction as Fr
random.seed(31122026)
R3, TESTS = range(3), 6
bad = []
def check(name, ok):
    print(('ok      ' if ok else 'FAILED  ') + name, flush=True)
    if not ok:
        bad.append(name)
def control(name, passed):
    check('control rejected: ' + name, not passed)

class Jet:
    __slots__ = ('v', 'd', 'h')
    def __init__(self, v, d=None, h=None):
        self.v = Fr(v)
        self.d = list(d) if d else [Fr(0)] * 3
        self.h = [list(r) for r in h] if h else [[Fr(0)] * 3 for _ in R3]
    def __add__(self, o):
        o = jet(o)
        return Jet(self.v + o.v, [a + b for a, b in zip(self.d, o.d)], [[a + b for a, b in zip(p, q)] for p, q in zip(self.h, o.h)])
    __radd__ = __add__
    def __neg__(self):
        return self * -1
    def __sub__(self, o):
        return self + jet(o) * -1
    def __rsub__(self, o):
        return jet(o) - self
    def __mul__(self, o):
        o = jet(o)
        return Jet(self.v * o.v, [self.v * o.d[i] + o.v * self.d[i] for i in R3],
                   [[self.v * o.h[i][j] + o.v * self.h[i][j] + self.d[i] * o.d[j] + self.d[j] * o.d[i] for j in R3] for i in R3])
    __rmul__ = __mul__
    def inv(self):
        w = 1 / self.v
        return Jet(w, [-w * w * a for a in self.d], [[2 * w**3 * self.d[i] * self.d[j] - w * w * self.h[i][j] for j in R3] for i in R3])
def jet(x):
    return x if isinstance(x, Jet) else Jet(x)
def D(f, i):
    """derivative d_i f, known with its gradient only"""
    return Jet(f.d[i], f.h[i])
def number(s=10):
    return Fr(random.randint(-9, 9), s)
def random_jet(value=None, s=10):
    h = [[Fr(0)] * 3 for _ in R3]
    for i in R3:
        for j in range(i, 3):
            h[i][j] = h[j][i] = number(s)
    return Jet(number(s) if value is None else value, [number(s) for _ in R3], h)
def inverse(m):
    n = len(m)
    a = [list(r) + [Fr(int(i == j)) for j in range(n)] for i, r in enumerate(m)]
    for c in range(n):
        p = next(r for r in range(c, n) if a[r][c] != 0)
        a[c], a[p] = a[p], a[c]
        a[c] = [x / a[c][c] for x in a[c]]
        for r in range(n):
            if r != c:
                a[r] = [x - a[r][c] * y for x, y in zip(a[r], a[c])]
    return [r[n:] for r in a]
def geometry(g, var):
    """inverse metric, Christoffel symbols gam[c][a][b], Ricci tensor; var[a] is the variable of index a, None if nothing depends on it"""
    R = range(len(g))
    d = lambda f, a: Fr(0) if var[a] is None else f.d[var[a]]
    dd = lambda f, a, b: Fr(0) if var[a] is None or var[b] is None else f.h[var[a]][var[b]]
    gi = inverse([[g[a][b].v for b in R] for a in R])
    low = [[[(d(g[c][a], b) + d(g[c][b], a) - d(g[a][b], c)) / 2 for b in R] for a in R] for c in R]
    gam = [[[sum(gi[c][e] * low[e][a][b] for e in R) for b in R] for a in R] for c in R]
    dgi = [[[-sum(gi[a][p] * d(g[p][q], e) * gi[q][b] for p in R for q in R) for b in R] for a in R] for e in R]
    def dgam(e, c, a, b):
        return sum(dgi[e][c][q] * low[q][a][b] + gi[c][q] * (dd(g[q][a], b, e) + dd(g[q][b], a, e) - dd(g[a][b], q, e)) / 2 for q in R)
    ric = [[sum(dgam(c, c, a, b) - dgam(b, c, a, c) for c in R)
            + sum(gam[c][c][e] * gam[e][a][b] - gam[c][b][e] * gam[e][a][c] for c in R for e in R) for b in R] for a in R]
    return gi, gam, ric
def trace(gi, t):
    return sum(gi[i][j] * t[i][j] for i in range(len(gi)) for j in range(len(gi)))
def equal(a, b):
    return all(a[i][j] == b[i][j] for i in R3 for j in R3)
def metric_with_root():
    """random symmetric A, metric k = cofactor matrix of A, k^{ij} = A^{ij}/det A, sqrt(det k) = det A"""
    A = [[None] * 3 for _ in R3]
    for i in R3:
        for j in range(i, 3):
            A[i][j] = A[j][i] = random_jet(1 + Fr(random.randint(1, 9), 10) if i == j else number(30))
    m = lambda i, j: A[(i + 1) % 3][(j + 1) % 3] * A[(i + 2) % 3][(j + 2) % 3] - A[(i + 1) % 3][(j + 2) % 3] * A[(i + 2) % 3][(j + 1) % 3]
    k = [[m(i, j) for j in R3] for i in R3]
    root = sum((A[0][j] * k[0][j] for j in R3), Jet(0))
    return k, [[A[i][j] * root.inv() for j in R3] for i in R3], root
def divergence_free(size=20):
    """random w^i with d_i w^i = 0 to first order"""
    w = [random_jet(None, size) for _ in R3]
    w[0].d[0] = -w[1].d[1] - w[2].d[2]
    for e in (1, 2):
        w[0].h[0][e] = w[0].h[e][0] = -w[1].h[1][e] - w[2].h[2][e]
    w[0].h[0][0] = -w[1].h[1][0] - w[2].h[2][0]
    return w
def spacetime(N, b, h):
    bl = [sum((h[i][j] * b[j] for j in R3), Jet(0)) for i in R3]
    g = [[h[i][j] if i < 3 and j < 3 else Jet(0) for j in range(4)] for i in range(4)]
    g[3][3] = sum((bl[i] * b[i] for i in R3), Jet(0)) - N * N
    for i in R3:
        g[i][3] = g[3][i] = bl[i]
    return g
def matter(N, b, h):
    """rho, J_i, S_ij of the Einstein tensor with 8 pi G = 1"""
    g = spacetime(N, b, h)
    g4, _, ric = geometry(g, [0, 1, 2, None])
    s = trace(g4, ric)
    G = [[ric[a][c] - g[a][c].v * s / 2 for c in range(4)] for a in range(4)]
    e = [-b[i].v / N.v for i in R3] + [1 / N.v]
    return (sum(G[a][c] * e[a] * e[c] for a in range(4) for c in range(4)), [-sum(G[a][i] * e[a] for a in range(4)) for i in R3],
            [[G[i][j] for j in R3] for i in R3], G, g4)
def lie(b, T):
    """Lie derivative of a symmetric covariant tensor; first derivatives of the result are right if second ones of T and b are"""
    return [[sum((b[l] * D(T[i][j], l) + T[l][j] * D(b[l], i) + T[i][l] * D(b[l], j) for l in R3), Jet(0)) for j in R3] for i in R3]
def extrinsic(N, b, h):
    L = lie(b, h)
    return [[L[i][j] * N.inv() * Fr(1, 2) for j in R3] for i in R3]

# ---------------------------------------------------------------- Part 1
names = ['maximal slices: trace of K and its gradient vanish', '(7.1) Hamiltonian constraint', '(7.1) momentum constraint', '(7.1) lapse equation',
         '(7.2) Ricci tensor of space', '(7.3) equation for u', '(7.5) Ricci tensor of k', '(3.11) contraction with a variation of the metric']
wrong = ['(7.1) with the opposite sign of |K|^2', '(7.1) with the opposite sign of J', '(7.2) with the opposite sign of the Lie derivative of K',
         '(7.5) with |K|^2/2 instead of |K|^2/4', '(3.11) with the opposite sign of J']
good, passed = [0] * len(names), [0] * len(wrong)
for _ in range(TESTS):
    k, ki, root = metric_with_root()
    u, N = random_jet(Fr(13, 10)), random_jet(Fr(9, 5))
    u4 = u * u * u * u
    h = [[u4 * k[i][j] for j in R3] for i in R3]
    rooth = u4 * u * u * root
    b = [w * rooth.inv() for w in divergence_free()]
    rho, J, S, G, g4 = matter(N, b, h)
    hi, gam, rh = geometry(h, [0, 1, 2])
    K = extrinsic(N, b, h)
    hij = [[ki[i][j] * u4.inv() for j in R3] for i in R3]
    trK = sum((hij[i][j] * K[i][j] for i in R3 for j in R3), Jet(0))
    good[0] += trK.v == 0 and trK.d == [0, 0, 0]
    K0 = [[K[i][j].v for j in R3] for i in R3]
    up = [[sum(hi[i][l] * K0[l][j] for l in R3) for j in R3] for i in R3]
    K2 = sum(up[i][j] * up[j][i] for i in R3 for j in R3)
    KK = [[sum(K0[i][l] * up[l][j] for l in R3) for j in R3] for i in R3]
    trS, Rh = trace(hi, S), trace(hi, rh)
    good[1] += Rh == K2 + 2 * rho
    passed[0] += Rh == -K2 + 2 * rho
    div = [sum(hi[j][l] * (K[i][j].d[l] - sum(gam[p][l][i] * K0[p][j] + gam[p][l][j] * K0[i][p] for p in R3)) for j in R3 for l in R3) for i in R3]
    good[2] += div == J
    passed[1] += div == [-x for x in J]
    HN = [[N.h[i][j] - sum(gam[c][i][j] * N.d[c] for c in R3) for j in R3] for i in R3]
    good[3] += trace(hi, HN) == N.v * (K2 + (rho + trS) / 2)
    LK = lie(b, K)
    def ric_h(sign):
        return [[HN[i][j] / N.v - sign * LK[i][j].v / N.v + 2 * KK[i][j] + S[i][j] + (rho - trS) * h[i][j].v / 2 for j in R3] for i in R3]
    good[4] += equal(rh, ric_h(1))
    passed[2] += equal(rh, ric_h(-1))
    k0, gk, rk = geometry(k, [0, 1, 2])
    Rk = trace(k0, rk)
    hess = lambda f: [[f.h[i][j] - sum(gk[c][i][j] * f.d[c] for c in R3) for j in R3] for i in R3]
    hu, hN = hess(u), hess(N)
    good[5] += trace(k0, hu) == Rk * u.v / 8 - (K2 + 2 * rho) * u.v**5 / 8
    lam, sig = [x / N.v for x in N.d], [2 * x / u.v for x in u.d]
    dot = lambda x, y: sum(k0[i][j] * x[i] * y[j] for i in R3 for j in R3)
    c = dot(sig, lam) + dot(sig, sig) / 2 + Rk / 4                                    # Rk/4: additional term, because this k is not scalar-flat
    def ric_k(q):
        return [[2 * hu[i][j] / u.v - sig[i] * sig[j] / 2 + hN[i][j] / N.v - sig[i] * sig[j] - sig[i] * lam[j] - lam[i] * sig[j] + c * k[i][j].v
                 + S[i][j] - trS * h[i][j].v / 2 - LK[i][j].v / N.v + 2 * KK[i][j] - q * K2 * h[i][j].v for j in R3] for i in R3]
    good[6] += equal(rk, ric_k(Fr(1, 4)))
    passed[3] += equal(rk, ric_k(Fr(1, 2)))
    dN, db, dh = number() + 1, [number() + 1 for _ in R3], [[Fr(0)] * 3 for _ in R3]
    for i in R3:
        for j in range(i, 3):
            dh[i][j] = dh[j][i] = number()
    t = Jet(0, [1, 0, 0])                                                             # only first derivatives in t are used
    dg = spacetime(N.v + t * dN, [b[i].v + t * db[i] for i in R3], [[h[i][j].v + t * dh[i][j] for j in R3] for i in R3])
    left = N.v / 2 * sum(g4[a][p] * g4[e][q] * G[p][q] * dg[a][e].d[0] for a in range(4) for e in range(4) for p in range(4) for q in range(4))
    Sdh = sum(hi[i][p] * hi[j][q] * S[p][q] * dh[i][j] for i in R3 for j in R3 for p in R3 for q in R3)
    Jdb = sum(J[i] * db[i] for i in R3)
    good[7] += left == -rho * dN + Jdb + N.v * Sdh / 2
    passed[4] += left == -rho * dN - Jdb + N.v * Sdh / 2
for n, c in zip(names, good):
    check('%s: %d of %d random metrics' % (n, c, TESTS), c == TESTS)
for n, c in zip(wrong, passed):
    check('control rejected: %s: passes at %d of %d metrics' % (n, c, TESTS), c == 0)

# ---------------------------------------------------------------- Part 2
class Operator:
    """coefficients v, g^{ij}, b^i = beta^i/N^2, c as jets; no condition on the slices"""
    def __init__(self):
        h, hi, root = metric_with_root()
        N = random_jet(Fr(17, 10))
        beta = [random_jet(None, 20) + Fr(1, 7) for _ in R3]
        n2 = (N * N).inv()
        self.N, self.beta, self.h = N, beta, h
        self.v, self.c, self.b = N * root, n2, [x * n2 for x in beta]
        self.g = [[hi[i][j] - beta[i] * beta[j] * n2 for j in R3] for i in R3]
def apply(o, w, f, b=None, c=None):
    """v D f at the point, for the frequency w"""
    b, c = b or o.b, c or o.c
    main = -sum(D(o.v * o.g[i][j], i).v * f.d[j] + (o.v * o.g[i][j]).v * f.h[i][j] for i in R3 for j in R3)
    drift = sum((o.v * b[i] * f).d[i] + (o.v * b[i]).v * f.d[i] for i in R3)
    return main + w * drift + w * w * (c * o.v * f).v
good, passed = [0] * 6, [0] * 6
for _ in range(TESTS):
    o, w = Operator(), number(7) + 2
    f, q, p = random_jet(0), random_jet(Fr(3, 2)), random_jet(Fr(4, 3))
    # transpose: q v D_w p - p v D_{-w} q is a divergence
    cur = sum(D(o.v * o.g[i][j], i).v * (p.v * q.d[j] - q.v * p.d[j]) + (o.v * o.g[i][j]).v * (p.v * q.h[i][j] - q.v * p.h[i][j])
              for i in R3 for j in R3) + 2 * w * sum((o.v * o.b[i] * p * q).d[i] for i in R3)
    good[0] += q.v * apply(o, w, p) - p.v * apply(o, -w, q) == cur
    passed[0] += q.v * apply(o, w, p) - p.v * apply(o, w, q) == cur
    # conjugation with exp(w f), f = 0 at the point
    ex = Jet(1, [w * x for x in f.d], [[w * f.h[i][j] + w * w * f.d[i] * f.d[j] for j in R3] for i in R3])
    grad = [sum((o.g[i][j] * D(f, j) for j in R3), Jet(0)) for i in R3]
    b1 = [o.b[i] - grad[i] for i in R3]
    def c1(s):
        return o.c.v + 2 * sum(o.b[i].v * f.d[i] for i in R3) - s * sum(grad[i].v * f.d[i] for i in R3)
    good[1] += apply(o, w, ex * p) == apply(o, w, p, b=b1, c=Jet(c1(1)))
    passed[1] += apply(o, w, ex * p) == apply(o, w, p, b=b1, c=Jet(c1(-1)))
    # frozen coefficients: (d_r + D_z) exp(...) = 0, divided by the exponential
    z = Operator()
    g, bz = [[z.g[i][j].v for j in R3] for i in R3], [x.v for x in z.b]
    gc = inverse(g)
    nu2 = z.N.v**2 - sum(z.h[i][j].v * z.beta[i].v * z.beta[j].v for i in R3 for j in R3)
    y, r = [number(3) + 1 for _ in R3], Fr(random.randint(1, 9), 5)
    def heat(sign):
        L = [-sum(gc[i][j] * y[j] for j in R3) / (2 * r) + sign * w * sum(gc[i][j] * bz[j] for j in R3) for i in R3]
        dr = -Fr(3, 2) / r + sum(gc[i][j] * y[i] * y[j] for i in R3 for j in R3) / (4 * r * r) - w * w / nu2
        return dr - sum(g[i][j] * (L[i] * L[j] - gc[i][j] / (2 * r)) for i in R3 for j in R3) + 2 * w * sum(bz[i] * L[i] for i in R3) + w * w * z.c.v
    det = gc[0][0] * (gc[1][1] * gc[2][2] - gc[1][2]**2) - gc[0][1] * (gc[0][1] * gc[2][2] - gc[1][2] * gc[0][2])
    det += gc[0][2] * (gc[0][1] * gc[1][2] - gc[1][1] * gc[0][2])
    good[2] += heat(1) == 0 and nu2 * det == z.v.v**2
    passed[2] += heat(-1) == 0
    # (D - D_z)E and its transpose
    E = random_jet(Fr(5, 4))
    dg = [[o.g[i][j] - g[i][j] for j in R3] for i in R3]
    db = [o.b[i] - bz[i] for i in R3]
    vi, vz = o.v.inv(), z.v.v
    lv = [x / o.v.v for x in o.v.d]
    a = lambda i, j: o.v * o.g[i][j]
    az = lambda i, j: vz * g[i][j]
    Dz = -sum(g[i][j] * E.h[i][j] for i in R3 for j in R3) + 2 * w * sum(bz[i] * E.d[i] for i in R3) + w * w * z.c.v * E.v
    direct = apply(o, w, E) / o.v.v - Dz
    divb = sum(o.b[i].d[i] for i in R3)
    def split(s):
        flux = [sum(((a(i, j) - az(i, j)) * D(E, j) + (1 - o.v * (1 / vz)) * az(i, j) * D(E, j) + D(o.v, j) * E * (az(i, j) / vz) for j in R3), Jet(0))
                - 2 * w * s * o.v * db[i] * E for i in R3]
        rest = sum(o.v.h[i][j] * az(i, j) for i in R3 for j in R3) * E.v / (o.v.v * vz)
        rest += w * (-divb + sum((o.b[i].v - 2 * db[i].v) * lv[i] for i in R3)) * E.v + w * w * (o.c.v - z.c.v) * E.v
        return -sum(flux[i].d[i] for i in R3) / o.v.v + rest
    good[3] += direct == split(1)
    passed[3] += direct == split(-1)
    vE = vi * E
    transposed = -sum((D(a(i, j), i) * D(vE, j)).v + a(i, j).v * vE.h[i][j] for i in R3 for j in R3)
    transposed += w * sum(-(o.v * o.b[i]).v * vE.d[i] - (o.b[i] * E).d[i] for i in R3) + w * w * (o.c * E).v
    transposed -= -sum(g[i][j] * E.h[i][j] for i in R3 for j in R3) - 2 * w * sum(bz[i] * E.d[i] for i in R3) + w * w * z.c.v * E.v
    def split_t(s):
        flux = [sum((dg[i][j] * D(E, j) + a(i, j) * D(vi, j) * E for j in R3), Jet(0)) + 2 * w * db[i] * E for i in R3]
        return -sum(flux[i].d[i] for i in R3) + s * w * (divb + sum(o.b[i].v * lv[i] for i in R3)) * E.v + w * w * (o.c.v - z.c.v) * E.v
    good[4] += transposed == split_t(1)
    passed[4] += transposed == split_t(-1)
    # identity (8.4): v1 q_{s-r} p_r, q for the metric of o1 and -w, p for that of o and w
    o1 = Operator()
    qt, pr = -apply(o1, -w, q) / o1.v.v, -apply(o, w, p) / o.v.v
    lhs = o1.v.v * (-qt * p.v + q.v * pr)
    def rhs(s):
        t = sum(q.d[i] * (o1.v * o1.g[i][j] - a(i, j)).v * p.d[j] for i in R3 for j in R3)
        t += s * w * sum((o1.v * o1.b[i] - o.v * o.b[i]).v * (q.v * p.d[i] - p.v * q.d[i]) for i in R3)
        return t + w * w * (o1.c * o1.v - o.c * o.v).v * q.v * p.v + (o1.v - o.v).v * q.v * pr
    flux = [sum((q * a(i, j) * D(p, j) - p * (o1.v * o1.g[i][j]) * D(q, j) for j in R3), Jet(0)) - w * p * q * (o1.v * o1.b[i] + o.v * o.b[i]) for i in R3]
    dflux = sum(flux[i].d[i] for i in R3)
    good[5] += lhs == rhs(1) + dflux
    passed[5] += lhs == rhs(-1) + dflux
names = ['transpose of D is D with the opposite frequency', '(4.5) conjugation with exp(w f), the same as a change of slicing', '(5.6) kernel with frozen coefficients',
         '(5.12) splitting of (D - D_z)E', '(5.11) splitting of the transpose', '(8.4) identity for two metrics, up to a divergence']
wrong = ['transpose with the same frequency', '(4.5) with the opposite sign of |df|^2', '(5.6) with the opposite drift', '(5.12) with the opposite sign of the term with the shift',
         '(5.11) with the opposite sign of the zero order term', '(8.4) with the opposite sign of the term with the shift']
for n, c in zip(names, good):
    check('%s: %d of %d random metrics' % (n, c, TESTS), c == TESTS)
for n, c in zip(wrong, passed):
    check('control rejected: %s: passes at %d of %d' % (n, c, TESTS), c == 0)
def sector(factor):                                                                    # (q^2/(1-q^2)) ((1-q^2)X^2+Z^2)^2 - (2qXZ)^2 is a square
    ok = True
    for _ in range(50):
        q, X, Z = Fr(random.randint(1, 99), 100), abs(number()) + 1, abs(number()) + 1
        ok &= q * q / (1 - q * q) * ((1 - q * q) * X * X + Z * Z)**2 - (factor * q * X * Z)**2 == q * q / (1 - q * q) * ((1 - q * q) * X * X - Z * Z)**2
    return ok
check('(4.2) sector: the difference of the squares of both sides is a square', sector(2))
control('(4.2) with 3qXZ', sector(3))

# ---------------------------------------------------------------- Part 3: metric delta + m(3 delta - n n)/r to first order in m
def geodesic(rho2, r):
    """coefficient of m in (total geodesic curvature)/(2 pi) of the circle of radius rho in a plane at |x| = r"""
    # sqrt(g_phiphi) = rho (1 + 3m/2r), sqrt(g_rhorho) = 1 + m(3 - rho^2/r^2)/2r, d_rho(1/r) = -rho/r^3
    return Fr(3, 2) / r - Fr(3, 2) * rho2 / r**3 - (3 - rho2 / r**2) / (2 * r)
check('(7.8) total geodesic curvature 2 pi - 2 pi m rho^2/r^3', all(geodesic(Fr(a, 7), Fr(c, 3)) == -Fr(a, 7) / Fr(c, 3)**3 for a in range(1, 6) for c in range(3, 8)))
first = 2 * Fr(1, 2) * 4 * (3 - Fr(1, 3))                                              # 2 * flux of d_r w, w = 1 - m(3 - n_1^2)/2r, in units of pi m
second = 2 * 2 * (2 - Fr(2, 3))                                                        # 2 * int_{-1}^{1} 2 (1 - t^2) dt, in units of pi m
check('(7.8) boundary terms 32/3 + 16/3 = 16', (first, second, first + second) == (Fr(32, 3), Fr(16, 3), 16))
control('(7.8) without the geodesic curvature', first == 16)

# ---------------------------------------------------------------- Part 4: the rotating examples, b = 1
X = [Jet(0, [int(i == j) for j in R3]) for i in R3]
def root_of(m):
    q = int(m**.5)
    return next(p for p in range(max(q - 2, 0), q + 3) if p * p == m)
def one_over_s(x, z):
    """jet of 1/sqrt(1+|x-z|^2) at a point where the root is rational"""
    y = [x[i] - z[i] for i in R3]
    t = 1 + sum(a * a for a in y)
    s = Fr(root_of(t.numerator), root_of(t.denominator))
    return Jet(1 / s, [-a / s**3 for a in y], [[3 * y[i] * y[j] / s**5 - (i == j) / s**3 for j in R3] for i in R3])
def rational_offset():
    """a random rational vector y with 1+|y|^2 a square: y = 2t/(1-|t|^2), 1+|y|^2 = ((1+|t|^2)/(1-|t|^2))^2"""
    while True:
        t = [Fr(random.randint(-6, 6), 11) for _ in R3]
        n = sum(a * a for a in t)
        if 0 < n < 1:
            return [2 * a / (1 - n) for a in t]
def example(x, lumps, spin, eta):
    U = Jet(1)
    for a, z in lumps:
        U = U + a * one_over_s(x, z)
    s1 = one_over_s(x, [Fr(0)] * 3)
    pos = [X[i] + x[i] for i in R3]
    cross = [spin[(i + 1) % 3] * pos[(i + 2) % 3] - spin[(i + 2) % 3] * pos[(i + 1) % 3] for i in R3]     # curl(a/s) = a x x / s^3
    om = [eta * cross[i] * s1 * s1 * s1 for i in R3]
    ui = U.inv()
    return U, om, ui, [om[i] * ui * ui * ui for i in R3], [[U * U if i == j else Jet(0) for j in R3] for i in R3]
good, passed = [0] * 5, [0] * 2
POINTS = 8
for _ in range(POINTS):
    x = rational_offset()
    lumps = [(Fr(random.randint(1, 9), 4), [x[i] - q for i, q in enumerate(rational_offset())]) for _ in range(2)]
    spin, eta = [number(4) + 3, number(4), number(4)], Fr(random.randint(1, 9), 10)
    U, om, N, b, h = example(x, lumps, spin, eta)
    good[0] += sum((U * U * U * b[i]).d[i] for i in R3) == 0
    K = extrinsic(N, b, h)
    dot = sum(om[l].v * U.d[l] for l in R3)
    def K_formula(factor):
        return [[(om[j].d[i] + om[i].d[j]) / 2 - factor * (om[i].v * U.d[j] + om[j].v * U.d[i]) / U.v + (dot / U.v if i == j else 0) for j in R3] for i in R3]
    K0 = [[K[i][j].v for j in R3] for i in R3]
    good[1] += equal(K0, K_formula(Fr(3, 2)))
    passed[0] += equal(K0, K_formula(1))
    rho, J, S, _, _ = matter(N, b, h)
    good[2] += J == [sum((U * K[i][j]).d[j] for j in R3) / U.v**3 for i in R3]
    passed[1] += J == [sum(K[i][j].d[j] for j in R3) / U.v**2 for i in R3]
    r2, J2, S2, _, _ = matter(N, example(x, lumps, spin, -2 * eta)[3], h)
    r3, J3, S3, _, _ = matter(N, example(x, lumps, spin, 2 * eta)[3], h)
    r0, J0, S0, _, _ = matter(N, [Jet(0)] * 3, h)
    good[3] += J0 == [0, 0, 0] and J2 == [-2 * q for q in J] and r2 == r3 and equal(S2, S3) and r3 - r0 == 4 * (rho - r0)
    dust = -(U.h[0][0] + U.h[1][1] + U.h[2][2]) * 2 / U.v**3                            # 8 pi G rho_d
    field = sum(U.d[i]**2 for i in R3) / U.v**4                                         # 8 pi G rho_e
    good[4] += r0 == dust + field and dust > 0
check('(1.13) slices are maximal, at %d points' % POINTS, good[0] == POINTS)
check('(8.8) extrinsic curvature', good[1] == POINTS)
check('(8.8) momentum density', good[2] == POINTS)
check('momentum odd and linear, density and stresses even and quadratic in the rotation', good[3] == POINTS)
check('without rotation: density of the charged dust, and rho_d > 0', good[4] == POINTS)
control('(8.8) with the factor 1 instead of 3/2', passed[0])
control('(8.8) without U in the divergence', passed[1])
# angular momentum: the field beta = -2 G J x x / r^3 with J = e_3 has K_ij phi^i n^j r^2 = 3 G (1 - n_3^2), mean value 2 G, flux 8 pi G
def far(x, sign=1):
    r2 = sum(q * q for q in x)
    r = Fr(root_of(r2.numerator), root_of(r2.denominator))
    ri = Jet(1 / r, [-q / r**3 for q in x], [[3 * x[i] * x[j] / r**5 - (i == j) / r**3 for j in R3] for i in R3])
    pos = [X[i] + x[i] for i in R3]
    b = [2 * pos[1] * ri * ri * ri, -2 * pos[0] * ri * ri * ri, Jet(0)]                 # -2 e_3 x x / r^3
    phi = [-x[1], x[0], Fr(0)]
    return sum((b[i].d[j] + b[j].d[i]) / 2 * phi[i] * x[j] / r for i in R3 for j in R3) * r * r == sign * 3 * (1 - x[2]**2 / r2)
pts = [[Fr(2), Fr(3), Fr(6)], [Fr(1), Fr(2), Fr(2)], [Fr(4), Fr(4), Fr(7)], [Fr(2, 3), Fr(-1), Fr(2)], [Fr(6), Fr(2), Fr(-9)]]
check('angular momentum: flux density of K for the field of a rotating body', all(far(x) for x in pts))
control('the same with the opposite sign', any(far(x, -1) for x in pts))
# energy condition rho >= 2|J| + max|S(nu,nu)| for one lump, a_1 = 1, spin e_3: floating point, sample points only
def margin(eta):
    worst = 10.0
    for i1 in range(24):
        for i3 in range(24):
            t = [Fr(i1, 25), Fr(0), Fr(i3, 25)]
            n = sum(q * q for q in t)
            if n >= 1:
                continue
            x = [2 * q / (1 - n) for q in t]
            U, om, N, b, h = example(x, [(Fr(1), [Fr(0)] * 3)], [Fr(0), Fr(0), Fr(1)], eta)
            rho, J, S, _, _ = matter(N, b, h)
            fJ = float(sum(q * q for q in J))**.5 / float(U.v)
            M = [[float(S[i][j] / U.v**2) for j in R3] for i in R3]
            size = sum(abs(M[i][j]) for i in R3 for j in R3) or 1.0
            P = [[M[i][j] / size for j in R3] for i in R3]
            for _ in range(6):                                                          # P = (S/size)^64; trace^(1/64) is not below the largest |eigenvalue|
                P = [[sum(P[i][l] * P[l][j] for l in R3) for j in R3] for i in R3]
            top = size * (P[0][0] + P[1][1] + P[2][2])**(1 / 64)
            worst = min(worst, (float(rho) - 2 * fJ - top) / float(rho))
    return worst
small, large = margin(Fr(1, 20)), margin(Fr(3))
print('        smallest value of (rho - 2|J| - |S|)/rho at the sample points: eta = 1/20: %.4f, eta = 3: %.4f' % (small, large))
check('one lump, eta = 1/20: energy condition at the sample points', small > 0)
control('one lump, eta = 3', large > 0)
print('RESULT ' + ('ALL CHECKS PASSED' if not bad else 'NOT PASSED'))
raise SystemExit(1 if bad else 0)
