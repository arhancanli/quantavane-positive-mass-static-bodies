#!/usr/bin/env python3
# Exact tests of the pointwise identities of Section 7 on metrics without any symmetry. Python 3.9 or newer, standard library only.
#
# Functions are represented by value, gradient and Hessian at one point, with random fractions. N, u and the space metric are random.
#   (7.3), (7.2)  equations for u, for N and for Ric_h without shift, from the Einstein tensor of the four-dimensional metric -N^2 dt^2 + h
#   (7.5)   Ric_k without shift for h = u^4 k, with the additional term R(k) k/4; every second random k is scalar-flat, there the term is zero
#   (7.23)  Bochner's formula summed over three harmonic coordinates
#   (V2)    an identity used in version 2.0, (7.11) there, and not needed any more: the integrand on the left side is the divergence of the current whose flux is the right side
#   (7.9)   2 Lap w = |Hess x^1|^2/w + (R-2K) w for w = |dx^1| and a harmonic coordinate x^1
#   (7.22)  Ric of N^2 h
# Harmonic coordinates: sqrt(k) k^{ij} = A^{ij} with d_i A^{ij} = 0 to first order at the point.
# Controls: the same tests with one wrong sign or factor. A control has to be rejected at every metric.
import random
from fractions import Fraction as Fr
random.seed(30122026)
TESTS = 8
R3 = range(3)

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
    def __sub__(self, o):
        return self + jet(o) * -1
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
def number(s):
    return Fr(random.randint(-9, 9), s)
def random_jet(value, s=10):
    h = [[Fr(0)] * 3 for _ in R3]
    for i in R3:
        for j in range(i, 3):
            h[i][j] = h[j][i] = number(s)
    return Jet(value, [number(s) for _ in R3], h)

def matrix_inverse(m):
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
    """inverse metric, Christoffel symbols gam[c][a][b] and Ricci tensor; var[a] is the variable of index a, None if nothing depends on it"""
    R = range(len(g))
    d = lambda f, a: Fr(0) if var[a] is None else f.d[var[a]]
    dd = lambda f, a, b: Fr(0) if var[a] is None or var[b] is None else f.h[var[a]][var[b]]
    gi = matrix_inverse([[g[a][b].v for b in R] for a in R])
    low = [[[(d(g[c][a], b) + d(g[c][b], a) - d(g[a][b], c)) / 2 for b in R] for a in R] for c in R]
    gam = [[[sum(gi[c][e] * low[e][a][b] for e in R) for b in R] for a in R] for c in R]
    dgi = [[[-sum(gi[a][p] * d(g[p][q], e) * gi[q][b] for p in R for q in R) for b in R] for a in R] for e in R]
    def dgam(e, c, a, b):
        return sum(dgi[e][c][q] * low[q][a][b] + gi[c][q] * (dd(g[q][a], b, e) + dd(g[q][b], a, e) - dd(g[a][b], q, e)) / 2 for q in R)
    ric = [[sum(dgam(c, c, a, b) - dgam(b, c, a, c) for c in R)
            + sum(gam[c][c][e] * gam[e][a][b] - gam[c][b][e] * gam[e][a][c] for c in R for e in R) for b in R] for a in R]
    return gi, gam, ric
def hessian(f, gam):
    return [[f.h[i][j] - sum(gam[c][i][j] * f.d[c] for c in R3) for j in R3] for i in R3]
def trace(gi, t):
    return sum(gi[i][j] * t[i][j] for i in range(len(gi)) for j in range(len(gi)))
def inner(gi, a, b):
    return sum(gi[i][j] * a[i] * b[j] for i in R3 for j in R3)
def all_equal(a, b):
    return all(a(i, j) == b(i, j) for i in R3 for j in R3)

def from_gothic(A):
    """k and its inverse from sqrt(k) k^{ij} = A^{ij}: k = cofactor matrix of A, sqrt(k) = det A"""
    m = lambda i, j: A[(i + 1) % 3][(j + 1) % 3] * A[(i + 2) % 3][(j + 2) % 3] - A[(i + 1) % 3][(j + 2) % 3] * A[(i + 2) % 3][(j + 1) % 3]
    k = [[m(i, j) for j in R3] for i in R3]
    det = sum((A[0][j] * m(0, j) for j in R3), Jet(0))
    return k, [[A[i][j] * det.inv() for j in R3] for i in R3]
def harmonic_metric(scalar_flat):
    """random A with d_i A^{ij} = 0 to first order; if wanted, d_2 d_2 A^{11} is chosen such that R(k) = 0 at the point"""
    A = [[None] * 3 for _ in R3]
    for i in R3:
        for j in range(i, 3):
            A[i][j] = A[j][i] = random_jet(1 + Fr(random.randint(1, 9), 10) if i == j else number(30))
    for j in R3:
        o = [i for i in R3 if i != j]
        A[j][j].d[j] = -sum(A[i][j].d[i] for i in o)
        for e in R3:
            A[j][j].h[j][e] = A[j][j].h[e][j] = -sum(A[i][j].h[i][e] for i in o)
    if scalar_flat:
        def scalar():
            gi, _, ric = geometry(from_gothic(A)[0], [0, 1, 2])
            return trace(gi, ric)
        r0 = scalar()
        A[0][0].h[1][1] += 1
        r1 = scalar()                                                               # R is affine in the second derivatives
        A[0][0].h[1][1] += -1 - r0 / (r1 - r0)
        assert scalar() == 0
    return (A,) + from_gothic(A)

names = ['(7.3) Lap u = R(k)u/8 - 2 pi G rho u^5', '(7.3) Lap N + <dN,dsig> = 4 pi G (rho+S) N u^4', '(7.2) Ric_h = Hess N/N + 8 pi G (S_ij + (rho-S)h_ij/2)', '(7.5) Ric_k',
         '(7.23) Bochner, three coordinates', 'integrand of (V2) = divergence of the current', '(7.9) level sets of a harmonic coordinate', '(7.22) Ric of N^2 h']
wrong = ['(7.5) with the trace weight 1 instead of 1/2', '(7.5) with the opposite sign of dsig dlam', '(V2) without the term Hess x^a(X_a, dlam+dsig)', '(V2) with an index not raised in this term', '(7.9) with K instead of 2K', '(7.22) with S_ij only']
good, passed = [0] * len(names), [0] * len(wrong)
for test in range(TESTS):
    A, k, kinv = harmonic_metric(scalar_flat=test % 2 == 1)                          # every second metric is scalar-flat at the point
    u, N = random_jet(Fr(13, 10)), random_jet(Fr(3, 5))
    u4 = u * u * u * u
    h = [[u4 * k[i][j] for j in R3] for i in R3]
    g = [[h[i][j] if i < 3 and j < 3 else Jet(0) for j in range(4)] for i in range(4)]
    g[3][3] = N * N * -1
    g4, _, ric4 = geometry(g, [0, 1, 2, None])
    s4 = trace(g4, ric4)
    G = [[ric4[a][b] - g[a][b].v * s4 / 2 for b in range(4)] for a in range(4)]       # = 8 pi G T_ab
    assert all(G[3][i] == 0 for i in R3)
    rho, S = G[3][3] / N.v**2, [[G[i][j] for j in R3] for i in R3]
    hi, gh, rh = geometry(h, [0, 1, 2])
    ki, gk, rk = geometry(k, [0, 1, 2])
    assert all(ki[i][j] == kinv[i][j].v for i in R3 for j in R3)
    trS, Rk = trace(hi, S), trace(ki, rk)
    lam = [N.d[i] / N.v for i in R3]
    sig = [2 * u.d[i] / u.v for i in R3]
    hN, hu = hessian(N, gk), hessian(u, gk)
    hs = [[2 * hu[i][j] / u.v - sig[i] * sig[j] / 2 for j in R3] for i in R3]        # Hess sigma, sigma = 2 log u
    good[0] += trace(ki, hu) == Rk * u.v / 8 - rho * u.v**5 / 4
    good[1] += trace(ki, hN) + N.v * inner(ki, lam, sig) == (rho + trS) / 2 * N.v * u.v**4
    HN = hessian(N, gh)
    good[2] += all_equal(lambda i, j: rh[i][j], lambda i, j: HN[i][j] / N.v + S[i][j] + (rho - trS) * h[i][j].v / 2)
    def ric_k(weight, sign):
        c = inner(ki, sig, lam) + inner(ki, sig, sig) / 2 + Rk / 4
        return lambda i, j: (hN[i][j] / N.v + hs[i][j] - sign * (sig[i] * lam[j] + lam[i] * sig[j]) - sig[i] * sig[j]
                             + c * k[i][j].v + S[i][j] - weight * trS * h[i][j].v)
    ric = lambda i, j: rk[i][j]
    good[3] += all_equal(ric, ric_k(Fr(1, 2), 1))
    passed[0] += all_equal(ric, ric_k(1, 1))
    passed[1] += all_equal(ric, ric_k(Fr(1, 2), -1))
    hx = [[[-gk[a][i][j] for j in R3] for i in R3] for a in R3]                       # Hess x^a
    norm2 = [sum(ki[i][p] * ki[j][q] * hx[a][i][j] * hx[a][p][q] for i in R3 for j in R3 for p in R3 for q in R3) for a in R3]
    n2 = kinv[0][0] + kinv[1][1] + kinv[2][2]
    good[4] += trace(ki, hessian(n2, gk)) / 2 == sum(norm2) + sum(rk[i][j] * ki[a][i] * ki[a][j] for a in R3 for i in R3 for j in R3)
    f1 = [lam[i] + sig[i] for i in R3]                                              # f = lam + sigma, gradient and second derivatives
    f2 = [[N.h[i][j] / N.v - lam[i] * lam[j] + 2 * u.h[i][j] / u.v - sig[i] * sig[j] / 2 for j in R3] for i in R3]
    div = sum(A[i][j].d[i] * n2.d[j] + A[i][j].v * n2.h[i][j] for i in R3 for j in R3) / 2
    div -= sum(A[i][a].d[i] * kinv[a][j].v * f1[j] + A[i][a].v * kinv[a][j].d[i] * f1[j] + A[i][a].v * kinv[a][j].v * f2[i][j]
               for a in R3 for i in R3 for j in R3)                                  # d_i( A^{ij} d_j n2/2 - sum_a A^{ia} k^{aj} d_j f )
    div /= sum(k[0][j].v * A[0][j].v for j in R3)                                    # sqrt(k) = det A = sum_j A^{0j} k_{0j}
    X = lambda a, c: sum(ki[a][i] * c[i] for i in R3)                                # X_a c
    up = [sum(ki[i][j] * f1[j] for j in R3) for i in R3]
    cross = sum(hx[a][i][j] * ki[a][i] * up[j] for a in R3 for i in R3 for j in R3)
    lowered = sum(hx[a][i][j] * ki[a][i] * f1[j] for a in R3 for i in R3 for j in R3)
    upS = sum(hi[a][i] * hi[a][j] * S[i][j] for a in R3 for i in R3 for j in R3)       # S^{ij} delta_ij
    rest = sum(norm2) + sum(X(a, lam)**2 - 2 * X(a, sig) * X(a, lam) - X(a, sig)**2 for a in R3)
    rest += (inner(ki, sig, lam) + inner(ki, sig, sig) / 2 + Rk / 4) * n2.v + u.v**8 * upS - u.v**4 * trS * n2.v / 2
    good[5] += div == rest - cross
    passed[2] += div == rest
    passed[3] += div == rest - lowered
    W = kinv[0][0]                                                                  # w^2; the identity is multiplied by w
    left = trace(ki, hessian(W, gk)) - inner(ki, W.d, W.d) / (2 * W.v)
    s2i, _, s2r = geometry([[k[i][j] for j in (1, 2)] for i in (1, 2)], [1, 2])
    twoK = trace(s2i, s2r)
    good[6] += left == norm2[0] + (Rk - twoK) * W.v
    passed[4] += left == norm2[0] + (Rk - twoK / 2) * W.v
    q = [[N * N * h[i][j] for j in R3] for i in R3]
    rq = geometry(q, [0, 1, 2])[2]
    good[7] += all_equal(lambda i, j: rq[i][j], lambda i, j: 2 * lam[i] * lam[j] + S[i][j] - trS * h[i][j].v)
    passed[5] += all_equal(lambda i, j: rq[i][j], lambda i, j: 2 * lam[i] * lam[j] + S[i][j])

failed = False
for n, c in zip(names, good):
    print('%s %s: %d of %d random metrics' % ('ok     ' if c == TESTS else 'FAILED ', n, c, TESTS))
    failed |= c != TESTS
for n, c in zip(wrong, passed):
    print('%s control rejected: %s: passes at %d of %d metrics' % ('ok     ' if c == 0 else 'FAILED ', n, c, TESTS))
    failed |= c != 0
print('RESULT ' + ('SOME CHECKS FAILED' if failed else 'ALL CHECKS PASSED'))
raise SystemExit(1 if failed else 0)
