#!/usr/bin/env python3
# Exact checks of formulas in the paper. Python 3.9 or newer, standard library only, a few seconds.
#
# Numbers are fractions, except in part 5. Functions of three variables are represented by their value, gradient and Hessian at
# one point ("jet"). The Einstein tensor of a static metric -N^2 dt^2 + h is computed from the jets of all ten components.
#
# Part 1: the two equations (7.3) for h = u^4 delta, random jets of N and u.
# Part 2: the two families of Theorem 5 (a): fluid star (1.9) and charged dust (1.10), at points where sqrt(1+|x|^2) is rational.
# Part 3: decomposition (5.12) of (D - D_z)E at random jets.
# Part 4: numbers: the k^2 coefficient of the first order heat trace, the weak field values, and the energy condition.
# Part 5: the largest value of 2Gm/r (floating point).
# Controls: the same tests with one wrong sign or factor. A control has to be rejected.
#
# The estimates of the paper are not checked by this program.
import math
import random
from fractions import Fraction as Fr

random.seed(20261230)

def rnd():
    return Fr(random.choice([-1, 1]) * random.randint(1, 20), random.randint(2, 11))

class Jet:
    __slots__ = ('v', 'd', 'h')
    def __init__(self, v, d=None, h=None):
        self.v = Fr(v)
        self.d = list(d) if d else [Fr(0)] * 3
        self.h = [list(r) for r in h] if h else [[Fr(0)] * 3 for _ in range(3)]
    def __add__(self, o):
        o = jet(o)
        return Jet(self.v + o.v, [a + b for a, b in zip(self.d, o.d)], [[a + b for a, b in zip(p, q)] for p, q in zip(self.h, o.h)])
    __radd__ = __add__
    def __neg__(self):
        return self * -1
    def __sub__(self, o):
        return self + (-jet(o))
    def __rsub__(self, o):
        return jet(o) - self
    def __mul__(self, o):
        o = jet(o)
        return Jet(self.v * o.v, [self.v * o.d[i] + o.v * self.d[i] for i in range(3)],
                   [[self.v * o.h[i][j] + o.v * self.h[i][j] + self.d[i] * o.d[j] + self.d[j] * o.d[i] for j in range(3)] for i in range(3)])
    __rmul__ = __mul__
    def inv(self):
        w = 1 / self.v
        return Jet(w, [-w * w * a for a in self.d], [[2 * w**3 * self.d[i] * self.d[j] - w * w * self.h[i][j] for j in range(3)] for i in range(3)])
    def lap(self):
        return sum(self.h[i][i] for i in range(3))

def jet(x):
    return x if isinstance(x, Jet) else Jet(x)

def random_jet(value=None):
    h = [[Fr(0)] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(i, 3):
            h[i][j] = h[j][i] = rnd()
    return Jet(abs(rnd()) + 1 if value is None else value, [rnd() for _ in range(3)], h)

def invert(m):
    n = len(m)
    a = [list(r) + [Fr(int(i == j)) for j in range(n)] for i, r in enumerate(m)]
    for c in range(n):
        p = next(r for r in range(c, n) if a[r][c] != 0)
        a[c], a[p] = a[p], a[c]
        w = a[c][c]
        a[c] = [x / w for x in a[c]]
        for r in range(n):
            if r != c and a[r][c] != 0:
                f = a[r][c]
                a[r] = [x - f * y for x, y in zip(a[r], a[c])]
    return [r[n:] for r in a]

def einstein(N, h):
    """Einstein tensor G_ab (index 0 = t) of -N^2 dt^2 + h_ij dx^i dx^j from the jets of N and h."""
    R = range(4)
    g = [[jet(0) for _ in R] for _ in R]
    g[0][0] = -(N * N)
    for i in range(3):
        for j in range(3):
            g[i + 1][j + 1] = jet(h[i][j])
    d = lambda f, a: Fr(0) if a == 0 else f.d[a - 1]
    dd = lambda f, a, b: Fr(0) if a * b == 0 else f.h[a - 1][b - 1]
    gi = invert([[g[a][b].v for b in R] for a in R])
    low = [[[(d(g[c][a], b) + d(g[c][b], a) - d(g[a][b], c)) / 2 for b in R] for a in R] for c in R]
    gam = [[[sum(gi[c][e] * low[e][a][b] for e in R) for b in R] for a in R] for c in R]
    dgi = [[[-sum(gi[a][p] * d(g[p][q], e) * gi[q][b] for p in R for q in R) for b in R] for a in R] for e in R]
    def dgam(e, c, a, b):
        return sum(dgi[e][c][q] * low[q][a][b] + gi[c][q] * (dd(g[q][a], b, e) + dd(g[q][b], a, e) - dd(g[a][b], q, e)) / 2 for q in R)
    ric = [[sum(dgam(c, c, a, b) - dgam(b, c, a, c) for c in R)
            + sum(gam[c][c][e] * gam[e][a][b] - gam[c][b][e] * gam[e][a][c] for c in R for e in R) for b in R] for a in R]
    s = sum(gi[a][b] * ric[a][b] for a in R for b in R)
    return [[ric[a][b] - s * g[a][b].v / 2 for b in R] for a in R], gi

def density_and_stress(N, h):
    """8 pi G rho, and 8 pi G S_ij with lower indices"""
    G, gi = einstein(N, h)
    assert all(G[0][i] == 0 for i in (1, 2, 3))
    return G[0][0] / N.v**2, [[G[i + 1][j + 1] for j in range(3)] for i in range(3)], gi

def conformal(u):
    u4 = u * u * u * u
    return [[u4 if i == j else jet(0) for j in range(3)] for i in range(3)]

bad = []
def check(name, ok):
    print(('ok      ' if ok else 'FAILED  ') + name)
    if not ok:
        bad.append(name)
def control(name, passed):
    check('control rejected: ' + name, not passed)

# ---------------------------------------------------------------- part 1
def part1(factor):
    good = True
    for _ in range(6):
        N, u = random_jet(), random_jet()
        rho, S, gi = density_and_stress(N, conformal(u))
        tr = sum(S[i][i] for i in range(3)) / u.v**4
        good &= rho == factor * u.lap() / u.v**5                                   # Lap u = - 2 pi G rho u^5
        div = u.v**2 * N.lap() + 2 * u.v * sum(u.d[i] * N.d[i] for i in range(3))
        good &= 2 * div == (rho + tr) * N.v * u.v**6                               # d_i(u^2 d_i N) = 4 pi G (rho+S) N u^6
    return good
check('equations (7.3) at random jets', part1(-4))
control('(7.3) with the factor -2 pi G replaced by -pi G', part1(-8))

# ---------------------------------------------------------------- part 2
def points():
    out = []
    for p, q in ((3, 4), (5, 12), (8, 15), (20, 21), (12, 35)):                    # |x| = p/q or q/p with 1+|x|^2 a square
        for r in (Fr(p, q), Fr(q, p)):
            for n in ((Fr(1, 3), Fr(2, 3), Fr(2, 3)), (Fr(2, 7), Fr(-3, 7), Fr(6, 7))):
                out.append([r * c for c in n])
    return out
def inverse_s(x):
    r2 = sum(c * c for c in x)
    n, m = (1 + r2).numerator, (1 + r2).denominator
    s = Fr(math.isqrt(n), math.isqrt(m))
    assert s * s == 1 + r2
    return Jet(1 / s, [-c / s**3 for c in x], [[3 * x[i] * x[j] / s**5 - (i == j) / s**3 for j in range(3)] for i in range(3)]), s

def star(f0, wrong=1):
    good = True
    for x in points():
        w, s = inverse_s(x)
        f = f0 * w
        u, N = 1 + f, (1 - f) * (1 + f).inv()
        rho, S, _ = density_and_stress(N, conformal(u))
        good &= rho == 12 * f0 / (s**5 * u.v**5)                                   # 8 pi G rho, rho = 3 f0/(2 pi G s^5 u^5)
        p = wrong * rho * f.v / (3 * (1 - f.v))
        good &= all(S[i][j] == (p * u.v**4 if i == j else 0) for i in range(3) for j in range(3))
    return good
def dust(a, wrong=1):
    good = True
    for x in points():
        w, s = inverse_s(x)
        U0 = 1 + a * w
        h = [[U0 * U0 if i == j else jet(0) for j in range(3)] for i in range(3)]
        rho, S, _ = density_and_stress(U0.inv(), h)
        d2 = sum(c * c for c in U0.d)
        rd, re = 6 * a / (s**5 * U0.v**3), d2 / U0.v**4                            # 8 pi G rho_d, 8 pi G rho_e
        good &= rho == rd + re
        good &= all(S[i][j] == U0.v**2 * wrong * re * ((i == j) - 2 * U0.d[i] * U0.d[j] / d2) for i in range(3) for j in range(3))
    return good
check('fluid star: Einstein tensor is that of the fluid, f0 = 1/2, 1/10, 7/10', all(star(Fr(*q)) for q in ((1, 2), (1, 10), (7, 10))))
control('fluid star with the pressure multiplied by 11/10', star(Fr(1, 2), Fr(11, 10)))
check('charged dust: density and stresses, a = 1/3, 5, 100', all(dust(Fr(*q)) for q in ((1, 3), (5, 1), (100, 1))))
control('charged dust with the opposite sign of the electric stress', dust(Fr(5), -1))

# ---------------------------------------------------------------- part 3
def part3(sign):
    good = True
    for _ in range(20):
        v, E = random_jet(), random_jet()
        a = [[None] * 3 for _ in range(3)]
        az = [[None] * 3 for _ in range(3)]
        for i in range(3):
            for j in range(i, 3):
                a[i][j] = a[j][i] = random_jet()
                az[i][j] = az[j][i] = rnd()
        vz, I = abs(rnd()) + 1, range(3)
        left = -sum(a[i][j].d[i] * E.d[j] + a[i][j].v * E.h[i][j] for i in I for j in I) / v.v + sum(az[i][j] * E.h[i][j] for i in I for j in I) / vz
        # d_i of [ (a - a_z) d_j E + (1 - v/v_z) a_z d_j E + (d_j v / v_z) a_z E ]
        div = Fr(0)
        for i in I:
            for j in I:
                div += a[i][j].d[i] * E.d[j] + (a[i][j].v - az[i][j]) * E.h[i][j]
                div += sign * (-v.d[i] / vz * az[i][j] * E.d[j] + (1 - v.v / vz) * az[i][j] * E.h[i][j])
                div += sign * (v.h[i][j] * az[i][j] * E.v + v.d[j] * az[i][j] * E.d[i]) / vz
        right = -div / v.v + sign * sum(v.h[i][j] * az[i][j] for i in I for j in I) * E.v / (v.v * vz)
        good &= left == right
    return good
check('decomposition (5.12)', part3(1))
control('(5.12) with the opposite sign of the terms with v(z)', part3(-1))

# ---------------------------------------------------------------- part 4
def beta_int(p, q):                                                                # int_0^1 x^p (1-x)^q dx
    return Fr(math.factorial(p) * math.factorial(q), math.factorial(p + q + 1))
def first_order(width):
    """coefficients of s k^2 nu and s k^2 lambda, for N = 1 + nu, u = 1 + lambda; r = s x, t = s(1-x).
    The product of the Gaussians has variance 2 r t/s in each direction; width = 2 is the right number."""
    m2 = 3 * width                                                                 # <zeta^2> = m2 r t/s, <zeta^4> = m4 (r t/s)^2
    m4 = 15 * width**2
    A = Fr(4, 6) * (Fr(m4, 4) * beta_int(2, 0) - Fr(3 * m2, 2) * beta_int(1, 0))   # second derivatives, coefficient of lambda
    B = Fr(width, 2) * beta_int(1, 0)                                              # first derivatives, times (nu + 2 lambda)
    C = -Fr(2 * m2, 6) * beta_int(1, 1) * Fr(1, 2)                                 # omega^2 term, <omega^2> = 1/(2 s)
    return B + C, A + 2 * B
R_lin = (Fr(2), Fr(8))                                                             # R = k^2 (2 nu + 8 lambda) + ...
check('first order heat trace: coefficient of k^2 is R/6', first_order(2) == (R_lin[0] / 6, R_lin[1] / 6))
control('the same with a wrong Gaussian width', first_order(1) == (R_lin[0] / 6, R_lin[1] / 6))

def weak(cw, cr):
    """W = (1/32 pi^2) int k^4 log(k^2) [ (4/3) cw (nu-2 lam)^2 + 4 cr (nu+4 lam)^2 ], body: nu = -2 lam.
    Returns the coefficient of G^2 rho^2 in the bracket divided by 32 pi^2, and rho, S outside in units of hbar G M/(pi^2 r^5)."""
    al, be = Fr(4, 3) * cw, 4 * cr
    nu, lam = Fr(-1), Fr(1, 2)                                                     # times G M/r, that is k^2 nu -> -4 pi G rho
    bracket = (al * (nu - 2 * lam)**2 + be * (nu + 4 * lam)**2) * 16 / 32
    d_nu = 2 * al * (nu - 2 * lam) + 2 * be * (nu + 4 * lam)
    d_lam = -4 * al * (nu - 2 * lam) + 8 * be * (nu + 4 * lam)
    # nu_k = -4 pi/k^2;  Fourier transform of k^2 log k^2 is 3/(pi r^5);  rho = dW/dnu,  -2 S = dW/dlam
    unit = Fr(4 * 3, 32)
    return bracket, unit * d_nu, -unit * d_lam / 2
check('weak field: 1/20 in the energy, rho = 1/40, S = -4 rho', weak(Fr(1, 120), Fr(1, 72)) == (Fr(1, 20), Fr(1, 40), Fr(-1, 10)))
control('weak field with 1/72 replaced by 1/120', weak(Fr(1, 120), Fr(1, 120)) == (Fr(1, 20), Fr(1, 40), Fr(-1, 10)))

def dec_star(f0):                                                                  # p <= rho at the centre, where p/rho is largest
    return f0 / (3 * (1 - f0)) <= 1
check('energy condition of the star holds up to f0 = 3/4', all(dec_star(Fr(k, 100)) for k in range(1, 76)))
control('energy condition at f0 = 4/5', dec_star(Fr(4, 5)))

# ---------------------------------------------------------------- part 5
def largest(profile):                                                              # profile(x) = 2 x u'/u
    return max((1 - (1 + profile(math.exp(k / 400)))**2, math.exp(k / 400)) for k in range(-3000, 6000))
def star_profile(f0):
    return lambda x: -2 * f0 * x * x * (1 + x * x)**-1.5 / (1 + f0 * (1 + x * x)**-0.5)
def dust_profile(a):
    return lambda x: -a * x * x / ((1 + x * x) * (math.sqrt(1 + x * x) + a))
top, where = largest(star_profile(0.5))
print('largest 2Gm/r of the star with f0 = 1/2: %.4f at |x| = %.2f' % (top, where))
check('it is 0.512 to three digits', abs(top - 0.512) < 5e-4)
row = [largest(dust_profile(10.0**k))[0] for k in range(6)]
print('largest 2Gm/r of the charged dust, a = 1, 10, ..., 100000: ' + ', '.join('%.4f' % t for t in row))
check('increasing with a, between 0.99 and 1 at the end', all(p < q for p, q in zip(row, row[1:])) and 0.99 < row[-1] < 1)

print('RESULT ' + ('ALL CHECKS PASSED' if not bad else 'NOT PASSED'))
raise SystemExit(1 if bad else 0)
