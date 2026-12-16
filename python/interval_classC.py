"""Interval-arithmetic check for the class C example of Section 4.2 (Section S2).

Data: y = (1,0,0,1,0,4), m = (4,2,1,4,3,4), covariate (-0.21,-0.99,-0.48,-0.16,-0.79,20.83),
intercept and logit link. For each box B the script
  1. evaluates the gradient of l_J at the centre c (thin interval) and the Hessian over B,
     both with second-order forward differentiation in interval arithmetic (mpmath.iv,
     60 significant digits), from the exact decimal data;
  2. forms the Krawczyk operator K(B) = c - Y g(c) + (I - Y H(B))(B - c), with Y the
     midpoint inverse of H(c); K(B) inside the interior of B proves that B contains exactly
     one stationary point of l_J (Moore, Kearfott and Cloud, 2009, Chapter 8);
  3. checks that every matrix in the Hessian enclosure is negative definite
     (upper bound of H11 < 0 and lower bound of H11*H22 - H12^2 > 0);
  4. encloses l_J over B.
Standard library and mpmath only. Usage, from the repository root: python3 python/interval_classC.py
"""
from mpmath import iv, mp, mpf

iv.dps = 60
mp.dps = 60
Y = [1, 0, 0, 1, 0, 4]
M = [4, 2, 1, 4, 3, 4]
XC = ["-0.21", "-0.99", "-0.48", "-0.16", "-0.79", "20.83"]


class J2:
    """Second-order jet in two variables: value, gradient and Hessian, all intervals."""

    def __init__(self, v, g=None, h=None):
        self.v = v
        self.g = g if g is not None else [iv.mpf(0), iv.mpf(0)]
        self.h = h if h is not None else [[iv.mpf(0)] * 2 for _ in range(2)]

    @staticmethod
    def const(c):
        return J2(iv.mpf(c))

    def __add__(a, b):
        b = b if isinstance(b, J2) else J2.const(b)
        return J2(a.v + b.v, [a.g[i] + b.g[i] for i in range(2)],
                  [[a.h[i][j] + b.h[i][j] for j in range(2)] for i in range(2)])

    __radd__ = __add__

    def __neg__(a):
        return J2(-a.v, [-x for x in a.g], [[-x for x in r] for r in a.h])

    def __sub__(a, b):
        return a + (-(b if isinstance(b, J2) else J2.const(b)))

    def __rsub__(a, b):
        return J2.const(b) + (-a)

    def __mul__(a, b):
        b = b if isinstance(b, J2) else J2.const(b)
        return J2(a.v * b.v, [a.g[i] * b.v + a.v * b.g[i] for i in range(2)],
                  [[a.h[i][j] * b.v + a.g[i] * b.g[j] + a.g[j] * b.g[i] + a.v * b.h[i][j]
                    for j in range(2)] for i in range(2)])

    __rmul__ = __mul__

    def chain(a, f0, f1, f2):
        return J2(f0, [f1 * a.g[i] for i in range(2)],
                  [[f1 * a.h[i][j] + f2 * a.g[i] * a.g[j] for j in range(2)] for i in range(2)])

    def log(a):
        return a.chain(iv.log(a.v), 1 / a.v, -1 / (a.v * a.v))

    def __truediv__(a, b):
        b = b if isinstance(b, J2) else J2.const(b)
        r = b.chain(1 / b.v, -1 / (b.v * b.v), 2 / (b.v * b.v * b.v))
        return a * r


def log_plogis(e):
    # log G(e) = -log(1 + exp(-e)) as a jet: derivatives 1 - G and -G(1 - G)
    G = 1 / (1 + iv.exp(-e.v))
    return e.chain(-iv.log(1 + iv.exp(-e.v)), 1 - G, -G * (1 - G))


def log_1mplogis(e):
    # log(1 - G(e)) = -log(1 + exp(e)): derivatives -G and -G(1 - G)
    G = 1 / (1 + iv.exp(-e.v))
    return e.chain(-iv.log(1 + iv.exp(e.v)), -G, -G * (1 - G))


def omega(e):
    # w(e) = G(1 - G): derivatives w(1 - 2G) and w(1 - 6w)
    G = 1 / (1 + iv.exp(-e.v))
    w = G * (1 - G)
    return e.chain(w, w * (1 - 2 * G), w * (1 - 6 * w))


def lJ(b0, b1):
    """l_J as a jet at the interval point (b0, b1)."""
    B0 = J2(b0, [iv.mpf(1), iv.mpf(0)])
    B1 = J2(b1, [iv.mpf(0), iv.mpf(1)])
    ll = J2.const(0)
    I00 = J2.const(0)
    I01 = J2.const(0)
    I11 = J2.const(0)
    for yi, mi, xs in zip(Y, M, XC):
        x = iv.mpf(xs)
        e = B0 + B1 * J2.const(x)
        ll = ll + yi * log_plogis(e) + (mi - yi) * log_1mplogis(e)
        w = omega(e) * mi
        I00 = I00 + w
        I01 = I01 + w * J2.const(x)
        I11 = I11 + w * J2.const(x * x)
    return ll + 0.5 * (I00 * I11 - I01 * I01).log()


def inside(K, B):
    return all(K[i].a > B[i].a and K[i].b < B[i].b for i in range(2))


def verify(centre, hw):
    c = [iv.mpf(s) for s in centre]
    B = [iv.mpf([mpf(s) - mpf(hw), mpf(s) + mpf(hw)]) for s in centre]
    jc = lJ(*c)
    jB = lJ(*B)
    g = jc.g
    H = jB.h
    Hc = [[jc.h[i][j].mid for j in range(2)] for i in range(2)]
    d = Hc[0][0] * Hc[1][1] - Hc[0][1] * Hc[1][0]
    Yi = [[Hc[1][1] / d, -Hc[0][1] / d], [-Hc[1][0] / d, Hc[0][0] / d]]
    K = []
    for i in range(2):
        t = c[i] - (Yi[i][0] * g[0] + Yi[i][1] * g[1])
        for j in range(2):
            Iij = (1 if i == j else 0) - (Yi[i][0] * H[0][j] + Yi[i][1] * H[1][j])
            t = t + Iij * (B[j] - c[j])
        K.append(t)
    negdef = H[0][0].b < 0 and (H[0][0] * H[1][1] - H[0][1] * H[1][0]).a > 0
    contained = inside(K, B)
    ok = contained and negdef
    print(f"box centre {centre}, half-width {hw}")
    print(f"  Krawczyk image inside box interior: {contained}")
    print(f"  Hessian enclosure negative definite: {negdef}")
    print(f"  l_J over box in [{mp.nstr(jB.v.a.a, 8)}, {mp.nstr(jB.v.b.b, 8)}]")
    return ok, jB.v


if __name__ == "__main__":
    ok1, v1 = verify(("-0.5922271", "2.2651383"), "1e-3")
    ok2, v2 = verify(("-1.5395835", "0.1819752"), "1e-4")
    distinct = v1.b < v2.a
    print(f"second maximum strictly higher: {distinct}")
    assert ok1, "certificate for the first stationary point failed"
    assert ok2, "certificate for the second stationary point failed"
    assert distinct, "the two enclosures of l_J overlap"
    print("CHECK PASSED")
