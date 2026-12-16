#!/usr/bin/env python3
"""Exact certificates and numerical sign-change checks for Section S2.

Run from the repository root:  python3 python/exact_proofs.py [--skip-slow]
"""
import sys
from fractions import Fraction as F


# Dense polynomials: coefficients in increasing order of exponent.


def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    r[i + j] += x * y
    return r


def pscal(c, a):
    return [c * x for x in a]


def mono(k, c=1):
    return [0] * k + [c]


def pder(a):
    return [i * a[i] for i in range(1, len(a))]


def P_poly(m1, y1, t):
    one_z = [1, 1]
    one_zt = padd([1], mono(t))
    K = padd(
        pscal(m1, pmul(mono(1), pmul(one_zt, one_zt))),
        pscal(t * t, pmul(mono(t), pmul(one_z, one_z))),
    )
    Kp = pder(K)
    A = pscal(2 * y1 + 2 * t, pmul(K, pmul(one_z, one_zt)))
    B = pmul(mono(1), pmul(Kp, pmul(one_z, one_zt)))
    C = pscal(-(2 * m1 + 2), pmul(mono(1), pmul(K, one_zt)))
    D = pscal(-4 * t, pmul(mono(t), pmul(K, one_z)))
    P = padd(padd(A, B), padd(C, D))
    while P and P[-1] == 0:
        P.pop()
    return P


def peval(P, z):
    r = F(0)
    for c in reversed(P):
        r = r * z + c
    return r


def signchanges(c):
    s = [x for x in c if x != 0]
    return sum(1 for a, b in zip(s, s[1:]) if (a > 0) != (b > 0))


def taylor_shift(P, a):  # coefficients of P(z+a), a integer
    P = P[:]
    n = len(P)
    for i in range(n):
        for j in range(n - 2, i - 1, -1):
            P[j] += a * P[j + 1]
    return P


def descartes_interval(P, l, r):
    # bound on #roots in (l,r) for rational l<r: P(l+(r-l)/(1+w)) * (1+w)^n
    # Q(x)=P(l+(r-l)x), x in (0,1); then x=1/(1+w)
    l = F(l)
    r = F(r)
    h = r - l
    # compute P(l+h x) coefficients exactly
    # Horner on polynomials
    Q = [F(0)]
    for c in reversed(P):
        # Multiply by l + h*x and add the next coefficient.
        nq = [F(0)] * (len(Q) + 1)
        for i, q in enumerate(Q):
            nq[i] += q * l
            nq[i + 1] += q * h
        nq[0] += c
        Q = nq
    while len(Q) > 1 and Q[-1] == 0:
        Q.pop()
    n = len(Q) - 1
    R = list(reversed(Q))  # x^n Q(1/x)
    # shift by 1: R(w+1)
    R2 = R[:]
    for i in range(n + 1):
        for j in range(n - 1, i - 1, -1):
            R2[j] += R2[j + 1]
    return signchanges(R2)


def isolate(P, l, r, depth=0):
    v = descartes_interval(P, l, r)
    if v == 0:
        return []
    if v == 1:
        return [(l, r)]
    m = (F(l) + F(r)) / 2
    if peval(P, m) == 0:
        raise Exception("root at midpoint")
    return isolate(P, l, m, depth + 1) + isolate(P, m, r, depth + 1)


def main(m1, y1, t, zbig):
    P = P_poly(m1, y1, t)
    print(f"m1={m1} y1={y1} t={t}: degree {len(P) - 1}, sign changes {signchanges(P)}")
    # positive roots: (0, B) with Cauchy bound
    lead = abs(P[-1])
    B = 1 + max(F(abs(c), lead) for c in P[:-1])
    ivs = isolate(P, F(0), B)
    print("  number of positive zeros:", len(ivs))
    # refine and check signs/simplicity
    refined = []
    for l, r in ivs:
        l = F(l)
        r = F(r)
        sl = peval(P, l) > 0
        for _ in range(60):
            m = (l + r) / 2
            sm = peval(P, m) > 0
            if sm == sl:
                l = m
            else:
                r = m
        refined.append((l, r))
        print("  zero in (%.10f, %.10f), beta in (%.8f, %.8f), sign %s->%s" % (float(l), float(r), __import__('math').log(float(l)), __import__('math').log(float(r)), '+' if peval(P, l) > 0 else '-', '+' if peval(P, r) > 0 else '-'))
    return P, refined


def Qbounds(m1, y1, t):
    def num(z):
        return z ** (2 * y1 + 2 * t) * (m1 * z * (1 + z ** t) ** 2 + t * t * z ** t * (1 + z) ** 2)
    def den(z):
        return (1 + z) ** (2 * m1 + 2) * (1 + z ** t) ** 4
    return num, den


def s2_2_example1():
    """Section S2.2: Example 1, three roots for t = 7,...,60.

    Exact check for multiple roots of Firth's logistic adjusted score.

    Model: Y1 ~ Bin(4, G(beta)), Y2 ~ Bin(1, G(t beta)), logistic G, y = (4, 1).
    With z = exp(beta), the square of the Jeffreys-penalised likelihood is

        Q_t(z) = z^(8+2t) H_t(z) / {(1+z)^10 (1+z^t)^4},
        H_t(z) = 4 z (1+z^t)^2 + t^2 z^t (1+z)^2,

    and Q_t'(z) = z^(7+2t) P_t(z) / {(1+z)^11 (1+z^t)^5}, where
        P_t = (8+2t)(1+z)(1+z^t)H + z(1+z)(1+z^t)H' - 10z(1+z^t)H - 4t z^t(1+z)H.
    Roots of the adjusted score are exactly the positive roots of P_t (beta = log z).

    For integer t = k the script checks, in exact rational arithmetic:
      (a) the coefficients of P_k, obtained by symbolic polynomial expansion
          (not from a hand-derived table), have exactly three sign changes, so by
          Descartes' rule P_k has at most three positive roots counted with multiplicity;
      (b) P_k takes signs +, -, +, - at four rational points, so it has exactly three
          positive roots, all simple; the outer two are local maxima of Q_k, the middle
          one a local minimum;
      (c) for k = 14: the smallest root is a local maximiser that is NOT global;
          for k = 20: the global maximiser lies left of z = 2 (the paper's crossing).
    Only the standard library is used; there is no floating-point arithmetic in any
    verified inequality (floats are used only to *choose* rational test points).
    """
    from fractions import Fraction as Fr
    import math


    # Sparse polynomials: exponent -> coefficient.
    def padd(*ps):
        out = {}
        for p in ps:
            for e, c in p.items():
                out[e] = out.get(e, 0) + c
        return {e: c for e, c in out.items() if c != 0}


    def pmul(p, q):
        out = {}
        for e1, c1 in p.items():
            for e2, c2 in q.items():
                out[e1 + e2] = out.get(e1 + e2, 0) + c1 * c2
        return {e: c for e, c in out.items() if c != 0}


    def pscale(p, a):
        return {e: a * c for e, c in p.items() if a * c != 0}


    def pderiv(p):
        return {e - 1: e * c for e, c in p.items() if e != 0}


    def peval(p, z):
        return sum(c * z ** e for e, c in p.items())


    def P_poly(k):
        one_z = {0: 1, 1: 1}            # 1 + z
        one_zk = {0: 1, k: 1}           # 1 + z^k
        z = {1: 1}
        zk = {k: 1}
        H = padd(pscale(pmul(z, pmul(one_zk, one_zk)), 4),
                 pscale(pmul(zk, pmul(one_z, one_z)), k * k))
        Hp = pderiv(H)
        a = pscale(pmul(one_z, pmul(one_zk, H)), 8 + 2 * k)
        b = pmul(z, pmul(one_z, pmul(one_zk, Hp)))
        c = pscale(pmul(z, pmul(one_zk, H)), -10)
        d = pscale(pmul(zk, pmul(one_z, H)), -4 * k)
        return padd(a, b, c, d)


    def Q(k, z):
        H = 4 * z * (1 + z ** k) ** 2 + k * k * z ** k * (1 + z) ** 2
        return z ** (8 + 2 * k) * H / ((1 + z) ** 10 * (1 + z ** k) ** 4)


    def Q_upper(k, a, b):
        """Rational upper bound for Q_k on [a, b], 0 < a < b (numerator increasing,
        denominator increasing in z)."""
        H = 4 * b * (1 + b ** k) ** 2 + k * k * b ** k * (1 + b) ** 2
        return b ** (8 + 2 * k) * H / ((1 + a) ** 10 * (1 + a ** k) ** 4)


    def sgn(v):
        return (v > 0) - (v < 0)


    def float_score(beta, k):
        """Adjusted score dlJ/dbeta in floating point; it has the sign of P_k(e^beta).
        Used ONLY to choose rational test points, never to verify anything."""
        G = lambda u: 1 / (1 + math.exp(-u)) if u > -700 else 0.0
        w = lambda u: G(u) * (1 - G(u))
        I = 4 * w(beta) + k * k * w(k * beta)
        dI = 4 * w(beta) * (1 - 2 * G(beta)) + k ** 3 * w(k * beta) * (1 - 2 * G(k * beta))
        return 4 * (1 - G(beta)) + k * (1 - G(k * beta)) + 0.5 * dI / I


    def float_roots(k, lo=-6.0, hi=4.0, n=20000):
        bs = [lo + (hi - lo) * i / n for i in range(n + 1)]
        vals = [float_score(b, k) for b in bs]
        return [(math.exp(bs[i]), math.exp(bs[i + 1])) for i in range(n)
                if vals[i] == 0 or vals[i] * vals[i + 1] < 0]


    def verify_three_roots(k):
        P = P_poly(k)
        signs = [sgn(P[e]) for e in sorted(P)]
        changes = sum(s1 != s2 for s1, s2 in zip(signs, signs[1:]))
        assert changes == 3, (k, changes)
        brackets = float_roots(k)
        assert len(brackets) == 3, (k, brackets)
        # rational points: one below the first root, one between each pair, one above the last
        pts = [Fr(brackets[0][0]).limit_denominator(10 ** 6) / 2]
        pts += [Fr((brackets[i][1] + brackets[i + 1][0]) / 2).limit_denominator(10 ** 6) for i in range(2)]
        pts += [Fr(brackets[2][1]).limit_denominator(10 ** 6) * 2]
        assert 0 < pts[0] < pts[1] < pts[2] < pts[3], (k, pts)
        s = [sgn(peval(P, z)) for z in pts]
        assert s == [1, -1, 1, -1], (k, s, pts)
        return P, pts


    def main():
        print("(a)-(b) Exactly three simple positive roots of P_k (three roots of the adjusted score):")
        ks = list(range(7, 61))
        for k in ks:
            verify_three_roots(k)
        print(f"  verified for every integer k = {ks[0]}, ..., {ks[-1]}")

        # cross-check the symbolic expansion against the closed-form coefficient table
        for k in (14, 20):
            P = P_poly(k)
            table = {1: 4 * (2 * k + 9), 2: 4 * (2 * k - 1), k: k * k * (3 * k + 8),
                     k + 1: 9 * k ** 3 + 16 * k * k + 16 * k + 108, k + 2: 9 * k ** 3 + 8 * k * k + 16 * k - 12,
                     k + 3: 3 * k ** 3, 2 * k: -k * k * (k - 8), 2 * k + 1: -3 * k ** 3 + 16 * k * k + 8 * k + 108,
                     2 * k + 2: -3 * k ** 3 + 8 * k * k + 8 * k - 12, 2 * k + 3: -k ** 3, 3 * k + 1: 36, 3 * k + 2: -4}
            assert P == table, k
        print("  closed-form coefficient table agrees with symbolic expansion for k = 14, 20")

        print("  location of z = 2 relative to the roots (used in the proof of Example 1):")
        for k in (14, 20):
            P = P_poly(k)
            s = [sgn(peval(P, z)) for z in (Fr(1), Fr(5, 4), Fr(2), Fr(16))]
            assert s == [1, -1, 1, -1], (k, s)
            print(f"  k = {k}: P_k signs at z = 1, 5/4, 2, 16 are +,-,+,-, so r1 < 5/4 < r2 < 2 < r3 < 16")

        print("(c) k = 14: the smallest root is a local but not global maximiser")
        P14 = P_poly(14)
        a, b = Fr(11159, 10000), Fr(11161, 10000)
        assert peval(P14, a) > 0 > peval(P14, b)
        assert Q_upper(14, a, b) < Fr(121, 1000) < Fr(154, 1000) < Q(14, Fr(9))
        print("  r1 in (1.1159, 1.1161);  Q14(r1) < 0.121 < 0.154 < Q14(9)")

        print("    k = 20: the global maximiser is the smallest root")
        P20 = P_poly(20)
        a, b = Fr(8999, 1000), Fr(9001, 1000)
        assert peval(P20, a) > 0 > peval(P20, b)
        assert Q_upper(20, a, b) < Fr(159, 1000) < Fr(213, 1000) < Q(20, Fr(134, 125))
        print("  r3 in (8.999, 9.001);  Q20(r3) < 0.159 < 0.213 < Q20(1.072)")

        print("CHECK PASSED (exact rational arithmetic)")


    main()


def s2_signs():
    """Section S2: signs at the stated points."""
    # Section S2 checks: coefficient formulas and three sign changes of P_k for m1=6, y1=5 (k=7..60),
    # and the four fixed-point signs P(1)>0, P(1+3/k)<0, P(2)>0, P(10 or 2m1+2)<0 in exact rational arithmetic.
    # Requires sympy.
    from fractions import Fraction as F
    import sympy as sp
    z = sp.symbols('z')
    def P(zv, k, m, y):
        a = zv ** k
        K = m * zv * (1 + a) ** 2 + k ** 2 * a * (1 + zv) ** 2
        return 2 * K * ((y + (y - m) * zv) * (1 + a) + k * (1 + zv)) + m * zv * (1 - zv) * (1 + a) ** 3 + k ** 3 * a * (1 - a) * (1 + zv) ** 3
    bad = 0
    for m, y in [(4, 4), (6, 5)]:
        for k in range(7, 61):
            s = [P(F(1), k, m, y) > 0, P(1 + F(3, k), k, m, y) < 0, P(F(2), k, m, y) > 0, P(F(10), k, m, y) < 0]
            if not all(s):
                bad += 1
                print(m, y, k, s)
    print("bad", bad)
    for m, y, t in [(20, 20, 40), (20, 19, 40), (50, 50, 100), (50, 49, 100)]:
        print(m, y, t, [P(F(1), t, m, y) > 0, P(1 + F(3, t), t, m, y) < 0, P(F(2), t, m, y) > 0, P(F(2 * m + 2), t, m, y) < 0])
    # coefficients nonsep check vs reviewer, k=20 generic
    for k in [9, 20]:
        poly = sp.Poly(sp.expand(P(z, k, 6, 5)), z)
        d = dict((e[0], c) for e, c in zip(poly.monoms(), poly.coeffs()))
        rv = {1:6 * (2 * k + 11), 2:6 * (2 * k - 3), k:k ** 2 * (3 * k + 10), k + 1:9 * k ** 3 + 18 * k ** 2 + 24 * k + 198, k + 2:9 * k ** 3 + 6 * k ** 2 + 24 * k - 54, k + 3:k ** 2 * (3 * k - 2), 2 * k:-k ** 2 * (k - 10), 2 * k + 1:-3 * k ** 3 + 18 * k ** 2 + 12 * k + 198, 2 * k + 2:-3 * k ** 3 + 6 * k ** 2 + 12 * k - 54, 2 * k + 3:-k ** 2 * (k + 2), 3 * k + 1:66, 3 * k + 2:-18}
        print(k, d == {e:c for e, c in rv.items() if c != 0})
    ok = True
    for k in range(7, 61):
        poly = sp.Poly(sp.expand(P(z, k, 6, 5)), z)
        d = dict((e[0], c) for e, c in zip(poly.monoms(), poly.coeffs()))
        rv = {1:6 * (2 * k + 11), 2:6 * (2 * k - 3), k:k ** 2 * (3 * k + 10), k + 1:9 * k ** 3 + 18 * k ** 2 + 24 * k + 198, k + 2:9 * k ** 3 + 6 * k ** 2 + 24 * k - 54, k + 3:k ** 2 * (3 * k - 2), 2 * k:-k ** 2 * (k - 10), 2 * k + 1:-3 * k ** 3 + 18 * k ** 2 + 12 * k + 198, 2 * k + 2:-3 * k ** 3 + 6 * k ** 2 + 12 * k - 54, 2 * k + 3:-k ** 2 * (k + 2), 3 * k + 1:66, 3 * k + 2:-18}
        ok &= d == {e:c for e, c in rv.items() if c != 0}
        cs = [d[e] for e in sorted(d)]
        sc = sum(1 for a, b in zip(cs, cs[1:]) if a * b < 0)
        ok &= sc == 3
    print("all k coeffs & 3 sign changes:", ok)


def s2_3_nosep():
    """Section S2.3: design without separation, three simple roots.

    Exact checks for the non-separated logistic example of Section 5.3.

    Design X = (1, k)', m = (6, 1), y = (5, 1), logit link, one coefficient.
    With z = exp(beta),  Q_k(z) = exp{2 l_J(log z; k)} = z^(10+2k) H_k(z) / {(1+z)^14 (1+z^k)^4},
    H_k(z) = 6 z (1+z^k)^2 + k^2 z^k (1+z)^2, and the adjusted score S(beta; k) has the sign of Q_k'(z).

    (i)  For every integer k in 7..60, P_k (the numerator of Q_k' with its factors that are positive on
         (0, inf) removed) has exactly three positive zeros, all simple, and P_k alternates in sign
         (+, -, +, -) at four rational points bracketing them.  Exact rational arithmetic throughout.
    (ii) For k = 8, the smallest zero z_1 lies in (A, B) and Q_8(z_1) < Q_8(C), with A, B, C rational.
    """
    import sympy as sp
    from fractions import Fraction as Fr
    import time
    import numpy as np

    z = sp.symbols('z', positive=True)

    def Q(k):
        H = 6 * z * (1 + z ** k) ** 2 + k ** 2 * z ** k * (1 + z) ** 2
        return z ** (10 + 2 * k) * H / ((1 + z) ** 14 * (1 + z ** k) ** 4)

    def P(k):
        num = sp.Poly(sp.expand(sp.numer(sp.together(sp.diff(Q(k), z)))), z)
        pos = sp.Poly(z ** (9 + 2 * k) * (1 + z) ** 15 * (1 + z ** k) ** 5, z)   # positive on (0, inf)
        g = sp.gcd(num, pos)                                         # its factors are z, 1+z and cyclotomic
        return sp.Poly(sp.cancel(num.as_expr() / g.as_expr()), z)      # polynomials, all positive on (0, inf)

    def q(x):  # Fraction -> sympy Rational
        return sp.Rational(x.numerator, x.denominator)

    def bracket(p):
        r = sorted(float(x.real) for x in np.roots([float(c) for c in p.all_coeffs()])
                   if abs(x.imag) < 1e-9 and x.real > 0)
        pts = [r[0] / 2, (r[0] + r[1]) / 2, (r[1] + r[2]) / 2, 2 * r[2]]
        return r, [Fr(round(v * 10 ** 6), 10 ** 6) for v in pts]

    print("(i) three simple positive zeros for k = 7..60")
    for k in range(7, 61):
        t0 = time.time()
        p = P(k)
        n_pos = p.count_roots(0, sp.oo) - (1 if p.eval(0) == 0 else 0)     # Sturm count on (0, inf)
        squarefree = sp.degree(sp.gcd(p, p.diff(z)), z) == 0
        r, pts = bracket(p)
        assert 0 < pts[0] < pts[1] < pts[2] < pts[3], (k, pts)
        sgn_P = [int(sp.sign(p.eval(q(x)))) for x in pts]
        dQ = sp.diff(Q(k), z)
        sgn_Q = [int(sp.sign(dQ.subs(z, q(x)))) for x in pts]                # cross-check on Q_k' itself
        ok = n_pos == 3 and squarefree and sgn_P == [1, -1, 1, -1] and sgn_Q == sgn_P
        print(f"k={k:2d}  positive zeros={n_pos}  simple={squarefree}  signs={sgn_P}  "
              f"points={[str(x) for x in pts]}  {'OK' if ok else 'FAIL'}  ({time.time() - t0:.1f}s)", flush=True)
        assert ok

    print("\n(ii) k = 8")
    k = 8
    p = P(k)
    A, B, C = Fr(12926, 10000), Fr(12927, 10000), Fr(11, 3)
    sA, sB = int(sp.sign(p.eval(q(A)))), int(sp.sign(p.eval(q(B))))
    print("sign P_8 at A, B:", sA, sB, "  (P_8 > 0 below z_1 and < 0 above, so z_1 in (A, B))")
    assert sA == 1 and sB == -1
    # On [A, B] the numerator z^26 H_8(z) and the denominator (1+z)^14 (1+z^8)^4 are both increasing,
    # so Q_8(z_1) <= B^26 H_8(B) / {(1+A)^14 (1+A^8)^4}.
    H = lambda x: 6 * x * (1 + x ** 8) ** 2 + 64 * x ** 8 * (1 + x) ** 2
    upper = B ** 26 * H(B) / ((1 + A) ** 14 * (1 + A ** 8) ** 4)
    valC = C ** 26 * H(C) / ((1 + C) ** 14 * (1 + C ** 8) ** 4)
    print("upper bound for Q_8(z_1):", float(upper), "  Q_8(11/3):", float(valC), "  upper < Q_8(11/3):", upper < valC)
    assert upper < valC
    assert upper < Fr(3856, 10 ** 6) and valC > Fr(4167, 10 ** 6)   # the decimal bounds quoted in the proof
    print('quoted bounds 0.003856 and 0.004167 verified')
    print("in l_J units: l_J(beta_1) <=", 0.5 * np.log(float(upper)), " < l_J(log(11/3)) =", 0.5 * np.log(float(valC)))


def s2_3_bounds():
    """Section S2.3: bounds on Q_8."""
    # Exact-arithmetic checks for Example 2(iii): m1=6, y1=5, t in [8,9].
    from fractions import Fraction as F
    m1, y1 = 6, 5
    def Q(z, t):  # Q_t(z)=exp{2 l_J(log z;t)}, integer t, exact
        K = m1 * z * (1 + z ** t) ** 2 + t * t * z ** t * (1 + z) ** 2
        return z ** (2 * y1 + 2 * t) * K / ((1 + z) ** (2 * m1 + 2) * (1 + z ** t) ** 4)
    def num(z, t):
        return z ** (2 * y1 + 2 * t) * (m1 * z * (1 + z ** t) ** 2 + t * t * z ** t * (1 + z) ** 2)
    def den(z, t):
        return (1 + z) ** (2 * m1 + 2) * (1 + z ** t) ** 4
    def zeros(t):
        P = P_poly(m1, y1, t)
        lead = abs(P[-1])
        B = 1 + max(F(abs(c), lead) for c in P[:-1])
        iv = isolate(P, F(0), B)
        out = []
        for l, r in iv:
            l = F(l)
            r = F(r)
            if peval(P, l) == 0:
                j = 1
                while (peval(P, r / 2 ** j) > 0) == (peval(P, r) > 0):
                    j += 1
                l = r / 2 ** j
            sl = peval(P, l) > 0
            for _ in range(50):
                m = (l + r) / 2
                if (peval(P, m) > 0) == sl:
                    l = m
                else:
                    r = m
            out.append((l, r, sl))
        return P, out
    for t in (8, 9):
        P, zs = zeros(t)
        print(f"t={t}: {len(zs)} positive zeros:", [ (round(float(l), 6), '+->-' if s else '-->+') for l, r, s in zs], " P(2)>0:", peval(P, F(2)) > 0)
    # t=8: Q^-(8)=max{Q(r1),Q(2)}; Q(r1) bound from (1.2926,1.2927); compare with Q(11/3)
    a, b = F(12926, 10000), F(12927, 10000)
    print("t=8: sup_[a,b] Q <=", float(num(b, 8) / den(a, 8)), " Q(2) =", float(Q(F(2), 8)), " Q(11/3) =", float(Q(F(11, 3), 8)))
    assert num(b, 8) / den(a, 8) < Q(F(11, 3), 8) and Q(F(2), 8) < Q(F(11, 3), 8)
    # t=9: Q^+(9)=Q(r3); bound r3 by 4-decimal bracket; Q^-(9) >= Q(c) at c near r1
    P9, zs9 = zeros(9)
    l3 = zs9[2][0]
    import math
    k = math.floor(float(l3) * 10 ** 4)
    while not (peval(P9, F(k, 10 ** 4)) > 0 and peval(P9, F(k + 1, 10 ** 4)) < 0):
        k += 1
    a3, b3 = F(k, 10 ** 4), F(k + 1, 10 ** 4)
    ub = num(b3, 9) / den(a3, 9)
    c = F(round(float(zs9[0][0]) * 10 ** 4), 10 ** 4)
    print(f"t=9: r3 in ({float(a3)},{float(b3)}); Q^+(9) <= {float(ub):.6e}; Q(c={float(c)}) = {float(Q(c, 9)):.6e}")
    assert Q(c, 9) > ub
    print("All checks passed.")


def s2_6_m20():
    """Section S2.6: m1 = 20, t = 40."""
    # Exact-arithmetic verification for the m1=20 logistic examples (pure Python integers and fractions).
    from fractions import Fraction as F
    import math
    def check(m1, y1, t, zbig):
        P = P_poly(m1, y1, t)
        print(f"m1={m1} y1={y1} t={t}: degree {len(P) - 1}, coefficient sign changes {signchanges(P)}")
        lead = abs(P[-1])
        B = 1 + max(F(abs(c), lead) for c in P[:-1])
        ivs = isolate(P, F(0), B)
        print("  positive zeros isolated:", len(ivs))
        for l, r in ivs:
            l = F(l)
            r = F(r)
            if peval(P, l) == 0:   # left endpoint 0 is a root of P (no constant term); move inside (l,r)
                j = 1
                while (peval(P, r / 2 ** j) > 0) == (peval(P, r) > 0):
                    j += 1
                l = r / 2 ** j
            sl = peval(P, l) > 0
            for _ in range(40):
                m = (l + r) / 2
                if (peval(P, m) > 0) == sl:
                    l = m
                else:
                    r = m
            print("   zero z in (%.6f, %.6f), beta ~ %.5f, sign %s to %s" % (float(l), float(r), math.log(float(l)), '+' if sl else '-', '-' if sl else '+'))
        # decimal bracket of the first zero, 4 decimals
        l, r = ivs[0]
        z = F(l)
        k = math.floor(float(l) * 10 ** 4)
        a = F(k, 10 ** 4)

        while not (peval(P, a) > 0 and peval(P, a + F(1, 10 ** 4)) < 0):
            k += 1
            a = F(k, 10 ** 4)
        b = a + F(1, 10 ** 4)
        num, den = Qbounds(m1, y1, t)
        ub = num(b) / den(a)
        val = num(zbig) / den(zbig)
        print(f"  P({a})>0>P({b}); sup over [{float(a)},{float(b)}] of Q <= {float(ub):.4e}; Q({zbig}) = {float(val):.4e}")
        assert ub < val
        print("  => the smallest root is a strict local maximizer of l_J but not a global one")
    for y1, zbig in [(20, F(41)), (19, F(13))]:
        check(20, y1, 40, zbig)


def s2_6_m50():
    """Section S2.6: m1 = 50, t = 100."""
    import math
    for (m1, y1, t, zbig) in [(50, 50, 100, F(101)), (50, 49, 100, F(33))]:
        P, ref = main(m1, y1, t, zbig)
        num, den = Qbounds(m1, y1, t)
        (l1, r1) = ref[0]
        # crude upper bound on Q over a window [a,b] containing the first zero, with exact rationals a,b
        a = F(1)
        b = F(105, 100)   # z in [1,1.05] i.e. beta in [0, 0.0488]
        assert a < l1 and r1 < b
        ub = num(b) / den(a)
        val = num(zbig) / den(zbig)
        print("  first local max z in (%.6f,%.6f); sup_[1,1.05] Q <= %.4e ; Q(%s) = %.4e ; ratio %.3e" % (float(l1), float(r1), float(ub), zbig, float(val), float(val / ub)))
        assert ub < val
        print("  => first local maximizer is not global (exact)")


def s5_large_t():
    """Additional check, not reported in the paper: count detected score sign changes on a logarithmic grid.

    Uses 50-digit arithmetic at selected values of t; not a certificate of
    all roots or of the entire real interval.
    """
    import mpmath as mp
    mp.mp.dps = 50
    def U(beta, t, m1, y1):
        G = lambda u: 1 / (1 + mp.e ** (-u))
        w = lambda u: G(u) * (1 - G(u))
        # derivative of l_J = y1 log G + (m1-y1) log(1-G) + log G(t b) + 0.5 log(m1 w(b) + t^2 w(t b))
        g1 = y1 * (1 - G(beta)) - (m1 - y1) * G(beta) + t * (1 - G(t * beta))
        num = m1 * w(beta) * (1 - 2 * G(beta)) + t ** 3 * w(t * beta) * (1 - 2 * G(t * beta))
        return g1 + mp.mpf(1) / 2 * num / (m1 * w(beta) + t ** 2 * w(t * beta))
    grid = [mp.mpf(10) ** (k / 40) for k in range(-320, 40)]  # 1e-8 to 10**0.975
    def roots(t, m1, y1):
        vals = [U(b, t, m1, y1) for b in grid]
        return sum(1 for a, b in zip(vals, vals[1:]) if a * b < 0)
    ts = [6.25, 6.5, 7, 8, 10, 14, 20, 40, 60, 100, 200, 400, 700, 1000]
    for (m1, y1, lab) in [(4, 4, "Example 1"), (6, 5, "Example 2")]:
        print(lab, [(t, roots(mp.mpf(t), m1, y1)) for t in ts])


PARTS = [
    (s2_2_example1, 'Section S2.2: Example 1, three roots for t = 7,...,60'),
    (s2_signs, 'Section S2: signs at the stated points'),
    (s2_3_nosep, 'Section S2.3: design without separation, three simple roots'),
    (s2_3_bounds, 'Section S2.3: bounds on Q_8'),
    (s2_6_m20, 'Section S2.6: m1 = 20, t = 40'),
    (s2_6_m50, 'Section S2.6: m1 = 50, t = 100'),
    (s5_large_t, 'Additional check (not reported in the paper): three sign changes up to t = 1000 (50 digits)'),
]
SLOW = {s2_3_nosep}

if __name__ == "__main__":
    skip = "--skip-slow" in sys.argv
    for f, title in PARTS:
        print("\n" + "=" * 78 + "\n" + title + "\n" + "=" * 78, flush=True)
        if skip and f in SLOW:
            print("skipped (--skip-slow)")
            continue
        f()
