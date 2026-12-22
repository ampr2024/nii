"""Exact verification of the numerical inequalities in Section 4 of the paper
(the proof of Theorem A for n >= 10 without computer search or certificates)
and in its Appendices B, C and D.

Paper: K. Gongopadhyay and A. Pratoussevitch, Schwartz's conjecture for
(n, infinity, infinity) complex hyperbolic triangle groups.  Numbers such
as "Lemma 4.2.4" refer to the current version of the paper; the LaTeX label
is given in brackets, e.g. [lem:region].

What is checked, in the order of the paper:
  Lemma 4.2.1 [lem:elem]          enclosures of sin(pi/n), cos(pi/n), n = 10..17
  Lemma 4.2.2 [lem:range]         the numerical steps of its proof
  Lemma 4.2.3 [lem:tenclose]      the numerical step of its proof
  Lemma 4.2.4 [lem:region]        parts (a), (b), (c) and their proofs (Table 5)
  Lemma 4.2.5 [lem:pos]           the inequality c eta_0 > 2 s y
  Proposition 4.4.4 [prop:closed] the comparisons in its proof (Appendix B)
  Lemma B.1 [lem:lower]          the constant kappa_0
  Proposition B.2 [prop:B10]     the cone condition (W2) for all n >= 10
  Lemma C.1 [lem:E2]             the elementary slice inequality
  Proposition C.2 [prop:slicebounds]
                                 the slices for n >= 16
  Lemma D.1 [lem:dualconst]      the formula for G(Lambda, varsigma)
  Lemma D.2 [lem:box]            the general bounds in its proof, the sign of
                                 the derivatives of G
  Proposition 4.7.2 [prop:middlebounds]
                                 via Tables 6 and 7 (proof in Appendix D)
  Section 4, "Bounds and arithmetic"
                                 the margins quoted there

How it is checked.  Every inequality is decided in exact rational
arithmetic.  Real numbers are enclosed in intervals with rational endpoints,
rounded outwards to multiples of 2**-K.  Square roots are enclosed with the
integer square root, pi by 3.14159265 < pi < 3.14159266, and sin(pi/n),
cos(pi/n) by the Taylor bounds of Lemma 4.2.1(a).  Polynomial identities are
checked exactly: as identities between polynomials with rational
coefficients, or, for identities between rational functions, at more
rational points than the degree of the cleared numerator.  Root counts on
intervals use Sturm sequences of exact rational polynomials.  No
floating-point number decides anything; floats appear only in the printed
output.

Every test, including the preconditions of the interval arithmetic, is an
explicit test and not an assert statement, so python3 -O does not skip any.

Not checked: the analytic (non-numerical) steps of the proofs.  The polynomial identities and numerical comparisons of
Sections 2.2, 2.3 and 3.2 are checked by identities.py.

Usage:  python3 free_bounds.py      (prints each check; exit code 1 on failure)
"""
from fractions import Fraction as F
from math import isqrt, floor, ceil
import sys

K = 160                      # outward rounding to multiples of 2**-K
SCALE = 1 << K
Q = F                        # decimal literals: Q("0.1847") is exactly 1847/10000


def rd(q):  # round down
    return F(floor(q * SCALE), SCALE)


def ru(q):  # round up
    return F(ceil(q * SCALE), SCALE)


def require(condition, message):
    """Explicit test: unlike an assert statement, it is not skipped under python3 -O."""
    if not condition:
        raise ArithmeticError(message)


class I:
    """Closed interval [lo, hi] with rational endpoints."""

    def __init__(self, lo, hi=None):
        lo = F(lo)
        hi = lo if hi is None else F(hi)
        require(lo <= hi, "empty interval")
        self.lo, self.hi = lo, hi

    @staticmethod
    def c(x):
        return x if isinstance(x, I) else I(x)

    def __add__(a, b):
        b = I.c(b); return I(rd(a.lo + b.lo), ru(a.hi + b.hi))
    __radd__ = __add__

    def __neg__(a):
        return I(-a.hi, -a.lo)

    def __sub__(a, b):
        return a + (-I.c(b))

    def __rsub__(a, b):
        return I.c(b) - a

    def __mul__(a, b):
        b = I.c(b)
        p = [a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi]
        return I(rd(min(p)), ru(max(p)))
    __rmul__ = __mul__

    def inv(a):
        require(a.lo > 0 or a.hi < 0, "division by an interval containing 0")
        return I(rd(1 / a.hi), ru(1 / a.lo))

    def __truediv__(a, b):
        return a * I.c(b).inv()

    def __rtruediv__(a, b):
        return I.c(b) * a.inv()

    def __pow__(a, k):
        r = I(1)
        for _ in range(k):
            r = r * a
        return r

    def __repr__(self):
        return "[%.7f, %.7f]" % (float(self.lo), float(self.hi))


def sqrt_down(q):
    require(q >= 0, "square root of a negative number")
    return F(isqrt(floor(q * SCALE * SCALE)), SCALE)


def sqrt_up(q):
    r = F(isqrt(ceil(q * SCALE * SCALE)) + 1, SCALE)
    require(r * r >= q, "upper bound for a square root is too small")
    return r


def sqrt(a):
    a = I.c(a)
    return I(sqrt_down(a.lo), sqrt_up(a.hi))


def lo(x):
    return x.lo if isinstance(x, I) else F(x)


def hi(x):
    return x.hi if isinstance(x, I) else F(x)


def show(x):
    return repr(x) if isinstance(x, I) else "%.7f" % float(x)


# ------------------------------------------- polynomials over the rationals ---
class P:
    """Polynomial c[0] + c[1] x + c[2] x^2 + ... with rational coefficients."""

    def __init__(self, c):
        c = [F(v) for v in c]
        while len(c) > 1 and c[-1] == 0:
            c.pop()
        self.c = c if c else [F(0)]

    @staticmethod
    def of(x):
        return x if isinstance(x, P) else P([x])

    def deg(self):
        return -1 if self.c == [0] else len(self.c) - 1

    def __add__(a, b):
        b = P.of(b); n = max(len(a.c), len(b.c))
        return P([(a.c[i] if i < len(a.c) else 0) + (b.c[i] if i < len(b.c) else 0) for i in range(n)])
    __radd__ = __add__

    def __neg__(a):
        return P([-v for v in a.c])

    def __sub__(a, b):
        return a + (-P.of(b))

    def __rsub__(a, b):
        return P.of(b) - a

    def __mul__(a, b):
        b = P.of(b)
        r = [F(0)] * (len(a.c) + len(b.c) - 1)
        for i, u in enumerate(a.c):
            if u:
                for j, v in enumerate(b.c):
                    r[i + j] += u * v
        return P(r)
    __rmul__ = __mul__

    def __pow__(a, k):
        r = P([1])
        for _ in range(k):
            r = r * a
        return r

    def __eq__(a, b):
        return (a - P.of(b)).c == [0]

    def __call__(a, x):          # Horner; x may be a Fraction or an interval
        r = F(0)
        for v in reversed(a.c):
            r = r * x + v
        return r

    def d(a):                    # derivative
        return P([i * a.c[i] for i in range(1, len(a.c))] or [0])


X = P([0, 1])


def pdivmod(a, b):
    q, r = P([0]), P(a.c)
    while r.deg() >= b.deg() >= 0:
        t = P([0] * (r.deg() - b.deg()) + [r.c[-1] / b.c[-1]])
        q, r = q + t, r - t * b
    return q, r


def sturm(p):
    seq = [p, p.d()]
    while True:
        _, r = pdivmod(seq[-2], seq[-1])
        if r.deg() < 0:
            return seq
        seq.append(-r)


def nroots(p, a, b):
    """Number of distinct real roots of p in (a, b], by Sturm's theorem."""
    def var(x):
        v = [u for u in (q(x) for q in seq) if u != 0]
        return sum(1 for u, w in zip(v, v[1:]) if (u > 0) != (w > 0))
    seq = sturm(p)
    return var(F(a)) - var(F(b))


class R5:
    """Exact numbers a + b*sqrt(5) with rational a, b."""

    def __init__(self, a, b=0):
        self.a, self.b = F(a), F(b)

    @staticmethod
    def of(x):
        return x if isinstance(x, R5) else R5(x)

    def __add__(x, y):
        y = R5.of(y); return R5(x.a + y.a, x.b + y.b)
    __radd__ = __add__

    def __neg__(x):
        return R5(-x.a, -x.b)

    def __sub__(x, y):
        return x + (-R5.of(y))

    def __rsub__(x, y):
        return R5.of(y) - x

    def __mul__(x, y):
        y = R5.of(y); return R5(x.a * y.a + 5 * x.b * y.b, x.a * y.b + x.b * y.a)
    __rmul__ = __mul__

    def __truediv__(x, y):
        y = R5.of(y); n = y.a * y.a - 5 * y.b * y.b
        return x * R5(y.a / n, -y.b / n)

    def __eq__(x, y):
        y = R5.of(y); return x.a == y.a and x.b == y.b


# -------------------------------------------------------------------- checks ---
FAIL = []
COUNT = [0]


def check(name, cond, info=""):
    COUNT[0] += 1
    print(("  ok   " if cond else "  FAIL ") + name + ("   " + info if info else ""))
    if not cond:
        FAIL.append(name)


def section(title):
    print("\n" + title)


# =========================================================== Lemma 4.2.1 (a) ===
PI = I(Q("3.14159265"), Q("3.14159266"))


def sin_lo(x):   # x - x^3/6 + x^5/120 - x^7/5040 < sin x            (0 < x <= 1)
    return x - x**3 / 6 + x**5 / 120 - x**7 / 5040


def sin_hi(x):   # sin x < x - x^3/6 + x^5/120 - x^7/5040 + x^9/362880
    return sin_lo(x) + x**9 / 362880


def cos_lo(x):   # 1 - x^2/2 + x^4/24 - x^6/720 < cos x
    return 1 - x**2 / 2 + x**4 / 24 - x**6 / 720


def cos_hi(x):   # cos x < 1 - x^2/2 + x^4/24 - x^6/720 + x^8/40320
    return cos_lo(x) + x**8 / 40320


def sin_cos_pi_over(n):
    """Lemma 4.2.1(a): the bounds applied at the endpoints of the enclosure of pi/n
    (sin increases and cos decreases on (0, 1])."""
    x = PI / n
    l, h = x.lo, x.hi
    require(0 < l and h <= 1, "pi/n is not in (0, 1]")
    return I(rd(sin_lo(l)), ru(sin_hi(h))), I(rd(cos_lo(h)), ru(cos_hi(l)))


section("Lemma 4.2.1 [lem:elem](a): enclosures of s = sin(pi/n) and c = cos(pi/n)")
SC = {}
for n in range(10, 18):
    s, c = sin_cos_pi_over(n)
    SC[n] = (s, c, s * s)
    check("n=%d: s+ - s- < 1e-7 and c+ - c- < 1e-7" % n,
          s.hi - s.lo < Q(1, 10**7) and c.hi - c.lo < Q(1, 10**7), "s in %s, c in %s" % (s, c))
s5, c5 = sin_cos_pi_over(5)                  # sin(pi/5), used in the proof of Lemma D.2
s10, c10, S10 = SC[10]
s11, c11, S11 = SC[11]
s12, c12, S12 = SC[12]
s17, c17, S17 = SC[17]
SQ2, SQ3, SQ5, SQ7, SQ15 = sqrt(2), sqrt(3), sqrt(5), sqrt(7), sqrt(15)


def artanh_up(x):
    """Lemma 4.2.1(b): artanh x <= x + x^3/(3(1-x^2)) for 0 <= x < 1."""
    x = F(x)
    require(0 <= x < 1, "the bound for artanh x needs 0 <= x < 1")
    return x + x**3 / (3 * (1 - x * x))


def L0(t, S):      # Lambda_0(t, S), eq. (29) [eq:L0]
    t = I.c(t)
    return 4 * (1 + t * t - S) + 4 * sqrt((1 - S / (t * t)) * (t**4 + (3 - S) * t * t + S))


def eta_plus(t, S):
    return I.c(t) * (L0(t, S) + 2)


def ups(t, S):     # Upsilon(t, S)
    t = I.c(t)
    return sqrt(1 - t * t) * (eta_plus(t, S) + 2 * t)


# ============================================================== Lemma 4.2.2 ===
section("Lemma 4.2.2 [lem:range]: the numerical steps of the proof")
M10 = (3 + SQ5) / 2           # m = 3 - 4S >= (3+sqrt5)/2 for n >= 10


def theta2(t, m):             # Theta_2 from the proof of Lemma 3.2.5 [lem:spectral]
    return m * m + 4 * m * t * t - 4 * m * t - 6 * m - 16 * t**3 + 24 * t * t - 12 * t + 13


check("t_B < 7/20: 2/(m + 13/4) < 7/20 for m >= (3+sqrt5)/2", hi(2 / (M10 + Q(13, 4))) < Q(7, 20),
      "2/(m+13/4) <= %s" % show(hi(2 / (M10 + Q(13, 4)))))
ms = [Q(0), Q(1), Q(2)]       # identities of quadratic polynomials in m: three points suffice
check("Theta_2(1/3) = (m - 23/9)(m - 13/3)",
      all(theta2(Q(1, 3), m) == (m - Q(23, 9)) * (m - Q(13, 3)) for m in ms))
check("Theta_2(7/20) = m^2 - 6.91 m + 11.054",
      all(theta2(Q(7, 20), m) == m * m - Q("6.91") * m + Q("11.054") for m in ms))
check("Theta_2(1) = (m - 3)^2", all(theta2(Q(1), m) == (m - 3)**2 for m in ms))
check("Theta_2(1/3) < 0 for (3+sqrt5)/2 <= m < 3: (3+sqrt5)/2 > 23/9 and 3 < 13/3",
      lo(M10) > Q(23, 9) and 3 < Q(13, 3))
v1, v2 = M10 * M10 - Q("6.91") * M10 + Q("11.054"), 9 - Q("6.91") * 3 + Q("11.054")
check("m^2 - 6.91 m + 11.054 < 0 at m = (3+sqrt5)/2 and at m = 3 (convex in m)",
      hi(v1) < 0 and v2 < 0, "%s, %s" % (show(v1), show(v2)))
# eta_+(1/3, S) from eq. (eq:eta) with m = 3 - 4S: compare the two radicands (quadratic in S)
check("eta_+(1/3,S) = (1/3)(m + 31/9) + sqrt((8/9)(m - 23/9)(41/9 - m)), m = 3 - 4S",
      all(Q(1, 3) * (Q(4, 9) + (3 - 4 * S) + 3) == Q(1, 3) * ((3 - 4 * S) + Q(31, 9)) and
          16 * (Q(1, 9) - S) * (Q(1, 81) + (3 - S) / 9 + S) ==
          Q(8, 9) * ((3 - 4 * S) - Q(23, 9)) * (Q(41, 9) - (3 - 4 * S)) for S in ms))


def eta13(m):
    return (m + Q(31, 9)) / 3 + sqrt(Q(8, 9) * (m - Q(23, 9)) * (Q(41, 9) - m))


check("eta_+(1/3,S) increases with m on [(3+sqrt5)/2, 3]: the radicand peaks at m = 32/9 > 3",
      Q(32, 9) > 3)
check("its minimum, at m = (3+sqrt5)/2, is at least 2.34", lo(eta13(M10)) >= Q("2.34"), show(eta13(M10)))
check("its maximum, at m = 3, is (58 + 8 sqrt7)/27 < 2.94",
      (3 + Q(31, 9)) / 3 == Q(58, 27) and Q(8, 9) * (3 - Q(23, 9)) * (Q(41, 9) - 3) == 64 * 7 / Q(27**2)
      and hi((58 + 8 * SQ7) / 27) < Q("2.94"), show((58 + 8 * SQ7) / 27))
v = (2 * SQ2 / 3) * (Q("2.34") + Q(2, 3))
check("(2 sqrt2/3)(2.34 + 2/3) > 2.83 > 8/3", lo(v) > Q("2.83") > Q(8, 3), show(v))
check("2 sqrt2 - 1/2 < 7/3", hi(2 * SQ2 - Q(1, 2)) < Q(7, 3), show(2 * SQ2 - Q(1, 2)))
section("Lemma 4.2.3 [lem:tenclose]: the numerical step of the proof")
check("(1/3)(2.94 + 2/3) < 2", (Q("2.94") + Q(2, 3)) / 3 < 2)

# ============================================================== Lemma 4.2.4 ===
section("Lemma 4.2.4 [lem:region](a): all n >= 10")
t2 = Q("0.272")
v = L0(t2, 0)
check("Lambda_0(0.272, 0) < 6.2036", v.hi < Q("6.2036"), show(v))
v = 8 / (3 * t2 * sqrt(1 - t2 * t2))
check("8/(3 t2 sqrt(1 - t2^2)) - 4 < 6.189 for t2 = 0.272 (Table 5, row (a))", v.hi - 4 < Q("6.189"), show(v - 4))
check("6.2036 <= 6.21 and 6.189 <= 6.21, so Lambda <= 6.21",
      Q("6.2036") <= Q("6.21") and Q("6.189") <= Q("6.21"))
check("min(6.21 t, 7/3 - 2t) <= 6.21 * 7/(3 * 8.21) < 1.765",
      Q("6.21") * Q(7, 3) / Q("8.21") == Q(7, 3) - 2 * (Q(7, 3) / Q("8.21"))
      and Q("6.21") * 7 / (3 * Q("8.21")) < Q("1.765"), "%.7f" % float(Q("6.21") * 7 / (3 * Q("8.21"))))
check("t(7/3 - 2t) <= 5/9 for t <= 1/3 (it increases up to t = 7/12 > 1/3)",
      Q(1, 3) * (Q(7, 3) - Q(2, 3)) == Q(5, 9) and Q(7, 12) > Q(1, 3))

section("Lemma 4.2.4 [lem:region](b): n >= 10")
t1 = Q("0.3128")
check("t1 = 0.3128 > sin(pi/10) >= s", t1 > s10.hi)
check("2/0.3128 - 2 > 4.3938 >= 4.393", 2 / t1 - 2 > Q("4.3938") >= Q("4.393"), "%.7f" % float(2 / t1 - 2))
v = L0(t1, S10)
check("Lambda_0(0.3128, sin^2(pi/10)) > 4.3963 >= 4.393", v.lo > Q("4.3963") >= Q("4.393"), show(v))
tc10 = 2 / Q("6.393")             # crossing of 4.393 t and 2 - 2t
check("max(4.393 t, 2 - 2t) >= 8.786/6.393 > 1.374",
      Q("4.393") * tc10 == 2 - 2 * tc10 == Q("8.786") / Q("6.393") and Q("8.786") / Q("6.393") > Q("1.374"),
      "%.7f" % float(Q("8.786") / Q("6.393")))

section("Lemma 4.2.4 [lem:region](b): 2 sqrt(Lambda) - 4y > 0.392")
check("f(t) = 2 sqrt(2/t - 2) - 4 sqrt(1 - t^2) decreases on [1/4, 0.3128]: f' < 0 iff 8t^5 < 1 + t, and 8/3^5 < 1",
      8 * Q(1, 3)**5 < 1)
t1 = Q("0.3128")
v = 2 * sqrt(2 / t1 - 2) - 4 * sqrt(1 - t1 * t1)
check("f(0.3128) > 0.392", v.lo > Q("0.392"), show(v))
v = 2 * sqrt(Q("4.393")) - 4 * sqrt(1 - t1 * t1)
check("2 sqrt(4.393) - 4 sqrt(1 - 0.3128^2) > 0.392 (for t >= 0.3128)", v.lo > Q("0.392"), show(v))

section("Lemma 4.2.4 [lem:region](c): n >= 16")
s16, c16, S16 = SC[16]
check("sin(pi/16) < 0.19510, sin^2(pi/16) < 0.03807, cos(pi/16) > 0.98078",
      s16.hi < Q("0.19510") and S16.hi < Q("0.03807") and c16.lo > Q("0.98078"),
      "s %s, S %s, c %s" % (s16, S16, c16))
v = ups(Q("0.286"), S16)
check("Upsilon(0.286, sin^2(pi/16)) > 2.6698 > 8/3, so t < 0.286", v.lo > Q("2.6698") > Q(8, 3), show(v))
t1p = Q("0.2665")
check("t1' = 0.2665 > sin(pi/16) >= s", t1p > s16.hi)
v = L0(t1p, S16)
check("Lambda_0(0.2665, sin^2(pi/16)) > 5.5037 >= 5.503", v.lo > Q("5.5037") >= Q("5.503"), show(v))
check("2/0.2665 - 2 > 5.5046 >= 5.503", 2 / t1p - 2 > Q("5.5046") >= Q("5.503"), "%.7f" % float(2 / t1p - 2))
tc = 2 / Q("7.503")               # crossing of 5.503 t and 2 - 2t
check("max(5.503 t, 2 - 2t) >= 11.006/7.503 > 1.4668",
      Q("5.503") * tc == 2 - 2 * tc == Q("11.006") / Q("7.503") and Q("11.006") / Q("7.503") > Q("1.4668"),
      "%.7f" % float(Q("11.006") / Q("7.503")))
check("t(2 - 2t) >= 3/8 on [1/4, 2/7.503] (it increases up to t = 1/2 > 2/7.503)",
      Q(1, 4) * (2 - Q(1, 2)) == Q(3, 8) and tc < Q(1, 2))
check("5.503 (2/7.503)^2 > 0.391 > 3/8", Q("5.503") * tc * tc > Q("0.391") > Q(3, 8),
      "%.7f" % float(Q("5.503") * tc * tc))
t = Q("0.286")
v = 8 * t / (3 * sqrt(1 - t * t)) - 4 * t * t
check("8 * 0.286 < 8/3, and 8t/(3 sqrt(1-t^2)) - 4t^2 < 0.4688 < 0.469 at t = 0.286",
      8 * t < Q(8, 3) and v.hi < Q("0.4688") < Q("0.469"), show(v))

# ============================================================== Lemma 4.2.5 ===
section("Lemma 4.2.5 [lem:pos]")
check("(4/3) cos(pi/10) > 1.26 and 2 sin(pi/10) < 0.62",
      (Q(4, 3) * c10).lo > Q("1.26") and (2 * s10).hi < Q("0.62"))

# ============================================================== Appendix B ===
section("Proposition 4.4.4 [prop:closed]: the comparisons in its proof (Appendix B)")
v = Q("1.765")**2 + Q(40, 9) + 16 * S10 / 9 - (12 - 16 * S10) * Q(8, 9)
check("(E_2 - E_3)/S <= 1.765^2 + 40/9 + 16 S_10/9 - (12 - 16 S_10) 8/9 < -1.579 < 0", v.hi < Q("-1.579"), show(v))
check("Y_c = eta - 2/eta < 7/3 - 6/7 = 31/21 (eta < 7/3)", Q(7, 3) - Q(6, 7) == Q(31, 21))
check("(31/21)/0.392 < 3.77 < 40/9", Q(31, 21) / Q("0.392") < Q("3.77") < Q(40, 9), "%.7f" % float(Q(31, 21) / Q("0.392")))
As, Bs = [Q(1), Q(2), Q(1, 3), Q(5, 7)], [Q(1), Q(3), Q(1, 2), Q(4, 9)]
Es = [Q(1), Q(3), Q(1, 2), Q(4, 9), Q(5, 2), Q(7, 3)]     # further sample points for the identities
check("(B + 4A/5)^2 - (A^2 + B^2) = A(8B/5 - 9A/25) (identity in A, B)",
      all((B_ + Q(4, 5) * A_)**2 - (A_ * A_ + B_ * B_) == A_ * (Q(8, 5) * B_ - Q(9, 25) * A_) for A_ in As + Es for B_ in Bs + Es))
check("Y_c^2 + 4/eta^2 + 16 Y_c/(5 eta) = eta^2 - (4/5) Y_c/eta for Y_c = eta - 2/eta (identity in eta)",
      all((e - 2 / e)**2 + 4 / (e * e) + Q(16, 5) * (e - 2 / e) / e == e * e - Q(4, 5) * (e - 2 / e) / e for e in Es))

section("Lemma B.1 [lem:lower]: the constant kappa_0")
check("eta~^2/eta^2 = 1 - (4/5)(1/eta^2 - 2/eta^4), and (1/eta^2 - 2/eta^4)' = (8 - 2 eta^2)/eta^5 <= 0 for eta >= 2",
      all(1 - Q(4, 5) * (e - 2 / e) / e**3 == 1 - Q(4, 5) * (1 / (e * e) - 2 / e**4) for e in Es)
      and all(-2 / e**3 + 8 / e**5 == (8 - 2 * e * e) / e**5 for e in Es))
check("value 9/10 at eta = 2 and kappa_0 = 10889/12005 at eta = 7/3; kappa_0 < 0.9071",
      1 - Q(4, 5) * (Q(1, 4) - Q(2, 16)) == Q(9, 10)
      and 1 - Q(4, 5) * (Q(9, 49) - 2 * Q(81, 2401)) == Q(10889, 12005) < Q("0.9071"))
check("4 + 2/c^2 >= 6 and (9/10) * 6 = 27/5", Q(9, 10) * 6 == Q(27, 5))
check("delta/(2Z) = 1/4 + S/(t eta_0) for delta = (Z + S)/2, Z = t eta_0/4 (identity)",
      all(((z + S_) / 2) / (2 * z) == Q(1, 4) + S_ / (4 * z) for z in As + Es for S_ in Bs + Es))

section("Proposition B.2 [prop:B10]: the cone condition (W2) for all n >= 10")
KAPPA0 = Q(10889, 12005)
check("sin^2(pi/10) < 0.0955", S10.hi < Q("0.0955"), show(S10))
check("0.1610 <= 1/6.21 <= 1/Lambda <= 1/4.393 <= 0.2277", 1 / Q("6.21") >= Q("0.1610") and 1 / Q("4.393") <= Q("0.2277"))
check("0.9428 < 2 sqrt2/3 and sqrt15/4 < 0.96825", (2 * SQ2 / 3).lo > Q("0.9428") and (SQ15 / 4).hi < Q("0.96825"))
v = 1 + 4 * Q(15, 16) / Q("1.374")**2
check("nu_0 = 1 + 4y^2/eta_0^2 <= 1 + 4 (15/16)/1.374^2 < 2.987", v < Q("2.987"), "%.7f" % float(v))
check("S nu_0 < 0.0955 * 2.987 < 0.2853", Q("0.0955") * Q("2.987") < Q("0.2853"))
check("2S/(t eta_0) >= 3.6 S, since t eta_0 <= 5/9", 2 / Q(5, 9) == Q("3.6"))
v = Q("0.392") / Q("1.765")**2
check("omega_0/eta_0^2 >= 0.392/1.765^2 > 0.1258", v > Q("0.1258"), "%.7f" % float(v))
u_lo, u_hi, y_lo, y_hi = Q("0.1610"), Q("0.2277"), Q("0.9428"), Q("0.96825")
br = 8 * y_hi + 16 * y_hi * u_hi + 8 * u_hi - Q(27, 5) * y_lo * (1 + 2 * u_lo)**2
check("8y + 16y/Lambda + 8/Lambda - (27/5) y (1 + 2/Lambda)^2 < 4.198", br < Q("4.198"), "%.7f" % float(br))
v = 4 * y_lo - 2 - Q("0.0955") * Q("4.198")
check("V_0 >= 4 * 0.9428 - 2 - 0.0955 * 4.198 > 1.370", v > Q("1.370"), "%.7f" % float(v))
check("0.1258 * 1.370 > 0.1723", Q("0.1258") * Q("1.370") > Q("0.1723"))


def T_B2(S_, u):   # the lower bound T(S, u) of the proof of Proposition B.2
    return (1 - Q("2.987") * S_) * (Q(1, 2) + 8 * u + Q("3.6") * S_) - KAPPA0 * (1 + 2 * u)**2 + Q("0.1723")


v = 8 * (1 - Q("0.2853")) - 4 * KAPPA0 * (1 + 2 * u_hi)
check("dT/du = 8(1 - 2.987 S) - 4 kappa_0 (1 + 2u) >= 8 * 0.7147 - 4 kappa_0 * 1.4554 > 0.43 > 0", v > Q("0.43"), "%.7f" % float(v))
check("T(S, u) is a concave quadratic in S: its S^2 coefficient is -3.6 * 2.987 < 0", Q("3.6") * Q("2.987") > 0)
v0, v1 = T_B2(Q(0), u_lo), T_B2(Q("0.0955"), u_lo)
check("T(0, 0.1610) > 0.375 and T(0.0955, 0.1610) > 0.110, so T > 0.11 on the box", v0 > Q("0.375") and v1 > Q("0.110"),
      "%.7f, %.7f" % (float(v0), float(v1)))

# ============================================================== Appendix C ===
section("Lemma C.1 [lem:E2]: the elementary slice inequality")
s0 = Q("0.354025")
check("s_0 = 0.354025 = 0.595^2", s0 == Q("0.595")**2)
check("x <= 3T/(1+T^2) < 1.32 for T <= 0.595, and (7/8) * 0.595 * 1.32 < 1",
      3 * Q("0.595") / (1 + Q("0.595")**2) < Q("1.32") and Q(7, 8) * Q("0.595") * Q("1.32") < 1)
Ts = [Q(k, 13) for k in range(1, 13)]           # rational sample points in (0, 1)
hs = [Q(0), Q(1, 2), Q(1), Q(2)]
check("2 xhat_T - T = T(3 - T^2)/(1+T^2) <= 3T/(1+T^2)",
      all(2 * (2 * T / (1 + T * T)) - T == T * (3 - T * T) / (1 + T * T) for T in Ts))


def rhoT(T, h):
    xh = 2 * T / (1 + T * T)
    return 2 * xh * (T * (1 + h)) - T * (2 * xh - T)


check("rho_T = s_T(1 + 4h + s_T)/(1 + s_T)",
      all(rhoT(T, h) == T * T * (1 + 4 * h + T * T) / (1 + T * T) for T in Ts for h in hs))
check("(xhat_T - T)^2 = s_T(1 - s_T)^2/(1 + s_T)^2",
      all((2 * T / (1 + T * T) - T)**2 == T * T * (1 - T * T)**2 / (1 + T * T)**2 for T in Ts))
f_num, f_den = X * (1 - X)**2, (1 + X)**2        # f(s) = s(1-s)^2/(1+s)^2
check("f'(s) = (1-s)(1-4s-s^2)/(1+s)^3 for f(s) = s(1-s)^2/(1+s)^2",
      (f_num.d() * f_den - f_num * f_den.d()) * (1 + X)**3 == (1 - X) * (1 - 4 * X - X * X) * f_den**2)
r = R5(-2, 1)                                    # sqrt5 - 2
check("s = sqrt5 - 2 solves 1 - 4s - s^2 = 0, and f(sqrt5 - 2) = (5 sqrt5 - 11)/2 (exact in Q(sqrt5))",
      1 - 4 * r - r * r == 0 and r * (1 - r) * (1 - r) / ((1 + r) * (1 + r)) == R5(Q(-11, 2), Q(5, 2)))
v = (5 * SQ5 - 11) / 2
check("(5 sqrt5 - 11)/2 < 1/11, so 1/(1 + (xhat_T - T)^2) > 11/12", v.hi < Q(1, 11) and 1 / (1 + Q(1, 11)) == Q(11, 12), show(v))


def Qh(s_, h):     # the quadratic Q_T(l_T) of the last step
    return ((1 + s_)**2 * (3 * (1 + h)**2 - Q(7, 4) * (1 + h) + Q(539, 768) * s_ * (1 + h)**2)
            - (1 + 4 * h + s_) * (1 + s_) - s_ * (1 + 4 * h + s_)**2)


def stepQ(T, h):   # (1+s_T)^2/s_T times the bound of the second step at d = 7T/8, with 1/(1+...) replaced by 11/12
    x, d, r_ = T * (1 + h), Q(7, 8) * T, rhoT(T, h)
    return (1 + T * T)**2 / (T * T) * (3 * x * x - 2 * d * x - r_ * (1 + r_) + Q(11, 12) * d * d * x * x)


# For fixed h, (1+T^2)^2 [...] and T^2 Q(T^2, h) are polynomials in T of degree <= 8: 12 points suffice.
check("(1+s_T)^2/s_T * [second-step bound at d = 7T/8] = Q_T(l_T)", all(stepQ(T, h) == Qh(T * T, h) for T in Ts for h in hs))
q0 = (1 + X)**2 * (192 - 229 * X) * Q(1, 768)
q1 = (1 + X) * (96 - 901 * X + 539 * X * X) * Q(1, 384)
q2 = (2304 - 7141 * X + 3382 * X * X + 539 * X**3) * Q(1, 768)
check("Q_T = q_0 + q_1 l + q_2 l^2 with the stated q_0, q_1, q_2 (degree <= 3 in s_T, 2 in l)",
      all(Qh(s_, h) == q0(s_) + q1(s_) * h + q2(s_) * h * h for s_ in Ts[:6] for h in hs))
check("q_0 > 0 on [0, s_0]: 229 s_0 < 81.1 < 192", 229 * s0 < Q("81.1") < 192, "229 s_0 = %.6f" % float(229 * s0))
V = 768 * q2
check("V_T = 768 q_2 has V_T' = -7141 + 6764 s + 1617 s^2", V.d() == P([-7141, 6764, 1617]))
check("V_T' < 0 on [0, s_0]: V_T'' = 6764 + 3234 s > 0 there and V_T'(s_0) < -4543.7 < 0",
      V.d().d() == P([6764, 3234]) and V.d()(s0) < Q("-4543.7"), "V_T'(s_0) = %.4f" % float(V.d()(s0)))
check("V_T(s_0) > 223.7", V(s0) > Q("223.7"), "%.7f" % float(V(s0)))
u1 = 901 * X - 96 - 539 * X * X
check("q_1 = -(1 + s_T) u_T/384 with u_T = 901 s_T - 96 - 539 s_T^2", q1 == -(1 + X) * u1 * Q(1, 384))
check("q_1^2 - 4 q_0 q_2 = (1+s_T)^2 (u_T^2 - (192 - 229 s_T) V_T)/384^2",
      q1 * q1 - 4 * q0 * q2 == (1 + X)**2 * (u1 * u1 - (192 - 229 * X) * V) * Q(1, 384**2))
check("u_T increases on [0, s_0]: u_T' = 901 - 1078 s >= 519.3 > 0 at s_0", u1.d() == P([901, -1078]) and u1.d()(s0) >= Q("519.3"))
check("u_T(s_0)^2 < 24156", u1(s0)**2 < 24156, "u_T(s_0) = %.7f, squared %.4f" % (float(u1(s0)), float(u1(s0)**2)))
v = (192 - 229 * s0) * V(s0)
check("(192 - 229 s_T) V_T >= (192 - 229 s_0) V_T(s_0) > 24814 > 24156", v > 24814 > 24156, "%.4f" % float(v))

section("Proposition C.2 [prop:slicebounds]: the slices for n >= 16")
cmin, Smax, smax = Q("0.98078"), Q("0.03807"), Q("0.19510")
ymin, ymax = sqrt(1 - Q("0.286")**2), SQ15 / 4
Lmin, Lmax = Q("5.503"), Q("6.21")
check("3/32 <= Z = t eta_0/4 < 0.11725 (3/8 <= t eta_0 < 0.469)", Q(3, 8) / 4 == Q(3, 32) and Q("0.469") / 4 == Q("0.11725"))
v = (1 + cmin) / 2 - (1 - cmin) * Smax / (2 * Q(3, 32))
check("((1+c) delta - S)/Z = (1+c)/2 - (1-c)S/(2Z) >= 0.9864 (smallest at c = 0.98078, S = 0.03807, Z = 3/32)",
      v >= Q("0.9864"), "%.7f" % float(v))
v = 1 - Q("0.11725") / 4 - Smax / 2 - Smax**2 / (4 * Q("0.11725"))
check("rho_0^2 = 1 - Z/4 - S/2 - S^2/(4Z) > 0.9485 (decreasing in Z > S and in S; Z = 0.11725, S = 0.03807)",
      Q(3, 32) > Smax and v > Q("0.9485"), "%.7f" % float(v))
check("rho_0 > 0.9739 (0.9739^2 < 0.9485)", Q("0.9739")**2 < Q("0.9485"))
check("E_0 = eta_0(1 + 4S/Lambda) < 1.0277 eta_0", 1 + 4 * Smax / Lmin < Q("1.0277"), "%.7f" % float(1 + 4 * Smax / Lmin))
check("rho_N >= 2 * 0.9739/(t sqrt Lambda) = 1.9478/(t sqrt Lambda)", 2 * Q("0.9739") == Q("1.9478"))
check("rho_N <= 2/(0.9864 t sqrt Lambda) < 2.0276/(t sqrt Lambda)", 2 / Q("0.9864") < Q("2.0276"), "%.7f" % float(2 / Q("0.9864")))
check("rho_E = 4cy/E_0 > (4 * 0.98078/1.0277) y/(t Lambda) > 3.8173 y/(t Lambda)", 4 * cmin / Q("1.0277") > Q("3.8173"),
      "%.7f" % float(4 * cmin / Q("1.0277")))
v = Q("2.0276") / sqrt(Q(3, 8))
check("rho_N <= 2.0276/sqrt(t eta_0) <= 2.0276/sqrt(3/8) < 3.312", v.hi < Q("3.312"), show(v))
v = 4 * ymax / Q("1.4668")
check("rho_E <= 4 y_max/eta_0 <= 4 y_max/1.4668 < 2.641", v.hi < Q("2.641"), show(v))
check("s rho_N < 0.19510 * 3.312 < 0.647 < 1 and s rho_E < 0.19510 * 2.641 < 0.516 < 1",
      smax * Q("3.312") < Q("0.647") and smax * Q("2.641") < Q("0.516"))
# the product rho_N rho_E
v = Q("1.9478") * Q("3.8173") * ymin / (sqrt(Q("0.469")) * Q("1.765"))
check("rho_N rho_E >= 1.9478 * 3.8173 y/(sqrt(t eta_0) eta_0) >= 1.9478 * 3.8173 y_min/(sqrt(0.469) * 1.765) > 5.894",
      v.lo > Q("5.894"), show(v))
check("t^2 Lambda^(3/2) = sqrt(t eta_0) eta_0 for eta_0 = t Lambda (identity; Lambda = l^2)",
      all(tt * tt * ll**3 == (tt * ll) * (tt * ll * ll) for tt in As + Es for ll in Bs + Es))
check("2.0276 * 4 = 8.1104", Q("2.0276") * 4 == Q("8.1104"))
teq = 2 / Q("7.503")
check("phi(t)^2 = (1 - t^2)/(t (2-2t)^3) = (1+t)/(8t(1-t)^2) on [1/4, 2/7.503] (identity), decreasing there: "
      "((1+t)/(t(1-t)^2))' has the sign of 2t^2 + 3t - 1 < 0 for t < 2/7.503",
      all((1 - tt * tt) / (tt * (2 - 2 * tt)**3) == (1 + tt) / (8 * tt * (1 - tt)**2) for tt in [Q(1, 4), Q(1, 5), Q(2, 7), Q(1, 3), Q(2), Q(-1)])
      and 2 * teq * teq + 3 * teq - 1 < 0)
v = ymax / (Q(1, 2) * sqrt(Q(3, 2))**3)
check("phi(1/4) = (sqrt15/4)/((1/2)(3/2)^(3/2)) < 1.0542 and 8.1104 * 1.0542 < 8.550: rho_N rho_E < 8.550",
      v.hi < Q("1.0542") and Q("8.1104") * Q("1.0542") < Q("8.550"), show(v))
check("S rho_N rho_E < 0.03807 * 8.550 < 0.3255 < 1", Smax * Q("8.550") < Q("0.3255"))
check("monotonicity in Lambda: 8 y_min > 1.9478 sqrt(6.21) and 2 * 3.8173 y_min > 2.0276 sqrt(6.21)",
      (8 * ymin).lo > (Q("1.9478") * sqrt(Lmax)).hi and (2 * Q("3.8173") * ymin).lo > (Q("2.0276") * sqrt(Lmax)).hi)
A1c, B1c = Q("1.9478") / sqrt(Lmin), 4 / Lmin
A2c, B2c = Q("2.0276") / sqrt(Lmax), Q("3.8173") / Lmax
check("A_1 = 1.9478/sqrt(5.503) > 0.8303 > 0.7586 > B_1/y_min, B_1 = 4/5.503",
      A1c.lo > Q("0.8303") > Q("0.7586") > (B1c / ymin).hi, "A_1 %s, B_1/y_min %s" % (A1c, B1c / ymin))
check("A_2 = 2.0276/sqrt(6.21) > 0.8136 > 0.6416 > B_2/y_min, B_2 = 3.8173/6.21",
      A2c.lo > Q("0.8136") > Q("0.6416") > (B2c / ymin).hi, "A_2 %s, B_2/y_min %s" % (A2c, B2c / ymin))
v = (A1c - B1c * ymin) / Q("0.286")
check("g_1(0.286) = (A_1 - B_1 sqrt(1 - 0.286^2))/0.286 > 0.4678", v.lo > Q("0.4678"), show(v))
v = (A2c - B2c * ymax) / Q(1, 4)
check("g_2(1/4) = (A_2 - B_2 sqrt(15)/4)/(1/4) < 0.8739", v.hi < Q("0.8739"), show(v))
v = Q("0.8739") * smax / (1 - Q("0.3255"))
check("tanh beta_0 < 0.8739 * 0.19510/(1 - 0.3255) < 0.2528", v < Q("0.2528"), "%.7f" % float(v))
v = (2 * ymax + 1) / (cmin * Q("1.4668"))
check("d_w <= s(2 y_max + 1)/(0.98078 * 1.4668) < 2.0413 s, and 2.0413 * 0.19510 < 0.3983 < 7/8",
      v.hi < Q("2.0413") and Q("2.0413") * smax < Q("0.3983") < Q(7, 8), show(v))
check("eps_w <= s(1 + 2/5.503)/0.98078 < 1.3902 s", (1 + 2 / Lmin) / cmin < Q("1.3902"),
      "%.7f" % float((1 + 2 / Lmin) / cmin))
v = (Q("0.2528") + Q("0.3983")) / (1 + Q("0.2528") * Q("0.3983"))
check("T_w <= (0.2528 + 0.3983)/(1 + 0.2528 * 0.3983) < 0.592 < 0.595", v < Q("0.592") < Q("0.595"), "%.7f" % float(v))
ds = [Q(1, 10), Q(1, 5), Q(1, 3), Q(1, 2), Q(2, 3)]
check("artanh(8d/7) - artanh d = artanh u with u = d/(7 - 8d^2) (Lemma 4.2.1(c))",
      all((Q(8, 7) * d - d) / (1 - Q(8, 7) * d * d) == d / (7 - 8 * d * d) for d in ds))
check("8 * 0.3983/7 < 1", 8 * Q("0.3983") / 7 < 1)


def kappa(d):      # coefficient in artanh u <= kappa(d) d, u = d/(7 - 8d^2); increasing in d on [0, 7/8)
    u = d / (7 - 8 * d * d)
    return (1 + u * u / (3 * (1 - u * u))) / (7 - 8 * d * d)


dbar, ebar, Pmin, Pmax = Q("2.0413"), Q("1.3902"), Q("5.894"), Q("8.550")
check("the first fraction (1 - s^2 P_min)/(7 - 8 dbar^2 s^2) decreases in s, since 8 dbar^2 < 33.34 < 41.25 < 7 P_min",
      8 * dbar**2 < Q("33.34") < Q("41.25") < 7 * Pmin, "8 dbar^2 = %.5f, 7 P_min = %.5f" % (float(8 * dbar**2), float(7 * Pmin)))
check("the second fraction x(1 - P_min x)/(1 - dbar^2 x)^2 increases in x on [0, S_max]: 1 + (dbar^2 - 2 P_min) x >= 0.709 > 0",
      1 + (dbar**2 - 2 * Pmin) * Smax >= Q("0.709"), "%.7f" % float(1 + (dbar**2 - 2 * Pmin) * Smax))
check("(x(1-Px)/(1-Dx)^2)' = (1 + (D - 2P)x)/(1 - Dx)^3 (identity in x, P, D)",
      all(((1 - 2 * P_ * x_) * (1 - D_ * x_)**2 + 2 * D_ * (1 - D_ * x_) * x_ * (1 - P_ * x_)) == (1 + (D_ - 2 * P_) * x_) * (1 - D_ * x_)
          for x_ in [Q(1, 3), Q(1, 7), Q(2), Q(5), Q(-1)] for P_ in [Q(2), Q(5), Q(1, 2), Q(7)] for D_ in [Q(1), Q(3), Q(1, 5), Q(4)]))
u_d = Q("0.3983") / (7 - 8 * Q("0.3983")**2)
v = (1 + u_d * u_d / (3 * (1 - u_d * u_d))) * dbar / 7
check("first term <= (1 + u^2/(3(1 - u^2))) dbar/7 at d = 0.3983: < 0.2921", v < Q("0.2921"), "%.7f" % float(v))
v = dbar * ebar**2 * Smax * (1 - Smax * Pmin) / (1 - dbar**2 * Smax)**2
check("second term <= dbar ebar^2 S_max (1 - S_max P_min)/(1 - dbar^2 S_max)^2 < 0.1647", v < Q("0.1647"), "%.7f" % float(v))
check("0.2921 + 0.1647 = 0.4568 < 0.4678 <= g_1,min", Q("0.2921") + Q("0.1647") == Q("0.4568") < Q("0.4678"))

# ============================================================== Appendix D ===
section("Lemma D.1 [lem:dualconst](d): the formula for G(Lambda, varsigma)")
check("(Lambda + 4S)^2 - 16 c^2 y^2 varsigma = Lambda^2 + 8 S Lambda + 16 S - 16 c^2 varsigma "
      "when y^2 varsigma = varsigma - S and c^2 = 1 - S (identity in Lambda, S, varsigma)",
      all((ll + 4 * S_)**2 - 16 * (1 - S_) * (vg - S_) == ll * ll + 8 * S_ * ll + 16 * S_ - 16 * (1 - S_) * vg
          for ll in [Q(4), Q(5), Q(11, 2), Q(7)] for S_ in [Q(1, 10), Q(1, 30), Q(1, 7), Q(2, 5)] for vg in [Q(1, 2), Q(2, 3), Q(1, 5)]))
check("y^2 varsigma_t = (1 - t^2) S/t^2 = varsigma_t - S (identity)",
      all((1 - tt * tt) * S_ / (tt * tt) == S_ / (tt * tt) - S_ for tt in [Q(1, 4), Q(2, 7), Q(1, 3), Q(3, 10)] for S_ in [Q(1, 10), Q(1, 30)]))

section("Lemma D.2 [lem:box]: the general bounds in its proof (n >= 10)")
check("S <= sin^2(pi/10) < 0.1", S10.hi < Q("0.1"))
check("2 sin(2 pi/n) <= 2 sin(pi/5) < 1.18", (2 * s5).hi < Q("1.18"), show(2 * s5))
check("(4/3) * 0.1 + 1.18 < 13/5", Q(4, 3) * Q("0.1") + Q("1.18") < Q(13, 5))
check("m = 4c^2 - 1 >= 4 cos^2(pi/10) - 1 > 13/5", (4 * c10 * c10 - 1).lo > Q(13, 5))
check("(8/3) S < c", (Q(8, 3) * S10).hi < c10.lo)
check("tan(pi/10) < 1/2, i.e. 2 sin(pi/10) < cos(pi/10)", (2 * s10).hi < c10.lo)
check("Y_b <= 7/3 - 6/7 < 3/2 and (3/2)^2 < 32/9 <= 4 y_b^2", Q(7, 3) - Q(6, 7) < Q(3, 2) and Q(9, 4) < Q(32, 9))


def Gden(ll, vg, S_):
    return ll * ll + 8 * S_ * ll + 16 * S_ - 16 * (1 - S_) * vg


def Gnum_dL(ll, vg, S_):   # N(Lambda, varsigma): the numerator of dG/dLambda divided by 4
    return ll * ll * (2 * S_ + vg) + 8 * (ll - 2 * vg) * (S_ - (1 - S_) * vg)


LLs, VGs, SSs = [Q(4), Q(5), Q(11, 2), Q(7), Q(9)], [Q(1, 2), Q(2, 3), Q(1, 5), Q(3, 4)], [Q(1, 10), Q(1, 30), Q(1, 7), Q(2, 5)]
check("dG/dvarsigma = -4 Lambda (Lambda(Lambda - 4) + 12 S Lambda + 16 S)/den^2 (identity; difference quotient form)",
      all((-4 * ll * Gden(ll, vg, S_) + 16 * (1 - S_) * ll * (ll - 4 * vg)) == -4 * ll * (ll * (ll - 4) + 12 * S_ * ll + 16 * S_)
          for ll in LLs for vg in VGs for S_ in SSs))
check("dG/dLambda = 4 [Lambda^2 (2S + varsigma) + 8 (Lambda - 2 varsigma)(S - c^2 varsigma)]/den^2 (identity)",
      all((2 * ll - 4 * vg) * Gden(ll, vg, S_) - ll * (ll - 4 * vg) * (2 * ll + 8 * S_) == 4 * Gnum_dL(ll, vg, S_)
          for ll in LLs for vg in VGs for S_ in SSs))
check("dN/dLambda = 2 [varsigma (Lambda - 4c^2) + 2S(Lambda + 2)] (identity), positive for Lambda >= 4",
      all(2 * ll * (2 * S_ + vg) + 8 * (S_ - (1 - S_) * vg) == 2 * (vg * (ll - 4 * (1 - S_)) + 2 * S_ * (ll + 2))
          for ll in LLs for vg in VGs for S_ in SSs))

section("Proposition 4.7.2 [prop:middlebounds]: the interval of t (Table 6 [tab:tranges])")
TAB6 = {10: ("0.311", "0.316", "1.9547", "0.0252"), 11: ("0.295", "0.303", "1.9834", "0.0193"),
        12: ("0.284", "0.296", "1.9800", "0.0254"), 13: ("0.277", "0.291", "1.9835", "0.0234"),
        14: ("0.272", "0.287", "1.9858", "0.0157"), 15: ("0.268", "0.285", "1.9841", "0.0210")}
check("s <= sin(pi/10) < 0.31 < 0.311 for n = 10, s < 0.29 < 0.295 for n = 11, s < 0.26 < t- for 12 <= n <= 15",
      s10.hi < Q("0.31") < Q("0.311") and s11.hi < Q("0.29") < Q("0.295")
      and s12.hi < Q("0.26") < min(Q(TAB6[n][0]) for n in range(12, 16)))
for n, row in TAB6.items():
    tm, tp, e1, u1 = map(Q, row)
    s, c, S = SC[n]
    v1 = eta_plus(tm, S); v2 = ups(tp, S) - Q(8, 3) * c
    check("n=%d: s < t- < t+ <= 1/3; eta(t-) <= %s < 2; Ups(t+) - 8c/3 >= %s > 0" % (n, row[2], row[3]),
          s.hi < tm < tp <= Q(1, 3) and v1.hi <= e1 < 2 and v2.lo >= u1 > 0, "%s %s" % (v1, v2))
T_RANGE = {n: (Q(TAB6[n][0]), Q(TAB6[n][1])) for n in TAB6}


def n_plus(chi, S, c):
    return (1 + chi) / 2 + sqrt(chi - S * (1 + chi) * (1 + chi) / 4) / c


def n_minus(chi, S, c):
    return (1 - chi) * (1 - chi) / (4 * c * c * n_plus(chi, S, c))


def box(n, ta, tb, La, Lb):
    """The quantities of Lemma D.2 [lem:box] and eq. [eq:box] for one row of Table 7."""
    ta, tb, La, Lb = I(ta), I(tb), I(La), I(Lb)
    s, c, S = SC[n]
    ya, yb = sqrt(1 - ta * ta), sqrt(1 - tb * tb)
    la, lb = ta * La, tb * Lb
    chia, chib = 4 * S / (ta * ta * La), 4 * S / (tb * tb * Lb)
    vsb = S / (tb * tb)
    etaa_lo = max(F(2), (ta * (La + 2)).lo)          # lower end of eta_a = max{2, t_a(Lambda_a + 2)}
    etab = tb * (Lb + 2)
    Yb = etab - 2 / etab
    Eap = la + 4 * S * ta + 4 * s * c * yb
    Eam = la + 4 * S * ta - 4 * s * c * ya
    E2a = (la + 4 * S * ta) * (la + 4 * S * ta) - 16 * S * c * c * ya * ya
    beta = (2 * s / I(etaa_lo)) * sqrt(n_plus(chia, S, c) / (Eap * Eap) + n_minus(chib, S, c) / (Eam * Eam))
    m0 = 2 * S * ya * Yb * (1 - chib) / (c * E2a)
    mp = 4 * s * ya * n_plus(chia, S, c) * (c * la + 2 * s * yb) / (Eap * Eap)
    Ebm = lb + 4 * S * tb - 4 * s * c * yb
    mm = 4 * s * yb * n_minus(chia, S, c) * (c * lb - 2 * s * yb) / (Ebm * Ebm)
    NLa = La * La * (2 * S + vsb) + 8 * (La - 2 * vsb) * (S - c * c * vsb)        # N(Lambda_a, varsigma_b)
    c1 = (2 * c * Lb * (Lb - 4 * vsb) / (Lb * Lb + 8 * S * Lb + 16 * S - 16 * c * c * vsb)
          * sqrt(1 - vsb * (4 * yb * yb - Yb * Yb) / (c * c * Lb * Lb)))
    return dict(s=s, c=c, S=S, ya=ya, yb=yb, la=la, lb=lb, chia=chia, chib=chib, vsb=vsb, etab=etab,
                Eam=Eam, beta=beta, m0=m0, mp=mp, mm=mm, c1=c1, fourYb2=4 * yb * yb - Yb * Yb,
                tb2Lb=tb * tb * Lb, NLa=NLa)


section("Proposition 4.7.2 [prop:middlebounds]: Table 7 [tab:dual] and Lemma D.2 [lem:box]")
# n, t_a, t_b, Lambda_a (lower), Lambda_b (upper), beta^, m0^, m+^ (upper), m-^ (lower), K0^ (lower),
# K1^ (upper), K*^ (lower); then the difference K*^ - K1^ listed in the proof
TAB7 = [
    (10, "0.311", "0.314", "4.2850", "4.4566", "0.1732", "0.0303", "0.6347", "0.0047", "0.6532", "0.4260", "0.9471", "0.5211"),
    (10, "0.314", "0.316", "4.4565", "4.5434", "0.1648", "0.0313", "0.6052", "0.0118", "0.6662", "0.4928", "1.0703", "0.5775"),
    (11, "0.295", "0.299", "4.7233", "4.8310", "0.1623", "0.0390", "0.5614", "0.0282", "0.6627", "0.7694", "1.1494", "0.3800"),
    (11, "0.299", "0.303", "4.8309", "4.9281", "0.1553", "0.0414", "0.5399", "0.0340", "0.6721", "0.8316", "1.2038", "0.3722"),
    (12, "0.284", "0.290", "4.9715", "5.0904", "0.1553", "0.0417", "0.5095", "0.0462", "0.6718", "1.0069", "1.2502", "0.2433"),
    (12, "0.290", "0.296", "5.0903", "5.2003", "0.1461", "0.0436", "0.4844", "0.0521", "0.6855", "1.0664", "1.3072", "0.2408"),
    (13, "0.277", "0.284", "5.1605", "5.2755", "0.1470", "0.0402", "0.4627", "0.0615", "0.6874", "1.1782", "1.3394", "0.1612"),
    (13, "0.284", "0.291", "5.2754", "5.3841", "0.1369", "0.0416", "0.4381", "0.0661", "0.7033", "1.2288", "1.3921", "0.1633"),
    (14, "0.272", "0.280", "5.3004", "5.4162", "0.1392", "0.0378", "0.4230", "0.0725", "0.7031", "1.3086", "1.4099", "0.1013"),
    (14, "0.280", "0.287", "5.4161", "5.5136", "0.1279", "0.0381", "0.3984", "0.0772", "0.7224", "1.3479", "1.4634", "0.1155"),
    (15, "0.268", "0.276", "5.4032", "5.5095", "0.1317", "0.0343", "0.3897", "0.0813", "0.7196", "1.4040", "1.4692", "0.0652"),
    (15, "0.276", "0.285", "5.5094", "5.6253", "0.1220", "0.0358", "0.3678", "0.0822", "0.7350", "1.4449", "1.5099", "0.0650"),
]
MARGIN = {10: "0.5211", 11: "0.3722", 12: "0.2408", 13: "0.1612", 14: "0.1013", 15: "0.0650"}   # Proposition 4.7.2
BOXES = []
for row in TAB7:
    n = row[0]
    ta, tb, La, Lb, bt, m0t, mpt, mmt, c0t, c1t, rt, diff = map(Q, row[1:])
    s, c, S = SC[n]
    v = box(n, ta, tb, La, Lb)
    BOXES.append(v)
    hyps = [ta > s.hi, Q(1, 4) <= ta < tb <= Q(1, 3), 4 < La < Lb,
            La <= L0(ta, S).lo, Lb >= L0(tb, S).hi,
            v["chia"].hi < 1, v["etab"].hi <= Q("2.1733") < Q(7, 3), v["Eam"].lo > 0,
            v["fourYb2"].lo > 0, v["tb2Lb"].hi < 1, v["NLa"].lo > 0]
    vals = [v["beta"].hi <= bt, v["m0"].hi <= m0t, v["mp"].hi <= mpt, v["mm"].lo >= mmt, v["c1"].hi <= c1t]
    r_low = (sqrt(I(c0t - mpt)) + sqrt(I(c0t + mmt))).lo if c0t > mpt else None
    derived = [bt < 1, c0t <= (1 - bt) ** 2 - m0t, mpt < c0t, r_low is not None and rt <= r_low,
               c1t < rt, rt - c1t == diff, diff >= Q(MARGIN[n])]
    ok = all(hyps) and all(vals) and all(derived)
    check("n=%d [%s,%s]" % (n, row[1], row[2]), ok,
          "beta<=%.5f m0<=%.5f m+<=%.5f m->=%.5f K1<=%.5f N(La)>=%.3f | K*^-K1^=%s >= %s" % (
              float(v["beta"].hi), float(v["m0"].hi), float(v["mp"].hi), float(v["mm"].lo), float(v["c1"].hi),
              float(v["NLa"].lo), row[12], MARGIN[n]) + ("" if ok else "  hyps=%s vals=%s derived=%s" % (hyps, vals, derived)))
etab_hi = [b["etab"].hi for b in BOXES]
check("the largest eta_b = t_b(Lambda_b + 2) occurs in the last row and is <= 2.1733 < 7/3",
      etab_hi.index(max(etab_hi)) == len(TAB7) - 1 and max(etab_hi) <= Q("2.1733"), "%.7f" % float(max(etab_hi)))
chia_hi, eam_lo = [b["chia"].hi for b in BOXES], [b["Eam"].lo for b in BOXES]
check("chi_a < 1 and E_a^- > 0 are closest to failing in the first row, where chi_a <= 0.9217 and E_a^- >= 0.3341",
      chia_hi.index(max(chia_hi)) == 0 and eam_lo.index(min(eam_lo)) == 0
      and chia_hi[0] <= Q("0.9217") and eam_lo[0] >= Q("0.3341"),
      "chi_a <= %.5f, E_a^- >= %.5f" % (float(chia_hi[0]), float(eam_lo[0])))
nla_lo = [b["NLa"].lo for b in BOXES]
check("N(Lambda_a, varsigma_b) > 0 in every row; the smallest value, in the first row for n = 15, exceeds 2.02",
      min(nla_lo) > Q("2.02") and nla_lo.index(min(nla_lo)) == len(TAB7) - 2, "%.4f" % float(min(nla_lo)))
for n in range(10, 16):
    pieces = sorted((Q(r[1]), Q(r[2])) for r in TAB7 if r[0] == n)
    cov = (len(pieces) == 2 and pieces[0][0] == T_RANGE[n][0] and pieces[0][1] == pieces[1][0]
           and pieces[1][1] == T_RANGE[n][1])
    check("n=%d: the two rows [%s, %s] and [%s, %s] cover [t-, t+] = [%s, %s]" % (
        n, pieces[0][0], pieces[0][1], pieces[1][0], pieces[1][1], T_RANGE[n][0], T_RANGE[n][1]), cov)

# ======================================================= Section 4, margins ===
section("Section 4, 'Bounds and arithmetic': the margins quoted there")
etas = {n: Q(r[2]) for n, r in TAB6.items()}
upss = {n: Q(r[3]) for n, r in TAB6.items()}
check("every eta(t-) bound in Table 6 is at most 1.986 < 2 (the largest, 1.9858, for n = 14)",
      max(etas.values()) == Q("1.9858") and max(etas, key=etas.get) == 14)
check("every Upsilon(t+) - 8c/3 bound in Table 6 is at least 0.0157 (for n = 14)",
      min(upss.values()) == Q("0.0157") and min(upss, key=upss.get) == 14)
gaps = [Q(r[9]) - Q(r[7]) for r in TAB7]
check("the smallest K0^ - m+^ in Table 7 is 0.0185, in the first row for n = 10",
      min(gaps) == Q("0.0185") and gaps.index(min(gaps)) == 0)
diffs = [Q(r[11]) - Q(r[10]) for r in TAB7]
k = diffs.index(min(diffs))
check("the smallest K*^ - K1^ in Table 7 is 0.0650, in the second row for n = 15 (K1^ <= 1.4449 < 1.5099 <= K*^)",
      TAB7[k][0] == 15 and TAB7[k][1] == "0.276" and TAB7[k][10] == "1.4449" and TAB7[k][11] == "1.5099"
      and min(diffs) == Q("0.0650"))

print("\n%d checks, all passed." % COUNT[0] if not FAIL else "\nFAILED: %d of %d checks" % (len(FAIL), COUNT[0]))
sys.exit(1 if FAIL else 0)
