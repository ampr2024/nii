"""Symbolic verification of the polynomial identities, and of the numerical
comparisons, in Sections 2.2, 2.3, 3.2 and 4 of the paper, and in Section 2.2
and Appendix A of the supplement.

Paper: K. Gongopadhyay and A. Pratoussevitch, Schwartz's conjecture for
(n, infinity, infinity) complex hyperbolic triangle groups.  Numbers such as
"Lemma 2.2.5" refer to the current version of the paper; the LaTeX label is
given in brackets, e.g. [lem:discWB].

What is checked:
  Proposition 2.2.1 [prop:Jfk]     (5) [eq:mirror] and tr W_A
  Lemma 2.2.4 [lem:traces]         the expansion of the trace of a product of
                                 three lifts, and tr W_B
  Lemma 2.2.5 [lem:discWB]         Goldman's discriminant of tr W_B is
                                 256 G_c(cos theta); G_c(c) and G_c(+-1)
  Lemma 2.2.6 [lem:numbers]        the comparisons in its proof
  Proposition 2.2.7 [prop:WB]      the expansion of G_c(c - y) and the bounds
                                 for its coefficients
  Lemma 2.2.9 [lem:6164]           G_c(61/(64c)) = -(1 - c^2) U(c^2)/512 and the
                                 values of U and U'
  Proposition 2.2.10 [prop:limit]  G_1(x) = (1 - x)^2 (61 - 64x); the value
                                 125/3; the arithmetic of the remark on
                                 Liao and Parker's theorem after it
  Theorem 2.2.12 [thm:endpoint]    the trace computations in its proof
  Lemma 2.3.4 [lem:bound]          (11)-(14) [eq:Halpha, eq:suffu, eq:twoterms,
                                 eq:aminusE]
  Corollary 2.3.5 [prop:bound]     the inequalities in its proof
  Proposition 2.3.6 [prop:second]  the identities and comparisons in its proof
  Lemma 2.3.7 [lem:cone]           kappa_D > 1
  Supplement, Lemma 2.1 [lem:C0] and
  Proposition 2.2 [prop:endpoint]   the comparisons at theta = pi/n
  Proposition 3.2.2 [prop:W1meaning]  the parallelogram identity (21)
  Lemma 3.2.3 [lem:qq]             det(zeta + R) and the formula for
                                 <e+perp, e-perp>
  Lemma 3.2.4 [lem:Tpsi]           (a) the trace relation Theta = 0; (b) the
                                 identity for cosh^2(l) |Pi_0|^2 - |Pi_1|^2,
                                 with the expansions of |Pi_0|^2 and |Pi_1|^2
                                 displayed in its proof
  Lemma 3.2.5 [lem:spectral]       Theta_2, the discriminant, (22) and (23)
                                 [eq:eta, eq:delta]
  Theorem 3.2.1 [thm:W1]           Psi + 2t(1+t^2) Theta = Psi_1 (eta - eta_mid)
                                 - 16 t Psi_2, with the intermediate forms
                                 displayed in its proof, and the signs of the
                                 coefficients of Psi_1 and Psi_2
  Lemma 4.1.1 [lem:Npm]            N_+-^2, N_+ N_- and the two forms of kappa_D
  Lemma 4.1.2 [lem:formsclosed]    the eigenvectors e_+- in rotation coordinates,
                                 (28) [eq:eab]: <v, e_+> = -A + i kappa_L B and
                                 Phi = 4 kappa_L Im(A conj(B))
  Lemma 4.1.3 [lem:ids]            (a) reduced to y(eta + 2t) = 8c sin(theta), the
                                 imaginary part of the trace relation (Lemma
                                 3.2.5), whose square is checked modulo
                                 Theta = 0; (b) and (c)
  Lemma 4.1.4 [lem:xicoords]       xi_1 and xi_2
  Section 4 [eq:range]             theta_B < arccos(7/(8c))
  Lemma 4.2.1 [lem:trace]          the trace relation (29) and (a)-(c)
  Lemma 4.2.2 [lem:constants]      the closed forms
  Lemma 4.3.1 [lem:slices]         (b) the Apollonius disc D_g; (c) <M_w, M_w>;
                                 (31) [eq:wmeaning]
  Section 4.3.1 [ssec:normslice]   a_+- = (k +- 2y) b_+-, (32), (35)-(37)
  Lemma 4.4.1 [lem:key]            (38) and the comparisons at the ends
  Proposition 4.4.2 [prop:nustar]  the identities and comparisons in its proof
  Theorem 4.4.3 [thm:cone]         the two identities in its proof
  Lemma 4.5.1 [lem:circle]         the completion of the square
  Lemma 4.5.3 [lem:reduce]         the identities and constants in its proof
  Lemma 4.5.4 [lem:abounds]        a_1, a_2, their monotonicity, all comparisons
  Proposition 4.5.5 [prop:twovar]  all comparisons in the three cases
  Supplement, Proposition A.1 [prop:third] and Lemma A.2 [lem:cubicP]
                                 the identities and comparisons in their proofs

How it is checked.  Every identity is decided exactly by sympy: the
difference of the two sides is written as a single fraction, and its
numerator is expanded and must be 0.  The coefficients are rational numbers
and square roots of positive integers.  Relations between the variables,
such as c^2 = 1 - S, y^2 = 1 - t^2 or the trace relation Theta = 0, are used
by substitution or by polynomial remainder, exactly where the text uses them,
as stated at each check.  Every numerical comparison is reduced, as in the paper, to
a comparison of integers or rational numbers, which is decided exactly.  No
floating-point number decides anything.

Not checked: the analytic (non-algebraic) steps of the proofs, such as
continuity, convexity and monotonicity arguments.

Usage:  python3 identities.py      (prints each check; exit code 1 on failure)
Requires sympy (tested with sympy 1.14 and Python 3.13).
"""
import sys

import sympy as sp
from sympy import Rational as R, sqrt, expand, symbols, sin, cos, pi, I, exp

FAIL = []
COUNT = [0]


def check(name, cond):
    COUNT[0] += 1
    ok = bool(cond)
    print(("  ok   " if ok else "  FAIL ") + name)
    if not ok:
        FAIL.append(name)


def section(title):
    print("\n" + title)


def is_zero(expr):
    """Exact test that a rational expression is identically zero."""
    num, _ = sp.fraction(sp.together(expand(expr)))
    return expand(num) == 0


def identity(name, lhs, rhs):
    check(name, is_zero(lhs - rhs))


def trig_identity(name, lhs, rhs, var):
    """An identity between polynomials in sin(var) and cos(var): substitute
    e^(i var) = W, so that both sides become Laurent polynomials in W."""
    W = sp.Symbol("W", positive=True)
    d = (lhs - rhs).rewrite(exp).subs(var, -I*sp.log(W))
    check(name, is_zero(sp.powsimp(expand(d))))


def coeffs_positive(poly, gens):
    """True if every coefficient of poly in the variables gens is positive."""
    P = sp.Poly(expand(poly), *gens)
    return all(co > 0 for co in P.coeffs())


c, s, x, y, X, C, t, m, eta, S, L, w, z, u, v, eps, th = symbols(
    "c s x y X C t m eta S L w z u v epsilon theta")
p, r, om, dl, ups = symbols("p r omega delta upsilon", positive=True)


def G(cc, xx):
    """The cubic G_c(x) of (1) [eq:cubicG]."""
    return ((cc**8 + 15*cc**6 + 30*cc**4 + 7*cc**2 + 8)
            - 2*cc*(4*cc**6 + 37*cc**4 + 32*cc**2 + 20)*xx
            + cc**2*(4*cc**2 + 5)*(4*cc**2 + 17)*xx**2 - 64*cc**3*xx**3)


# ============================================================ Section 2.2 ===
section("Proposition 2.2.1 [prop:Jfk]")
phi, hr, hi_, al = symbols("phi h_re h_im alpha", real=True)
h_ = hr + I*hi_
NM = cos(phi) + h_*sin(phi)                                     # <N, M> by (3)
trig_identity("|<N,M>|^2 - 1 = -sin^2(phi) + 2 sin(phi) cos(phi) Re h + r^2 sin^2(phi)  (r^2 = |h|^2)",
              expand(NM*sp.conjugate(NM)) - 1, -sin(phi)**2 + 2*sin(phi)*cos(phi)*hr + (hr**2 + hi_**2)*sin(phi)**2, phi)
cosT = symbols("cos_theta", real=True)
identity("with Re h = (cos(theta) - c)/s and r^2 - 1 = 2c(c - cos(theta))/s^2: = 2(c - cos(theta))/s^2 sin(phi)(c sin(phi) - s cos(phi))",
         -sin(phi)**2 + 2*sin(phi)*cos(phi)*(cosT - c)/s + (1 + 2*c*(c - cosT)/s**2)*sin(phi)**2,
         2*(c - cosT)/s**2*sin(phi)*(c*sin(phi) - s*cos(phi)))
trig_identity("c sin(phi) - s cos(phi) = sin(phi - alpha)  (c = cos(alpha), s = sin(alpha))",
              cos(al)*sin(phi) - sin(al)*cos(phi), sin(phi - al), phi)
A_, B_ = symbols("A B", commutative=False)
identity("(-1 + 2A)(-1 + 2B) = 1 - 2A - 2B + 4AB, so tr = 3 - 2 - 2 + 4 tr(AB) for traces tr A = tr B = 1",
         (-1 + 2*A_)*(-1 + 2*B_), 1 - 2*A_ - 2*B_ + 4*A_*B_)
identity("k = 2: 4(1 + 2(c - cos(theta))/s^2 sin(2 alpha) sin(alpha)) - 1 = 3 + 16c^2 - 16c cos(theta)  (sin(2 alpha) = 2sc)",
         4*(1 + 2*(c - cosT)/s**2*(2*s*c)*s) - 1, 3 + 16*c**2 - 16*c*cosT)

section("Lemma 2.2.4 [lem:traces]")
P0_, P1_, P2_ = symbols("P_0 P_1 P_2", commutative=False)
identity("(-1 + 2P_0)(-1 + 2P_1)(-1 + 2P_2) = -1 + 2(P_0 + P_1 + P_2) - 4(P_0P_1 + P_0P_2 + P_1P_2) + 8P_0P_1P_2",
         (-1 + 2*P0_)*(-1 + 2*P1_)*(-1 + 2*P2_),
         -1 + 2*(P0_ + P1_ + P2_) - 4*(P0_*P1_ + P0_*P2_ + P1_*P2_) + 8*P0_*P1_*P2_)
identity("tr W_B = -3 + 6 - 4(1 + 1 + c^2) + 8c e^(i theta) = -5 - 4c^2 + 8c e^(i theta)",
         -3 + 6 - 4*(1 + 1 + c**2) + 8*c*exp(I*th), -5 - 4*c**2 + 8*c*exp(I*th))

section("Lemma 2.2.5 [lem:discWB]: Goldman's discriminant of tr W_B")
tau0, tau1 = -5 - 4*c**2, 8*c
re_tau, im_tau = tau0 + tau1*x, tau1*sqrt(1 - x**2)          # x = cos(theta)
abs2 = expand(re_tau**2 + im_tau**2)
re3 = expand(re_tau**3 - 3*re_tau*im_tau**2)
identity("|tau|^2 = tau0^2 + tau1^2 + 2 tau0 tau1 x", abs2,
         tau0**2 + tau1**2 + 2*tau0*tau1*x)
identity("Re tau^3 = tau0^3 + 3 tau0^2 tau1 x + 3 tau0 tau1^2 (2x^2-1) + tau1^3 (4x^3-3x)",
         re3, tau0**3 + 3*tau0**2*tau1*x + 3*tau0*tau1**2*(2*x**2 - 1) + tau1**3*(4*x**3 - 3*x))
identity("Disc(tau) = |tau|^4 - 8 Re tau^3 + 18 |tau|^2 - 27 = 256 G_c(x)",
         abs2**2 - 8*re3 + 18*abs2 - 27, 256*G(c, x))
identity("G_c(c) = (c^2-1)^3 (9c^2-8)", G(c, c), (c**2 - 1)**3*(9*c**2 - 8))
identity("(c^2-1)^3 (9c^2-8) = s^6 (9s^2-1)  (c^2 = 1 - s^2)",
         ((c**2 - 1)**3*(9*c**2 - 8)).subs(c, sqrt(1 - s**2)), s**6*(9*s**2 - 1))
identity("G_c(1) = (1-c)^2 (c^2-2c+2)^3", G(c, 1), (1 - c)**2*(c**2 - 2*c + 2)**3)
identity("G_c(-1) = (1+c)^2 (c^2+2c+2)^3", G(c, -1), (1 + c)**2*(c**2 + 2*c + 2)**3)

section("Lemma 2.2.6 [lem:numbers]")
identity("sin 3u = 3 sin u - 4 sin^3 u, so phi_3(sin(pi/9)) = sin(pi/3)",
         sp.expand_trig(sin(3*th)), 3*sin(th) - 4*sin(th)**3)
identity("phi_3'(u) = 3 - 12u^2 = 3(1 - 2u)(1 + 2u) >= 0 on [0, 1/2]",
         sp.diff(3*u - 4*u**3, u), 3*(1 - 2*u)*(1 + 2*u))
check("phi_3(1/3) = 23/27", 3*R(1, 3) - 4*R(1, 3)**3 == R(23, 27))
check("(27 sqrt3)^2 = 2187 > 2116 = 46^2, so 23/27 < sqrt3/2",
      (27*sqrt(3))**2 == 2187 and 46**2 == 2116 and 2187 > 2116)
identity("sin(pi/10) = (sqrt5 - 1)/4", sin(pi/10), (sqrt(5) - 1)/4)
check("(3 sqrt5)^2 = 45 < 49, so 3 sqrt5 < 7 and (sqrt5 - 1)/4 < 1/3",
      (3*sqrt(5))**2 == 45 and 45 < 49)

section("Proposition 2.2.7 [prop:WB]")
s2 = 1 - c**2                                                   # s^2
identity("G_c(c-y) = s^6(9s^2-1) + 2cs^2(12c^4-33c^2+20) y + c^2(16c^4-104c^2+85) y^2 + 64c^3 y^3",
         G(c, c - y),
         s2**3*(9*s2 - 1) + 2*c*s2*(12*c**4 - 33*c**2 + 20)*y
         + c**2*(16*c**4 - 104*c**2 + 85)*y**2 + 64*c**3*y**3)
for quad, vertex, value in [(12*C**2 - 33*C + 20, R(11, 8), R(4, 27)),
                            (16*C**2 - 104*C + 85, R(13, 4), R(421, 81))]:
    check("%s: vertex at C = %s > 8/9, so it decreases on [0, 8/9]; value %s at C = 8/9"
          % (quad, vertex, value),
          sp.solve(sp.diff(quad, C), C) == [vertex] and vertex > R(8, 9)
          and quad.subs(C, R(8, 9)) == value and value > 0)
identity("9s^2 - 1 = 8 - 9c^2, so 9s^2 > 1 iff c^2 < 8/9  (s^2 = 1 - c^2)", 9*(1 - c**2) - 1, 8 - 9*c**2)

section("Lemma 2.2.9 [lem:6164]")
U = 512*X**3 + 4288*X**2 - 9022*X + 4261
identity("G_c(61/(64c)) = -(1-c^2) U(c^2)/512", G(c, R(61, 64)/c), -(1 - c**2)*U.subs(X, c**2)/512)
check("U(61/64) = 333/512", U.subs(X, R(61, 64)) == R(333, 512))
check("U'(x) = 1536x^2 + 8576x - 9022, and U''(x) = 3072x + 8576 > 0 for x > 0",
      is_zero(sp.diff(U, X) - (1536*X**2 + 8576*X - 9022))
      and is_zero(sp.diff(U, X, 2) - (3072*X + 8576)))
check("U'(61/64) = 4379/8 > 0", sp.diff(U, X).subs(X, R(61, 64)) == R(4379, 8))

section("Proposition 2.2.10 [prop:limit] and the remark after it")
identity("G_1(x) = (1-x)^2 (61-64x)", G(1, x), (1 - x)**2*(61 - 64*x))
check("cos theta = 61/64 gives cot^2(theta/2) = (1 + cos theta)/(1 - cos theta) = 125/3",
      (1 + R(61, 64))/(1 - R(61, 64)) == R(125, 3))
trig_identity("w = 1 + 2 cos(2u) = 3 - 4 sin^2 u", 1 + 2*cos(2*th), 3 - 4*sin(th)**2, th)
identity("with x = 3: (w + x) - 50/9 = 4(1/9 - s^2), so w + x >= 50/9 iff 3s <= 1",
         (3 - 4*s**2 + 3) - R(50, 9), 4*(R(1, 9) - s**2))
identity("with x = y = 3: y - (3/2 (w + x) - 16/3) = 6(s^2 - 1/9), so the condition of (b) is 3s >= 1",
         3 - (R(3, 2)*(3 - 4*s**2 + 3) - R(16, 3)), 6*(s**2 - R(1, 9)))

section("Theorem 2.2.12 [thm:endpoint]")
identity("Re tr W_B <= -5 - 4c^2 + 8c = -1 - 4(1-c)^2", -5 - 4*c**2 + 8*c, -1 - 4*(1 - c)**2)
identity("e^(2 pi i/3) = -1/2 + (sqrt3/2) i", sp.expand_complex(exp(2*pi*I/3)), R(-1, 2) + sqrt(3)/2*I)
identity("|3 e^(+-2 pi i/3) - (-5 - 4c^2)|^2 - (8c)^2 = 16c^4 - 36c^2 + 19",
         (R(-3, 2) + 5 + 4*c**2)**2 + (3*sqrt(3)/2)**2 - 64*c**2, 16*c**4 - 36*c**2 + 19)
identity("cos^2(pi/10) = (5 + sqrt5)/8", cos(pi/10)**2, (5 + sqrt(5))/8)
check("(5 + sqrt5)/8 > 7/8, since (sqrt5)^2 = 5 > 4", sqrt(5)**2 == 5 and 5 > 4)
check("16X^2 - 36X + 19 has its vertex at X = 9/8 >= 1, so it decreases on [7/8, 1], from -1/4",
      sp.solve(sp.diff(16*X**2 - 36*X + 19, X), X) == [R(9, 8)]
      and (16*X**2 - 36*X + 19).subs(X, R(7, 8)) == R(-1, 4))

# ============================================================ Section 2.3 ===
# Parametrisation of Section 2.1 and (4), (8): r >= 1, 1 + r^2 = 2 delta/S,
# a = 1 + 2r^2, b = 2r sqrt(1 + r^2), omega = r/sqrt(1 + r^2), p + q = 1 and
# 2 sqrt(pq) = (r^2 - 1)/(c (1 + r^2)) [eq:dict, eq:product].
section("Lemma 2.3.4 [lem:bound]: (11)-(14)")
q = 1 - p
xi = p - q
a_ = 1 + 2*r**2
b_ = 2*r*sqrt(1 + r**2)
omega = r/sqrt(1 + r**2)
sqpq = (r**2 - 1)/(2*c*(1 + r**2))                              # sqrt(pq), r >= 1
identity("p(1-xi)^2 + q(1+xi)^2 = 4pq for xi = p - q, p + q = 1", p*(1 - xi)**2 + q*(1 + xi)**2, 4*p*q)
identity("xi^2 = 1 - 4pq", xi**2, 1 - 4*p*q)
identity("1 + xi^2 cot^2(alpha) = (1 - 4pq c^2)/s^2  (s^2 = 1 - c^2)",
         1 + (1 - 4*p*q)*c**2/(1 - c**2), (1 - 4*p*q*c**2)/(1 - c**2))
identity("1 - 4pq c^2 = (2r/(1 + r^2))^2 when 2 sqrt(pq) = (r^2-1)/(c(1+r^2))",
         1 - 4*sqpq**2*c**2, (2*r/(1 + r**2))**2)
identity("2r/(1 + r^2) = 2 omega sqrt(1 - omega^2), omega = r/sqrt(1+r^2)",
         (2*omega*sqrt(1 - omega**2))**2, (2*r/(1 + r**2))**2)
identity("Xi := 2bc sqrt(pq) = 2r(r^2-1)/sqrt(1+r^2)", 2*b_*c*sqpq, 2*r*(r**2 - 1)/sqrt(1 + r**2))
identity("a - Xi = 3 + 2(r^2-1)(1-omega)", a_ - 2*r*(r**2 - 1)/sqrt(1 + r**2), 3 + 2*(r**2 - 1)*(1 - omega))
identity("1 - omega^2 = 1/(1 + r^2)", 1 - omega**2, 1/(1 + r**2))
identity("r^2 - 1 = (2 omega^2 - 1)/(1 - omega^2)", r**2 - 1, (2*omega**2 - 1)/(1 - omega**2))
identity("3 + 2(2 omega^2 - 1)/(1 + omega) = (4 omega^2 + 3 omega + 1)/(1 + omega)",
         3 + 2*(2*om**2 - 1)/(1 + om), (4*om**2 + 3*om + 1)/(1 + om))
identity("s^2 = 2 delta (1 - omega^2), from 1 + r^2 = 2 delta/S",
         2*dl*(1 - omega**2), 2*dl/(1 + r**2))
identity("(2 omega sqrt(1-omega^2)/s)^2 = 2 omega^2/delta when s^2 = 2 delta (1 - omega^2)",
         4*om**2*(1 - om**2)/(2*dl*(1 - om**2)), 2*om**2/dl)
identity("2 omega^2/delta <= (4 omega^2+3 omega+1)^2/(1+omega)^2 is (12) after multiplying by delta (1+omega)^2",
         (2*om**2/dl)*dl*(1 + om)**2, 2*om**2*(1 + om)**2)

section("Corollary 2.3.5 [prop:bound]")
identity("(4 omega^2 + 3 omega + 1) - 4 omega (1 + omega) = 1 - omega >= 0", 4*om**2 + 3*om + 1 - 4*om*(1 + om), 1 - om)
identity("(4 omega (1 + omega))^2/8 = 2 omega^2 (1 + omega)^2", (4*om*(1 + om))**2/8, 2*om**2*(1 + om)**2)
identity("1 + r^2 - 2r = (r - 1)^2 >= 0", 1 + r**2 - 2*r, (r - 1)**2)

section("Proposition 2.3.6 [prop:second]")
identity("2 omega^2 - 1 = 1 - upsilon for omega^2 = 1 - S/(2 delta), upsilon = S/delta",
         2*(1 - S/(2*dl)) - 1, 1 - S/dl)
identity("(4 omega^2+3 omega+1)/(1+omega) - (2 + 2 omega^2) = (1-omega)(2 omega^2-1)/(1+omega)",
         (4*om**2 + 3*om + 1)/(1 + om) - (2 + 2*om**2), (1 - om)*(2*om**2 - 1)/(1 + om))
identity("cos(2a) - c = (2c+1)(c-1) <= 0 (c = cos a), so 0 < cos(2a) <= c",
         sp.expand_trig(cos(2*th)) - cos(th), (2*cos(th) + 1)*(cos(th) - 1))
identity("cot^2(2a) = cos^2(2a)/(4 S c^2), S = sin^2 a, c = cos a",
         sp.expand_trig(sin(2*th))**2, 4*sin(th)**2*cos(th)**2)
identity("sin^2(theta)/(4 delta^2) = (2 - upsilon - delta)/(4 c^2 delta) when c^2 sin^2(theta) = 2 delta - delta^2 - S",
         (2*dl - dl**2 - S)/(c**2*4*dl**2), (2 - S/dl - dl)/(4*c**2*dl))
check("4 (8/9)(3/64) = 1/6, so c^2 > 8/9 and delta > 3/64 give 4 c^2 delta > 1/6",
      4*R(8, 9)*R(3, 64) == R(1, 6))
check("c cos(theta) < 61/64 gives delta = 1 - c cos(theta) > 3/64", 1 - R(61, 64) == R(3, 64))
identity("(4 - upsilon)^2 - (1 + 6(2 - upsilon)) = 2 + (1 - upsilon)^2", (4 - ups)**2 - (1 + 6*(2 - ups)), 2 + (1 - ups)**2)

section("Supplement, Proposition A.1 [prop:third]")
check("sqrt(1 + (12/5)^2) = 13/5 = k_0", sqrt(1 + R(12, 5)**2) == R(13, 5))
check("delta < 1/8 gives cos(theta) > 7/8, so sin^2(theta) < 15/64", 1 - R(7, 8)**2 == R(15, 64))
check("cos(pi/10)^2 = (5 + sqrt5)/8 > (19/20)^2, since 400 sqrt5 > 888 (800000 > 788544)",
      is_zero(cos(pi/10)**2 - (5 + sqrt(5))/8)
      and is_zero((5 + sqrt(5))/8 - R(361, 400) - (400*sqrt(5) - 888)/3200)
      and 400**2*5 == 800000 and 888**2 == 788544 and 800000 > 788544)
# p - q = s x/delta (x = sin theta), xi = 12 s/(5c), S = s^2 = 1 - c^2, upsilon = S/delta
pq_diff = s*x/dl
xi7 = 12*s/(5*c)
cc2 = 1 - s**2
cc = sqrt(cc2)
p7 = (1 + pq_diff)/2                               # p + q = 1, p - q = s x/delta
q7 = 1 - p7
lhs = (cc2*(p7*(1 - xi7)**2 + q7*(1 + xi7)**2)).subs(c, cc)
identity("c^2 (p(1-xi)^2 + q(1+xi)^2) = c^2 (1 + 144S/(25c^2) - 24Sx/(5c delta))  (xi = 12s/(5c), p + q = 1, p - q = sx/delta)",
         lhs, (cc2*(1 + 144*s**2/(25*c**2) - 24*s**2*x/(5*c*dl))).subs(c, cc))
identity("c^2 (p(1-xi)^2 + q(1+xi)^2) = 1 + 119/25 upsilon delta - 24/5 c upsilon x  (upsilon = S/delta, c^2 = 1 - S)",
         lhs, (1 + R(119, 25)*(s**2/dl)*dl - R(24, 5)*cc*(s**2/dl)*x))
a7 = 4/ups - 1
b7sq = a7**2 - 1
identity("a = 4/upsilon - 1 and b^2 = a^2 - 1 = 8(2 - upsilon)/upsilon^2", b7sq, 8*(2 - ups)/ups**2)
check("a = 4 delta/S - 1 = 4/upsilon - 1 (eq:dict)", is_zero((4*dl/S - 1) - (4/(S/dl) - 1)))
k0, k2 = R(13, 5), R(81, 50)
k1 = R(24, 5)*c*x - R(119, 25)*dl
Cterm = 1 + R(119, 25)*ups*dl - R(24, 5)*c*ups*x
identity("(upsilon/8)((a - k_0)^2 - b^2 (1 + 119/25 upsilon delta - 24/5 c upsilon x)) = K = (2-upsilon) k_1 + upsilon k_2 - 13/5",
         ups/8*((a7 - k0)**2 - b7sq*Cterm), (2 - ups)*k1 + ups*k2 - k0)
check("k_2 = (k_0 + 1)^2/8 = 81/50", (k0 + 1)**2/8 == k2)
# Monotonicity: F(delta) = delta K as a function of delta, with u = c sin(theta) = sqrt(2 delta - delta^2 - S)
uf = sp.Function("u")(dl)
Fd = (2*dl - S)*(R(24, 5)*uf - R(119, 25)*dl) + R(81, 50)*S - R(13, 5)*dl
identity("delta K = (2 delta - S) k_1 + 81/50 S - 13/5 delta with k_1 = 24/5 u - 119/25 delta  (upsilon delta = S, u = c x)",
         dl*((2 - S/dl)*(R(24, 5)*uf - R(119, 25)*dl) + (S/dl)*k2 - k0), Fd)
dlx = 1 - c*sqrt(1 - x**2)                    # delta as a function of x = sin(theta), c fixed
identity("u = c sin(theta) satisfies u^2 = 2 delta - delta^2 - S (eq:dict)", (c*x)**2, 2*dlx - dlx**2 - (1 - c**2))
identity("u' = (1 - delta)/u", sp.diff(sqrt(2*dl - dl**2 - S), dl), (1 - dl)/sqrt(2*dl - dl**2 - S))
Fp = sp.diff(Fd, dl).subs(sp.Derivative(uf, dl), (1 - dl)/uf).subs(uf, u).subs(S, 2*dl - dl**2 - u**2)
identity("F'(delta) = 24/5 (3 - delta) u + 24/5 delta^2 (1 - delta)/u - 119/25 (u^2 + 2 delta + delta^2) - 13/5  (S = 2 delta - delta^2 - u^2)",
         Fp, R(24, 5)*(3 - dl)*u + R(24, 5)*dl**2*(1 - dl)/u - R(119, 25)*(u**2 + 2*dl + dl**2) - R(13, 5))
check("c >= 19/20 and sin(theta) >= 1/3 give u >= 19/60; sin(theta) < sqrt15/8 < 1/2 gives u < 1/2 (15 < 16)",
      R(19, 20)*R(1, 3) == R(19, 60) and 15 < 16)
check("24/5 * 2 * 7/8 - 119/25 = 91/25 > 0 (the coefficient of delta^2 for 1/u > 2, 1 - delta > 7/8)",
      R(24, 5)*2*R(7, 8) - R(119, 25) == R(91, 25) and R(91, 25) > 0)
check("24/5 (3 - 1/8) = 69/5 and 119/25 * 1/4 + 13/5 = 379/100", R(24, 5)*(3 - R(1, 8)) == R(69, 5)
      and R(119, 25)*R(1, 4) + R(13, 5) == R(379, 100))
Lq = -R(119, 25)*u**2 + R(69, 5)*u - R(379, 100)
check("L(u) = -119/25 u^2 + 69/5 u - 379/100 is concave, L(19/60) = 9241/90000 > 0 and L(1/2) = 48/25 > 0",
      Lq.subs(u, R(19, 60)) == R(9241, 90000) and Lq.subs(u, R(1, 2)) == R(48, 25))
kap = [922*sqrt(2)/75 - R(3911, 225), R(5239, 225) - 1238*sqrt(2)/75,
       554*sqrt(2)/75 - R(4519, 450), -R(8, 5) - 238*sqrt(2)/75]
Peps = sum(k*eps**i for i, k in enumerate(kap))
c0 = 1 - eps
S0 = 2*eps - eps**2
d0 = 1 - 2*sqrt(2)/3*(1 - eps)
k1_0 = R(8, 5)*c0 - R(119, 25)*d0                     # k_1(1/3)
identity("S = 1 - c^2 = 2 epsilon - epsilon^2 for c = 1 - epsilon", 1 - c0**2, S0)
identity("delta_0 K(1/3) = (2 delta_0 - S) k_1(1/3) + 81/50 S - 13/5 delta_0  (upsilon delta_0 = S)",
         d0*((2 - S0/d0)*k1_0 + S0/d0*k2 - k0), (2*d0 - S0)*k1_0 + k2*S0 - k0*d0)
identity("delta_0 K(1/3) = P(epsilon) of Lemma A.2 of the supplement", (2*d0 - S0)*k1_0 + k2*S0 - k0*d0, Peps)

section("Supplement, Lemma A.2 [lem:cubicP]")
identity("P(epsilon) = (1 - 20 epsilon) kappa_0 + 20 epsilon (kappa_0 + kappa_1/20) + epsilon^2 (kappa_2 + kappa_3 epsilon)",
         Peps, (1 - 20*eps)*kap[0] + 20*eps*(kap[0] + kap[1]/20) + eps**2*(kap[2] + kap[3]*eps))
identity("kappa_0 = (2766 sqrt2 - 3911)/225", kap[0], (2766*sqrt(2) - 3911)/225)
check("2 * 2766^2 = 15301512 > 15295921 = 3911^2, so kappa_0 > 0",
      2*2766**2 == 15301512 and 3911**2 == 15295921 and 15301512 > 15295921)
identity("kappa_0 + kappa_1/20 = (5734 sqrt2 - 8109)/500", kap[0] + kap[1]/20, (5734*sqrt(2) - 8109)/500)
check("2 * 5734^2 = 65757512 > 65755881 = 8109^2, so kappa_0 + kappa_1/20 > 0",
      2*5734**2 == 65757512 and 8109**2 == 65755881 and 65757512 > 65755881)
check("kappa_3 = -8/5 - 238 sqrt2/75 < 0", kap[3].is_negative)
identity("kappa_2 + kappa_3/20 = 1807 sqrt2/250 - 911/90", kap[2] + kap[3]/20, 1807*sqrt(2)/250 - R(911, 90))
check("2 * (9 * 1807)^2 = 528970338 > 518700625 = (25 * 911)^2, so kappa_2 + kappa_3/20 > 0",
      2*(9*1807)**2 == 528970338 and (25*911)**2 == 518700625 and 528970338 > 518700625)

section("Supplement, Lemma 2.1 [lem:C0] and Proposition 2.2 [prop:endpoint]")
check("r = 1 gives a = 1 + 2r^2 = 3 and b = 2r sqrt(1 + r^2) = 2 sqrt2",
      a_.subs(r, 1) == 3 and b_.subs(r, 1) == 2*sqrt(2))
check("(3/(2 sqrt2))^2 = 9/8 = 1 + (1/(2 sqrt2))^2, so the circle meets |zeta| = 1 orthogonally",
      (3/(2*sqrt(2)))**2 == R(9, 8) and 1 + (1/(2*sqrt(2)))**2 == R(9, 8))
check("sin(phi_0) = (1/(2 sqrt2))/(3/(2 sqrt2)) = 1/3", (1/(2*sqrt(2)))/(3/(2*sqrt(2))) == R(1, 3))
trig_identity("9 cos^2(a) - 8 = 1 - 9 sin^2(a), so 3 cos(a) <= 2 sqrt2 iff 3 sin(a) >= 1",
              9*cos(th)**2 - 8, 1 - 9*sin(th)**2, th)
trig_identity("|3 - 2 sqrt2 e^(ia)|^2 = 17 - 12 sqrt2 cos(a)",
              (3 - 2*sqrt(2)*cos(th))**2 + (2*sqrt(2)*sin(th))**2, 17 - 12*sqrt(2)*cos(th), th)
check("12 sqrt2 * 2 sqrt2/3 = 16, so 3 cos(a) > 2 sqrt2 gives d_0^2 < 17 - 16 = 1",
      12*sqrt(2)*2*sqrt(2)/3 == 16)

section("Lemma 2.3.7 [lem:cone]")
sP, sQ = symbols("sqrt_p sqrt_q", positive=True)
identity("(sqrt p + sqrt q)^2 - r^2 (sqrt p - sqrt q)^2 = (1 + r^2) 2 sqrt(pq) - (r^2 - 1) when p + q = 1; by (8) this is (r^2 - 1)(1/c - 1) > 0",
         (sP + sQ)**2 - r**2*(sP - sQ)**2 - (1 - r**2)*(sP**2 + sQ**2 - 1), (1 + r**2)*2*sP*sQ - (r**2 - 1))

# ============================================================ Section 3.2 ===
section("Proposition 3.2.2 [prop:W1meaning]")
f00, f01r, f11, cNr, cNi, m01 = symbols("f00 f01 f11 cN1 cN2 f01i", real=True)
def herm(a1, a2, b1, b2):
    """A Hermitian form on span(v_0, N) at (a1 + i a2) v_0 + (b1 + i b2) N."""
    return f00*(a1**2 + a2**2) + f11*(b1**2 + b2**2) + 2*(f01r*(a1*b1 + a2*b2) - m01*(a2*b1 - a1*b2))
identity("(21) [eq:par]: Phi(v_0 + c_N N) + Phi(-v_0 + c_N N) = 2 Phi(v_0) + 2 |c_N|^2 Phi(N)",
         herm(1, 0, cNr, cNi) + herm(-1, 0, cNr, cNi), 2*f00 + 2*(cNr**2 + cNi**2)*f11)

section("Lemma 3.2.3 [lem:qq]")
identity("(zeta + 1)(zeta + v)(zeta + 1/v) = zeta^3 + m zeta^2 + m zeta + 1 with m = 1 + v + 1/v, v = e^(2 i alpha)",
         (z + 1)*(z + v)*(z + 1/v), z**3 + (1 + v + 1/v)*z**2 + (1 + v + 1/v)*z + 1)
lam, lamb = L*w, L/w                                   # lambda = L e^(i psi), w = e^(i psi), |w| = 1
identity("2 lambda (lambda - 1/conj(lambda)) (lambda - conj(lambda)/lambda) = 2(lambda^3 + 1 - |lambda|^2 - lambda^2/conj(lambda))",
         2*lam*(lam - 1/lamb)*(lam - lamb/lam), 2*(lam**3 + 1 - lam*lamb - lam**2/lamb))
Pi0 = lam**3 + m*lam**2 + m*lam + 1
Pi1 = lam**3 - m*lam**2 - m*lam + 1 - 2*L**2 - 2*L*w**3
identity("2(lambda^3 + 1 - e^(2l) - e^(l + 3 i psi)) - Pi_0 = Pi_1", 2*(lam**3 + 1 - L**2 - L*w**3) - Pi0, Pi1)
identity("Pi_0 has the coefficient list (1, mL, mL^2, L^3) in powers of e^(i psi)",
         Pi0, 1 + m*L*w + m*L**2*w**2 + L**3*w**3)
identity("Pi_1 has the coefficient list (1 - 2L^2, -mL, -mL^2, L^3 - 2L) in powers of e^(i psi)",
         Pi1, (1 - 2*L**2) - m*L*w - m*L**2*w**2 + (L**3 - 2*L)*w**3)

section("Lemma 3.2.4 [lem:Tpsi]")
etaL = L + 1/L
Theta = eta**2 - 2*t*eta*(4*t**2 + m + 3) + (m - 3)**2 + 4*t**2*(m + 6)
Psi = (m*(eta*(t**2 - 1) - 2*t*(t**2 - 3)) - 2*t*(t**2 + 1)*eta**2
       + (4*t**4 + 9*t**2 + 3)*eta - 18*t + 6*t**3)
cpsi = {1: -t, 2: 2*t**2 - 1, 3: -4*t**3 + 3*t}       # cos(k psi) for t = -cos(psi)
identity("tau = lambda + 1/conj(lambda) + conj(lambda)/lambda = eta e^(i psi) + e^(-2 i psi)",
         lam + 1/lamb + lamb/lam, etaL*w + w**-2)
trig_identity("cos(2 psi) = 2t^2 - 1 for t = -cos(psi)", cos(2*th), (2*t**2 - 1).subs(t, -cos(th)), th)
trig_identity("cos(3 psi) = -4t^3 + 3t for t = -cos(psi)", cos(3*th), (-4*t**3 + 3*t).subs(t, -cos(th)), th)
# tau = eta w + w^-2 with |w| = 1: Re tau = eta cos(psi) + cos(2 psi), |tau|^2 = eta^2 + 2 eta cos(3 psi) + 1
re_t = -eta*t + 2*t**2 - 1
abs2_t = eta**2 + 2*eta*cpsi[3] + 1
identity("|tau|^2 = (eta w + w^-2)(eta/w + w^2) = eta^2 + eta (w^3 + w^-3) + 1",
         (eta*w + w**-2)*(eta/w + w**2), eta**2 + eta*(w**3 + w**-3) + 1)
identity("|tau|^2 + 2(m+6) Re tau + (m+6)^2 - 16(m+1) = Theta(eta, t)",
         abs2_t + 2*(m + 6)*re_t + (m + 6)**2 - 16*(m + 1), Theta)
identity("64c^2 = 16(m+1) for m = 4c^2 - 1", 64*c**2, 16*((4*c**2 - 1) + 1))
bs = symbols("b0:4")
identity("|sum b_j w^j|^2 = sum b_j^2 + sum_k (w^k + w^-k) sum_j b_j b_(j+k) for real b_j, |w| = 1",
         sum(bs[j]*w**j for j in range(4))*sum(bs[j]*w**(-j) for j in range(4)),
         sum(bj**2 for bj in bs) + sum((w**k + w**(-k))*sum(bs[j]*bs[j + k] for j in range(4 - k)) for k in (1, 2, 3)))


def sqmod(lst):
    return (sum(bj**2 for bj in lst)
            + 2*sum(cpsi[k]*sum(lst[j]*lst[j + k] for j in range(4 - k)) for k in (1, 2, 3)))


A0 = sqmod([1, m*L, m*L**2, L**3])
A1 = sqmod([1 - 2*L**2, -m*L, -m*L**2, L**3 - 2*L])
F = (eta - 2*t)*Theta - 4*Psi
identity("(eta - 2t) Theta - 4 Psi = eta^3 - 2mt eta^2 + (m^2 + 4mt^2 - 2m - 3) eta - 2t(m^2 + 6m + 36t^2 - 27)",
         F, eta**3 - 2*m*t*eta**2 + (m**2 + 4*m*t**2 - 2*m - 3)*eta - 2*t*(m**2 + 6*m + 36*t**2 - 27))
FL = F.subs(eta, etaL)
identity("L^3 ((eta - 2t) Theta - 4 Psi) = (L^6 + 1) - 2mt(L^5 + L) + (m^2 + 4mt^2 - 2m)(L^4 + L^2) - 2t(m^2 + 8m + 36t^2 - 27) L^3",
         L**3*FL, (L**6 + 1) - 2*m*t*(L**5 + L) + (m**2 + 4*m*t**2 - 2*m)*(L**4 + L**2)
         - 2*t*(m**2 + 8*m + 36*t**2 - 27)*L**3)
identity("|Pi_0|^2 = L^3 ((eta - 2t) Theta - 4 Psi) + 16 t (m + 4t^2 - 3) L^3",
         A0, L**3*FL + 16*t*(m + 4*t**2 - 3)*L**3)
identity("|Pi_1|^2 = L^3 ((eta - 2t) Theta - 4 Psi) + 4 t (m + 4t^2 - 3) L (L^2 + 1)^2",
         A1, L**3*FL + 4*t*(m + 4*t**2 - 3)*L*(L**2 + 1)**2)
identity("cosh^2(l) = (L^2 + 1)^2/(4L^2), so cosh^2(l) 16 t (m+4t^2-3) L^3 = 4 t (m+4t^2-3) L (L^2+1)^2",
         (etaL/2)**2*16*t*(m + 4*t**2 - 3)*L**3, 4*t*(m + 4*t**2 - 3)*L*(L**2 + 1)**2)
identity("Lemma 3.2.4(b): cosh^2(l) |Pi_0|^2 - |Pi_1|^2 = e^(3l) sinh^2(l) ((eta - 2t) Theta - 4 Psi)",
         (etaL/2)**2*A0 - A1, L**3*((L - 1/L)/2)**2*FL)

section("Lemma 3.2.5 [lem:spectral]")
Theta2 = m**2 + 4*m*t**2 - 4*m*t - 6*m - 16*t**3 + 24*t**2 - 12*t + 13
identity("Theta = Theta_2 + (eta - 2)(eta + 2 - 2t(4t^2 + m + 3))", Theta,
         Theta2 + (eta - 2)*(eta + 2 - 2*t*(4*t**2 + m + 3)))
identity("d Theta_2/dm = 2(m - 3 - 2t(1 - t))", sp.diff(Theta2, m), 2*(m - 3 - 2*t*(1 - t)))
identity("Theta_2 = 4(1 - t)^2 (1 - 4t) at m = 3", Theta2.subs(m, 3), 4*(1 - t)**2*(1 - 4*t))
check("for t <= 1/4 and m < 3: 2t(4t^2 + m + 3) < (1/2)(1/4 + 6) = 25/8 < 4 < eta + 2",
      R(1, 2)*(R(1, 4) + 6) == R(25, 8) and R(25, 8) < 4)
trig_identity("Im tau = eta sin(psi) - sin(2 psi) = sin(psi)(eta - 2 cos(psi)) for tau = eta e^(i psi) + e^(-2 i psi)",
              eta*sin(th) - sin(2*th), sin(th)*(eta - 2*cos(th)), th)
identity("at psi = pi: tau = -eta + 1; with tau = -5 - 4c^2 - 8c this is eta = 6 + 8c + 4c^2 = 4(1+c)^2 + 2",
         1 - (-5 - 4*c**2 - 8*c), 4*(1 + c)**2 + 2)
identity("t^2 (4t^2 + m + 3)^2 - (m - 3)^2 - 4t^2 (m + 6) = (m + 4t^2 - 3)(m t^2 - m + 4t^4 + 9t^2 + 3)",
         t**2*(4*t**2 + m + 3)**2 - (m - 3)**2 - 4*t**2*(m + 6),
         (m + 4*t**2 - 3)*(m*t**2 - m + 4*t**4 + 9*t**2 + 3))
identity("with m = 3 - 4S this is 16(t^2 - S)(t^4 + (3 - S)t^2 + S), the radicand of (22)",
         ((m + 4*t**2 - 3)*(m*t**2 - m + 4*t**4 + 9*t**2 + 3)).subs(m, 3 - 4*S),
         16*(t**2 - S)*(t**4 + (3 - S)*t**2 + S))
identity("the roots of Theta(., t) are eta = t(4t^2 + m + 3) -+ sqrt(radicand)",
         Theta.subs(eta, t*(4*t**2 + m + 3) + z), z**2 - (t**2*(4*t**2 + m + 3)**2 - (m - 3)**2 - 4*t**2*(m + 6)))
check("t^2 = S, m = 3 - 4S: t(4t^2 + m + 3) = 6t", is_zero((t*(4*t**2 + m + 3)).subs(m, 3 - 4*t**2) - 6*t))
identity("at theta = pi (t = 1, m = 4c^2 - 1): t(4t^2 + m + 3) = 6 + 4c^2", (t*(4*t**2 + m + 3)).subs({t: 1, m: 4*c**2 - 1}), 6 + 4*c**2)
identity("at theta = pi (t = 1, S = 1 - c^2): the radicand is 64c^2 = (8c)^2",
         (16*(t**2 - S)*(t**4 + (3 - S)*t**2 + S)).subs({t: 1, S: 1 - c**2}), 64*c**2)
identity("Re tau: -6 - m + 8c cos(theta) = -1 + 4S - 8 delta (m = 3 - 4S, c cos(theta) = 1 - delta)",
         -6 - (3 - 4*S) + 8*(1 - dl), -1 + 4*S - 8*dl)
identity("-eta t + 2t^2 - 1 = -1 + 4S - 8 delta is 8 delta = 4S - 2t^2 + eta t",
         (-eta*t + 2*t**2 - 1) - (-1 + 4*S - 8*dl), 8*dl - (4*S - 2*t**2 + eta*t))
identity("c^2 sin^2(theta) = c^2 - (c cos(theta))^2 = 2 delta - delta^2 - S (c^2 = 1 - S, c cos(theta) = 1 - delta)",
         (1 - S) - (1 - dl)**2, 2*dl - dl**2 - S)

section("Theorem 3.2.1 [thm:W1]")
Psi1_tm = 3 - m - 3*(m + 1)*t**2 - 4*(m + 6)*t**4 - 16*t**6
Psi0_tm = m**2 - 3*m + (m**2 - 3*m + 36)*t**2 + 4*(m + 6)*t**4
identity("Psi + 2t(1 + t^2) Theta = Psi_1 eta + 2t Psi_0, Psi_1 = 3 - m - 3(m+1)t^2 - 4(m+6)t^4 - 16t^6, Psi_0 = m^2 - 3m + (m^2-3m+36)t^2 + 4(m+6)t^4",
         Psi + 2*t*(1 + t**2)*Theta, Psi1_tm*eta + 2*t*Psi0_tm)


def in_Sx(expr):
    """Substitute m = 3 - 4S and t^2 = S + x into an expression that is even in t."""
    e = expand(expr.subs(m, 3 - 4*S))
    assert_even = is_zero(e - e.subs(t, -t))
    return expand(e.subs(t, sqrt(S + x))), assert_even


Psi1 = -(8*S*(3*S + 1) + 4*(4*S**2 + 15*S + 3)*x + 4*(8*S + 9)*x**2 + 16*x**3)
Psi2 = 4*S**2 + S*(14*S + 17)*x + (4*S**2 + 29*S + 12)*x**2 + (8*S + 15)*x**3 + 4*x**4
Psi1_Sx, even1 = in_Sx(Psi1_tm)
Psi0_Sx, even2 = in_Sx(Psi0_tm)
check("Psi_1 and Psi_0 are even in t", even1 and even2)
identity("m = 3 - 4S, t^2 = S + x: Psi_1 = -[8S(3S+1) + 4(4S^2+15S+3)x + 4(8S+9)x^2 + 16x^3]", Psi1_Sx, Psi1)
identity("m = 3 - 4S, t^2 = S + x: Psi_0 = 8S(5S+3) + 4(9+15S-4S^2)x + 4(9-4S)x^2", Psi0_Sx,
         8*S*(5*S + 3) + 4*(9 + 15*S - 4*S**2)*x + 4*(9 - 4*S)*x**2)
identity("eta_mid = t(4t^2 + m + 3) = 2t(2t^2 + 3 - 2S)  (m = 3 - 4S)",
         (t*(4*t**2 + m + 3)).subs(m, 3 - 4*S), 2*t*(2*t**2 + 3 - 2*S))
identity("2t(2t^2 + 3 - 2S) = 2t(2x + 3)  (S = t^2 - x)",
         (2*t*(2*t**2 + 3 - 2*S)).subs(S, t**2 - x), 2*t*(2*x + 3))
identity("Psi_0 + (2x + 3) Psi_1 = -8 Psi_2", Psi0_Sx + (2*x + 3)*Psi1, -8*Psi2)
eta_mid = 2*t*(2*x + 3)
both = (Psi + 2*t*(1 + t**2)*Theta).subs(m, 3 - 4*S)
identity("Psi + 2t(1+t^2) Theta = Psi_1 (eta - eta_mid) - 16 t Psi_2  (m = 3 - 4S, S = t^2 - x)",
         both.subs(S, t**2 - x), (Psi1*(eta - eta_mid) - 16*t*Psi2).subs(S, t**2 - x))
check("all coefficients of -Psi_1 and of Psi_2, as polynomials in S and x, are positive",
      coeffs_positive(-Psi1, (S, x)) and coeffs_positive(Psi2, (S, x)))
identity("eta - eta_mid = sqrt(16 x (t^4 + (3 - S) t^2 + S)) by (22): the radicand with t^2 = S + x",
         16*(t**2 - S)*(t**4 + (3 - S)*t**2 + S), (16*x*(t**4 + (3 - S)*t**2 + S)).subs(x, t**2 - S))

# ============================================================== Section 4 ===
# Rotation coordinates (Section 4.1).  The free symbols are s = sin(pi/n), t,
# eta, the modulus r and the quantities N_+, N_- of Lemma 4.1.1; S = s^2 is
# written out.  The relations c^2 = 1 - S and y^2 = 1 - t^2 are used by
# reduction where stated (rel_identity); the trace relation Theta = 0 and
# the relations of Lemma 4.1.1 are stated at each check.


def modrel(expr, rels):
    """The numerator of expr, reduced modulo relations var^2 = value in
    distinct variables (c^2 = 1 - S and the like)."""
    num, _ = sp.fraction(sp.together(expand(expr)))
    num = expand(num)
    for var, val in rels:
        num = expand(sp.rem(num, var**2 - val, var))
    return num


def rel_identity(name, lhs, rhs, rels):
    check(name, modrel(lhs - rhs, rels) == 0)


def conj(expr, unit=()):
    """Complex conjugate of an expression in real symbols, I, and the unimodular
    symbols listed in unit (replaced by their inverses)."""
    return sp.sympify(expr).subs({I: -I, **{q: 1/q for q in unit}}, simultaneous=True)


def absq(expr):
    """|expr|^2 for an expression in real symbols and I."""
    return expand(expr*conj(expr))


Np, Nm, sig, zz, Zs = symbols("N_+ N_- sigma z Z")      # sigma = sin(theta)
Sx = s**2                                   # S = sin^2(pi/n)
RC = [(c, 1 - Sx), (y, 1 - t**2)]           # c^2 = 1 - S, y^2 = 1 - t^2
eta0 = eta - 2*t
E0 = eta0 + 4*Sx*t
E1 = 4*c*y
E2 = E0**2 - Sx*E1**2
delta = (4*Sx - 2*t**2 + eta*t)/8           # (23) [eq:delta]
Zq = 2*delta - Sx
etaL = L + 1/L                              # eta in terms of L = e^l
kapL = L - 1/L                              # kappa_L = 2 sinh(l)
ap = (Np/r)*(c*eta0 + 2*s*y)/(E0 + s*E1)   # (27) [eq:AB]
am = (Nm/r)*(c*eta0 - 2*s*y)/(E0 - s*E1)
bp = (Np/r)*s/(E0 + s*E1)
bm = (Nm/r)*s/(E0 - s*E1)
Cq = ap*bm + am*bp
varpi = Np*Nm/(r**2*E2)
Theta_S = Theta.subs(m, 3 - 4*Sx)           # the trace relation of Lemma 3.2.4(a) with m = 3 - 4S

section("Lemma 4.1.1 [lem:Npm]")
trig_identity("1 - cos(theta + alpha) = delta + s sin(theta) for delta = 1 - c cos(theta), c = cos(alpha), s = sin(alpha)",
              1 - cos(th + u), (1 - cos(u)*cos(th)) + sin(u)*sin(th), th)
trig_identity("1 - cos(theta - alpha) = delta - s sin(theta)",
              1 - cos(th - u), (1 - cos(u)*cos(th)) - sin(u)*sin(th), th)
identity("N_+^2 = (1 + r^2) p = (delta + s sin(theta))/S for 1 + r^2 = 2 delta/S and p = (delta + s sin(theta))/(2 delta)  [eq:dict, eq:pq]",
         (2*dl/Sx)*(dl + s*sig)/(2*dl), (dl + s*sig)/Sx)
identity("N_+ N_- = (1 + r^2) sqrt(pq) = (r^2 - 1)/(2c) by (8) [eq:product]",
         (1 + r**2)*(r**2 - 1)/(2*c*(1 + r**2)), (r**2 - 1)/(2*c))
identity("(N_+ + r N_-)(r^2 - N_-^2) - (N_+ N_- + r)(r N_+ - N_-) = r N_-(r^2 + 1 - N_+^2 - N_-^2): "
         "the two forms of kappa_D in (16) [eq:kappa] agree when N_+^2 + N_-^2 = 1 + r^2",
         (Np + r*Nm)*(r**2 - Nm**2) - (Np*Nm + r)*(r*Np - Nm), r*Nm*(r**2 + 1 - Np**2 - Nm**2))

section("Lemma 4.1.2 [lem:formsclosed]: the eigenvectors in rotation coordinates")
# z = e^(i phi) and w = e^(i psi) are unimodular; lambda_0 = L^k w with k = +-1.
for k in (1, -1):
    lam0 = L**k*w
    identity("k = %d: the first coordinate of -(1 + lambda_0)(R + lambda_0)^(-1) R N/r is -(N_+/r)(1 + lambda_0)/(e^(i alpha) + lambda_0 e^(-i alpha))" % k,
             (1 + lam0)*zz*Np/((zz**2 + lam0)*r), (Np/r)*(1 + lam0)/(zz + lam0/zz))
    identity("k = %d: |e^(i phi) + lambda_0 e^(-i phi)|^2 = L^k (eta + 2 cos(2 phi - psi))  (eta = L + 1/L)" % k,
             (zz + lam0/zz)*conj(zz + lam0/zz, (zz, w)), L**k*(etaL + zz**2/w + w/zz**2))
    identity("k = %d: (1 + lambda_0) conj(e^(i phi) + lambda_0 e^(-i phi)) = e^(-i phi) + L^(2k) e^(i phi) + 2 L^k cos(psi - phi)" % k,
             (1 + lam0)*conj(zz + lam0/zz, (zz, w)), 1/zz + L**(2*k)*zz + L**k*(w/zz + zz/w))
    identity("k = %d: L^(-k)[e^(-i phi) + L^(2k) e^(i phi) + 2 L^k cos(psi - phi)] = eta cos(phi) + 2 cos(phi - psi) + k i kappa_L sin(phi)" % k,
             L**(-k)*(1/zz + L**(2*k)*zz + L**k*(w/zz + zz/w)),
             etaL*(zz + 1/zz)/2 + (zz/w + w/zz) + k*I*kapL*(zz - 1/zz)/(2*I))
# cos(alpha) = c, sin(alpha) = s, cos(psi) = -t, sin(psi) = y:
rel_identity("eta + 2 cos(2 alpha - psi) = eta + 2((c^2 - s^2)(-t) + 2scy) = E_0 + s E_1  (c^2 = 1 - S)", eta + 2*((c**2 - s**2)*(-t) + 2*s*c*y), E0 + s*E1, RC)
rel_identity("eta + 2 cos(-2 alpha - psi) = E_0 - s E_1", eta + 2*((c**2 - s**2)*(-t) - 2*s*c*y), E0 - s*E1, RC)
identity("phi = alpha: eta c + 2(-ct + sy) + i kappa_L s = c eta_0 + 2sy + i kappa_L s, so the first coordinate of e_+ is -(a_+ + i kappa_L b_+)",
         eta*c + 2*(-c*t + s*y) + I*kapL*s, c*eta0 + 2*s*y + I*kapL*s)
identity("phi = -alpha: eta c + 2(-ct - sy) - i kappa_L s = c eta_0 - 2sy - i kappa_L s, so the second coordinate of e_+ is -(a_- - i kappa_L b_-)",
         eta*c + 2*(-c*t - s*y) - I*kapL*s, c*eta0 - 2*s*y - I*kapL*s)
# The same, as two single identities with w = -t + iy, e^(i alpha) = c + is, lambda = L w, eta = L + 1/L:
wpsi = -t + I*y
rel_identity("(e^(i alpha) + lambda e^(-i alpha))(c eta_0 + 2sy + i kappa_L s) = (1 + lambda)(E_0 + s E_1)  (c^2 = 1 - S, y^2 = 1 - t^2)",
             ((c + I*s) + L*wpsi*(c - I*s))*(c*eta0 + 2*s*y + I*kapL*s).subs(eta, etaL),
             (1 + L*wpsi)*(E0 + s*E1).subs(eta, etaL), RC)
rel_identity("(e^(-i alpha) + lambda e^(i alpha))(c eta_0 - 2sy - i kappa_L s) = (1 + lambda)(E_0 - s E_1)",
             ((c - I*s) + L*wpsi*(c + I*s))*(c*eta0 - 2*s*y - I*kapL*s).subs(eta, etaL),
             (1 + L*wpsi)*(E0 - s*E1).subs(eta, etaL), RC)
vp, vm, v3 = symbols("v_+ v_- v_3")
a_p, a_m, b_p, b_m, ka = symbols("a_+ a_- b_+ b_- kappa")
e_plus = [-(a_p + I*ka*b_p), -(a_m - I*ka*b_m), -1]
identity("<v, e_+> = v_+ conj(e_1) + v_- conj(e_2) - v_3 conj(e_3) = -A(v) + i kappa_L B(v) for e_+ = -(a_+ + i kappa_L b_+, a_- - i kappa_L b_-, 1)",
         vp*conj(e_plus[0]) + vm*conj(e_plus[1]) - v3*conj(e_plus[2]), -(a_p*vp + a_m*vm - v3) + I*ka*(b_p*vp - b_m*vm))
A1, A2, B1, B2 = symbols("A1 A2 B1 B2")
identity("|A + i kappa B|^2 - |A - i kappa B|^2 = 4 kappa Im(A conj(B))  (A = A1 + i A2, B = B1 + i B2)",
         (A1 - ka*B2)**2 + (A2 + ka*B1)**2 - (A1 + ka*B2)**2 - (A2 - ka*B1)**2, 4*ka*(A2*B1 - A1*B2))

section("Lemma 4.1.3 [lem:ids]")
rel_identity("(c eta_0 + 2sy)^2 + kappa_L^2 S = eta_0 (E_0 + s E_1)  (kappa_L^2 = eta^2 - 4, c^2 = 1 - S, y^2 = 1 - t^2)",
             (c*eta0 + 2*s*y)**2 + (eta**2 - 4)*Sx, eta0*(E0 + s*E1), RC)
rel_identity("(c eta_0 - 2sy)^2 + kappa_L^2 S = eta_0 (E_0 - s E_1)",
             (c*eta0 - 2*s*y)**2 + (eta**2 - 4)*Sx, eta0*(E0 - s*E1), RC)
rel_identity("hence a_+^2 + kappa_L^2 b_+^2 = (N_+/r)^2 eta_0/(E_0 + s E_1)", ap**2 + (eta**2 - 4)*bp**2, (Np/r)**2*eta0/(E0 + s*E1), RC)
rel_identity("and a_-^2 + kappa_L^2 b_-^2 = (N_-/r)^2 eta_0/(E_0 - s E_1)", am**2 + (eta**2 - 4)*bm**2, (Nm/r)**2*eta0/(E0 - s*E1), RC)
identity("so (a) is N_+^2/(E_0 + s E_1) + N_-^2/(E_0 - s E_1) = r^2/eta_0; with N_+-^2 = (delta +- s sin(theta))/S and r^2 = Z/S (part (c)) "
         "this is 8 S c y eta_0 sin(theta) = 2 delta E_0 eta_0 - Z E_2",
         ((dl + s*sig)/Sx/(E0 + s*E1) + (dl - s*sig)/Sx/(E0 - s*E1) - (Zs/Sx)/eta0)*Sx*E2*eta0,
         2*dl*E0*eta0 - Zs*E2 - 8*Sx*c*y*eta0*sig)
rel_identity("2 delta E_0 eta_0 - Z E_2 = S eta_0 y^2 (eta + 2t) for Z = t eta_0/4, delta = (Z + S)/2  (c^2 = 1 - S, y^2 = 1 - t^2)",
             2*((t*eta0/4 + Sx)/2)*E0*eta0 - (t*eta0/4)*E2, Sx*eta0*y**2*(eta + 2*t), RC)
# So (a) is the relation y(eta + 2t) = 8c sin(theta) of Lemma 3.2.5 (the imaginary part of the trace).
D_a = expand(64*(Zq - delta**2) - (1 - t**2)*(eta + 2*t)**2)
check("consistency: 64(Z - delta^2) = y^2 (eta + 2t)^2 modulo Theta = 0, with delta from (23), Z = 2 delta - S, y^2 = 1 - t^2; "
      "by c^2 sin^2(theta) = Z - delta^2 this is the square of y(eta + 2t) = 8c sin(theta)",
      expand(sp.rem(D_a, Theta_S, eta)) == 0)
identity("(b) C = a_+ b_- + a_- b_+ = 2sc eta_0 varpi for varpi = N_+ N_-/(r^2 E_2)", Cq, 2*s*c*eta0*varpi)
identity("(b) a_+ b_- - a_- b_+ = 4 S y varpi", ap*bm - am*bp, 4*Sx*y*varpi)
identity("(b) b_+ b_- = S varpi", bp*bm, Sx*varpi)
identity("(c) Z = 2 delta - S = t eta_0/4 by (23)", Zq, t*eta0/4)
identity("(c) delta = (Z + S)/2", (Zq + Sx)/2, delta)
identity("(c) r^2 = 2 delta/S - 1 = Z/S and 1 + r^2 = 2 delta/S  [eq:dict]", (2*dl/Sx - 1) + I*(1 + (2*dl - Sx)/Sx), (2*dl - Sx)/Sx + I*2*dl/Sx)
identity("(c) N_+^2 + N_-^2 = 2 delta/S for N_+-^2 = (delta +- s sin(theta))/S", (dl + s*sig)/Sx + (dl - s*sig)/Sx, 2*dl/Sx)
identity("(c) N_+ N_- = (r^2 - 1)/(2c) = (delta - S)/(cS) for r^2 = 2 delta/S - 1", ((2*dl/Sx - 1) - 1)/(2*c), (dl - Sx)/(c*Sx))
identity("(c) c^2 sin^2(theta) = 2 delta - delta^2 - S = Z - delta^2", 2*dl - dl**2 - Sx, (2*dl - Sx) - dl**2)
rel_identity("consistency of Lemma 4.1.1: N_+^2 N_-^2 = (N_+ N_-)^2, i.e. c^2 delta^2 - S (c^2 sin^2(theta)) = (delta - S)^2 with c^2 sin^2(theta) = Z - delta^2  (c^2 = 1 - S)",
             c**2*dl**2 - Sx*((2*dl - Sx) - dl**2), (dl - Sx)**2, RC)

section("Lemma 4.1.4 [lem:xicoords]")
# z = e^(i phi); R_phi v = (z v_+, v_-/z, v_3); v_+ = v1 + i v2, v_- = v3 + i v4, v_3 = v5 + i v6 with real v_j.
v1, v2, v3r, v4, v5, v6 = symbols("v1:7", real=True)
vP, vM, v3c = v1 + I*v2, v3r + I*v4, v5 + I*v6
Aphi = a_p*zz*vP + a_m*vM/zz - v3c
Bphi = b_p*zz*vP - b_m*vM/zz
prod = Aphi*conj(Bphi, (zz,))
xi1 = b_p*vP*conj(v3c) + b_m*v3c*conj(vM)
xi2 = (a_p*b_m + a_m*b_p)*vP*conj(vM)
harm = zz*xi1 - zz**2*xi2
identity("Im[A(R_phi v) conj(B(R_phi v))] = Im[e^(i phi) xi_1 - e^(2 i phi) xi_2] with xi_1 = b_+ v_+ conj(v_3) + b_- v_3 conj(v_-), xi_2 = C v_+ conj(v_-)",
         (prod - conj(prod, (zz,)))/(2*I), (harm - conj(harm, (zz,)))/(2*I))

# ============================================================ Section 4.2 ===
# Independent variables: Lambda and varsigma.  The trace relation (29)
# [eq:tracex] is used to express t^2 by them; S = varsigma t^2.
La, vs = symbols("Lambda varsigma", positive=True)
xq = La - 4
rho = xq/(1 - vs)
Tq = La + 2 + 2*vs
vth = rho/(rho + 4)
tt = xq**2/(8*(1 - vs)*Tq)                 # t^2
Sq = vs*tt
cq2 = 1 - Sq                               # c^2
Zn = tt*La/4
dn = (Zn + Sq)/2
e02 = tt*La**2                             # eta_0^2
hq = tt*(La + 2)**2                        # h = eta^2
E0q2 = tt*(La + 4*Sq)**2                   # E_0^2
E1q2 = 16*cq2*(1 - tt)                     # E_1^2
E2q = E0q2 - Sq*E1q2
Tf = symbols("t2")



def is_zero(expr):
    """The same exact test, without expanding products of fractions first."""
    num, _ = sp.fraction(sp.together(expr))
    return expand(num) == 0


section("Section 4 [eq:range]: the interval is not empty")
Cc = symbols("C", positive=True)
q78 = lambda z_: 64*z_**4 + 512*z_**3 - 1440*z_**2 + 1176*z_ - 307
identity("64 G_c(7/(8c)) = 64C^4 + 512C^3 - 1440C^2 + 1176C - 307 with C = c^2", 64*G(c, R(7, 8)/c), q78(c**2))
check("as a polynomial in C - 9/10 it has positive coefficients", coeffs_positive(q78(Cc + R(9, 10)), (Cc,)))
check("cos^2(pi/10) = (5 + sqrt5)/8 > 9/10, since 5 > (11/5)^2", is_zero(cos(pi/10)**2 - (5 + sqrt(5))/8) and (5 + R(11, 5))/8 == R(9, 10) and R(11, 5)**2 < 5)

section("Lemma 4.2.1 [lem:trace]")
m4 = 3 - 4*vs*Tf
identity("Theta = t^2 (x^2 - 8 t^2 (1 - varsigma) T) for eta = t(Lambda + 2), m = 3 - 4S, S = varsigma t^2",
         Tf*(La + 2)**2 - 2*Tf*(La + 2)*(4*Tf + m4 + 3) + (m4 - 3)**2 + 4*Tf*(m4 + 6), Tf*(xq**2 - 8*Tf*(1 - vs)*Tq))
identity("varsigma rho = rho - x", vs*rho, rho - xq)
identity("Lambda = rho + 4 - varsigma rho", La, rho + 4 - vs*rho)
identity("Lambda - 4 varsigma = (1 - varsigma)(rho + 4)", La - 4*vs, (1 - vs)*(rho + 4))
identity("T + varsigma rho = rho + 6 + 2 varsigma", Tq + vs*rho, rho + 6 + 2*vs)
identity("8 t^2 = rho x/T", 8*tt, rho*xq/Tq)
identity("(a) E_2 = t^2 (Lambda - 4 varsigma)^2/(1 - varsigma)", E2q, tt*(La - 4*vs)**2/(1 - vs))
identity("(b) 8 delta = t^2 (Lambda + 4 varsigma)", 8*dn, tt*(La + 4*vs))
identity("(c) h = rho x (Lambda + 2)^2/(8T)", hq, rho*xq*(La + 2)**2/(8*Tq))
check("(c) at Lambda = 36/5: Lambda (Lambda - 4)^2 = 73.728 > 73.6 = 8(Lambda + 2)",
      R(36, 5)*R(16, 5)**2 == R(73728, 1000) and 8*(R(36, 5) + 2) == R(736, 10))

section("Lemma 4.2.2 [lem:constants]")
jq = vs*rho**2/(Tq*(rho + 4))
identity("j = 2 S t^2/(Z - S)", jq, 2*Sq*tt/(Zn - Sq))
identity("Z - S = t^2 (1 - varsigma)(rho + 4)/4", Zn - Sq, tt*(1 - vs)*(rho + 4)/4)
identity("G/c = eta_0^2 (1 - S/Z)/E_2 = Lambda/(rho + 4)", e02*(1 - Sq/Zn)/E2q, La/(rho + 4))
identity("c^2 sin^2(theta) = Z - delta^2 = y^2 t^2 (Lambda + 4)^2/64", Zn - dn**2, (1 - tt)*tt*(La + 4)**2/64)
identity("the bracket for cosh(2 beta_0): delta (E_0^2 + 16 S c^2 y^2) - S y^2 t^2 (Lambda + 4)(Lambda + 4S) = E_2 (Z - S + 2 S t^2)/2",
         dn*(E0q2 + Sq*E1q2) - Sq*(1 - tt)*tt*(La + 4)*(La + 4*Sq), E2q*(Zn - Sq + 2*Sq*tt)/2)
Zf, Lf, tf2, Sf2 = symbols("Z_f L_f t2_f S_f2")
E2f = tf2*(Lf + 4*Sf2)**2 - 16*Sf2*(1 - Sf2)*(1 - tf2)
E0f = tf2*(Lf + 4*Sf2)**2
identity("the same for independent Lambda, t, S (the trace relation is not needed): the difference is t^2 (Lambda + 4S)/4 times the expression displayed",
         ((tf2*Lf/4 + Sf2)/2*(2*E0f - E2f) - Sf2*(1 - tf2)*tf2*(Lf + 4)*(Lf + 4*Sf2)) - E2f*(tf2*Lf/4 - Sf2 + 2*Sf2*tf2)/2,
         tf2*(Lf + 4*Sf2)/4*((tf2*Lf + 4*Sf2)*(Lf + 4*Sf2) - E2f - 4*Sf2*(1 - tf2)*(Lf + 4)))
identity("and that expression is 4 S y^2 ((Lambda + 4S) + 4(1 - S) - (Lambda + 4)) = 0",
         (tf2*Lf + 4*Sf2)*(Lf + 4*Sf2) - E2f - 4*Sf2*(1 - tf2)*(Lf + 4), 0)
rv = symbols("rho_v", positive=True)
xv, Tv = (1 - vs)*rv, (1 - vs)*rv + 6 + 2*vs
identity("T(rho + 4) + varsigma rho^2 = rho T_1 + 4T with T_1 = T + varsigma rho = rho + 6 + 2 varsigma",
         Tv*(rv + 4) + vs*rv**2 + I*(Tv + vs*rv), rv*(rv + 6 + 2*vs) + 4*Tv + I*(rv + 6 + 2*vs))
T1v = rv + 6 + 2*vs
identity("the difference of the two sides divided by 8 varsigma rho^2 T is the displayed expression",
         ((8*Tv - vs*rv*xv)*(rv*T1v + 4*Tv)**2 - 8*Tv*(rv*T1v + 4*Tv - vs*rv**2)**2 - vs*rv**2*(8*Tv - rv*xv)*T1v**2)/(8*vs*rv**2*Tv),
         2*(rv*T1v + 4*Tv) - vs*rv**2 - (1 - vs)*(rv*T1v + 2*Tv) - T1v**2)
identity("which equals (1 + varsigma) rho T_1 + (6 + 2 varsigma) T - varsigma rho^2 - T_1^2 = 0",
         2*(rv*T1v + 4*Tv) - vs*rv**2 - (1 - vs)*(rv*T1v + 2*Tv) - T1v**2 + I*((1 + vs)*rv*T1v + (6 + 2*vs)*Tv - vs*rv**2 - T1v**2), 0)
identity("(8T - varsigma rho x)(T(rho + 4) + varsigma rho^2)^2 - 8T^3 (rho + 4)^2 = varsigma rho^2 (8T - rho x)(T + varsigma rho)^2",
         (8*Tv - vs*rv*xv)*(Tv*(rv + 4) + vs*rv**2)**2 - 8*Tv**3*(rv + 4)**2, vs*rv**2*(8*Tv - rv*xv)*(Tv + vs*rv)**2)
identity("c^2 (1 + j)^2 - 1 = varsigma y^2 vartheta^2 (1 + varsigma rho/T)^2",
         cq2*(1 + jq)**2 - 1, vs*(1 - tt)*vth**2*(1 + vs*rho/Tq)**2)
Mq, sq, rq = symbols("delta_q s_q r_q", positive=True)
stq, cqq = symbols("sin_theta c_q", positive=True)
r2q = 2*Mq/sq**2 - 1
lhsq = (rq**2 - 1)*(2*stq/sq) - 4*rq*(r2q - 1)/(2*cqq)
identity("(r^2 - 1)(N_+^2 - N_-^2) - 4 r N_+ N_- = -(2(r^2 - 1)/(cs))(rs - c sin(theta)), with N_+^2 - N_-^2 = 2 sin(theta)/s, N_+ N_- = (r^2 - 1)/(2c), rs = sqrt(Z)",
         lhsq.subs(Mq, sq**2*(rq**2 + 1)/2), -(2*(rq**2 - 1)/(cqq*sq))*(rq*sq - cqq*stq))
identity("the product: (Z - S)/(4 (Lambda + 4) t^2/8) vartheta (1 + varsigma rho/T) = x (rho + 6 + 2 varsigma)/(2 (Lambda + 4) T)",
         (Zn - Sq)*8/(4*(La + 4)*tt)*vth*(1 + vs*rho/Tq), xq*(rho + 6 + 2*vs)/(2*(La + 4)*Tq))
identity("c^2 j kappa_1 (1 - varsigma)(rho + 6 + 2 varsigma)/T = S x (rho + 6 + 2 varsigma)/(2 (Lambda + 4) T)",
         jq*xq*(rho + 4)/(16*(La + 4))*(1 - vs)*(rho + 6 + 2*vs)/Tq, Sq*xq*(rho + 6 + 2*vs)/(2*(La + 4)*Tq))
identity("(1 - varsigma)(rho + 6 + 2 varsigma) = x + (1 - varsigma)(6 + 2 varsigma), and T minus this is 6 varsigma + 2 varsigma^2 ",
         (1 - vs)*(rho + 6 + 2*vs) + I*(Tq - (xq + (1 - vs)*(6 + 2*vs))), xq + (1 - vs)*(6 + 2*vs) + I*(6*vs + 2*vs**2))

section("Lemma 4.3.1 [lem:slices]")
Xs, Ys = symbols("X Y", real=True)
Yc_L = kapL*(L**4 + 1)/(L**4 - 1)
identity("(b) |w + i kappa_L|^2 - L^4 |w - i kappa_L|^2 = -(L^4 - 1)[X^2 + (Y - Y_c)^2 - rho^2] with Y_c = kappa_L (L^4 + 1)/(L^4 - 1), rho = 2 kappa_L L^2/(L^4 - 1): "
         "the Apollonius disc |w + i kappa_L| >= L^2 |w - i kappa_L| has centre i Y_c and radius rho",
         Xs**2 + (Ys + kapL)**2 - L**4*(Xs**2 + (Ys - kapL)**2), -(L**4 - 1)*(Xs**2 + (Ys - Yc_L)**2 - (2*kapL*L**2/(L**4 - 1))**2))
identity("(b) L^4 - 1 = L^2 kappa_L eta and L^2 + L^(-2) = eta^2 - 2  (eta = L + 1/L)", L**4 - 1 + I*(L**2 + L**-2), L**2*kapL*etaL + I*(etaL**2 - 2))
identity("(b) hence Y_c = (L^2 + L^(-2))/eta = eta - 2/eta and rho = 2/eta", Yc_L + I*2*kapL*L**2/(L**4 - 1), (etaL - 2/etaL) + I*2/etaL)
identity("(b) the lowest point of D_g is i kappa_L^2/eta and the highest i eta", (etaL - 2/etaL) - 2/etaL + I*((etaL - 2/etaL) + 2/etaL), kapL**2/etaL + I*etaL)
identity("(c) <M_w, M_w> = |a_+ - conj(w) b_+|^2 + |a_- + conj(w) b_-|^2 - 1 = (a_+^2 + a_-^2 - 1) + |w|^2 (b_+^2 + b_-^2) - 2X(a_+ b_+ - a_- b_-)",
         absq(a_p - (Xs - I*Ys)*b_p) + absq(a_m + (Xs - I*Ys)*b_m) - 1, (a_p**2 + a_m**2 - 1) + (Xs**2 + Ys**2)*(b_p**2 + b_m**2) - 2*Xs*(a_p*b_p - a_m*b_m))
identity("(c) with Lemma 4.1.3(a): <M_w, M_w> = (b_+^2 + b_-^2)(|w|^2 - kappa_L^2) - 2X(a_+ b_+ - a_- b_-)",
         (-ka**2*(b_p**2 + b_m**2)) + (Xs**2 + Ys**2)*(b_p**2 + b_m**2) - 2*Xs*(a_p*b_p - a_m*b_m), (b_p**2 + b_m**2)*(Xs**2 + Ys**2 - ka**2) - 2*Xs*(a_p*b_p - a_m*b_m))
identity("(31) [eq:wmeaning]: <v, e_->/<v, e_+> = (-A - i kappa B)/(-A + i kappa B) = (w + i kappa)/(w - i kappa) for w = A/B",
         (-(A1 + I*A2) - I*ka*(B1 + I*B2))/(-(A1 + I*A2) + I*ka*(B1 + I*B2)), ((A1 + I*A2)/(B1 + I*B2) + I*ka)/((A1 + I*A2)/(B1 + I*B2) - I*ka))

section("Section 4.3.1 [ssec:normslice]")
kq = symbols("k_q", positive=True)
identity("(k + 2y - w) b_+ v_+ + (k - 2y + w) b_- v_- = 1 times 2 is (32) [eq:line]",
         2*((kq + 2*y - w)*b_p*vp + (kq - 2*y + w)*b_m*vm),
         (2*kq*b_p*vp)*(1 + (2*y - w)/kq) + (2*kq*b_m*vm)*(1 - (2*y - w)/kq))
identity("a_+ = (k + 2y) b_+ for k = c eta_0/s", ap, (c*eta0/s + 2*y)*bp)
identity("a_- = (k - 2y) b_-", am, (c*eta0/s - 2*y)*bm)
hh = symbols("h", positive=True)
check("(36) [eq:Dm]: 6y^2 + 12/h <= 9 - 6t^2 for h >= 4, because 12/4 = 3", is_zero(6*(1 - t**2) + R(12, 4) - (9 - 6*t**2)))
identity("(35) [eq:Om]: (3/2)(4y^2 + Y_c^2) + 12/h = (3/2) h + 18/h - 6 t^2 with Y_c^2 = h - 4 + 4/h",
         R(3, 2)*(4*(1 - t**2) + hh - 4 + 4/hh) + 12/hh, R(3, 2)*hh + 18/hh - 6*t**2)
identity("(37) [eq:Hm]: 6y^2 + (5/8) Y_c^2 + 12/h = 7/2 - 6t^2 + (5/8) h + 29/(2h)",
         6*(1 - t**2) + R(5, 8)*(hh - 4 + 4/hh) + 12/hh, R(7, 2) - 6*t**2 + R(5, 8)*hh + R(29, 2)/hh)

section("Lemma 4.4.1 [lem:key]")
tL = hh/(La + 2)**2                         # t^2 in terms of h and Lambda
Om0 = R(3, 2)*hh + 18/hh - 6*tL - tL*La**2
identity("(38) [eq:Om0]", Om0, hh*La*(La + 12)/(2*(La + 2)**2) + 18/hh)
qq = (La + 2)*(La - 4)
identity("4 rho Lambda/(rho + 4) at rho = 8h/q is 8 Lambda h/(2h + q)", 4*(8*hh/qq)*La/(8*hh/qq + 4), 8*La*hh/(2*hh + qq))
identity("(1 - varsigma) T = (1 - varsigma)(Lambda + 4 - 2(1 - varsigma))", (1 - vs)*Tq, (1 - vs)*(La + 4 - 2*(1 - vs)))
uu = symbols("upsilon_1", positive=True)
identity("h = 4, Lambda = 6 - u: left side", Om0.subs(hh, 4).subs(La, 6 - uu), 2 + (88 - 16*uu)/(8 - uu)**2 + R(9, 2))
identity("h = 4, Lambda = 6 - u: right side", (8*La*hh/(2*hh + qq)).subs(hh, 4).subs(La, 6 - uu), 64/(8 - 2*uu))
identity("13/2 + (88 - 16u)/(64 - 16u) = 15/2 + 3/(8 - 2u)", R(13, 2) + (88 - 16*uu)/(64 - 16*uu), R(15, 2) + 3/(8 - 2*uu))
h2q = (La + 2)**2/La
identity("h = h_2: left side", Om0.subs(hh, h2q), (La + 12)/2 + 18*La/(La + 2)**2)
identity("h = h_2: right side", (8*La*hh/(2*hh + qq)).subs(hh, h2q), 8*La*(La + 2)/(La**2 - 2*La + 4))
cub = lambda z_: z_**3/2 - z_**2 - 30*z_ + 32
identity("(Lambda/2 + 8)(Lambda^2 - 2 Lambda + 4) - 8 Lambda (Lambda + 2)", (La/2 + 8)*(La**2 - 2*La + 4) - 8*La*(La + 2), cub(La))
check("the cubic is -72 at 4 and < -49 at 36/5", cub(R(4)) == -72 and cub(R(36, 5)) < -49)
x1 = symbols("x_1", positive=True)
h1q = x1**2*(x1 + 6)/8
Kq = lambda z_: 24*z_ - R(5, 4)*z_**3 - z_**4/16 - 144/z_**2
identity("h = h_1: right side is 4x", (8*La*hh/(2*hh + qq)).subs(hh, h1q).subs(La, x1 + 4), 4*x1)
identity("h = h_1: (x + 6)(4x - left side)", (x1 + 6)*(4*x1 - Om0.subs(La, x1 + 4).subs(hh, h1q)), Kq(x1))
check("it is 1 at x = 2 and > 15 at x = 16/5", Kq(R(2)) == 1 and Kq(R(16, 5)) > 15)
identity("omega_0 at h = 4 and h = h_2", (Om0/La).subs(hh, 4) + I*(Om0/La).subs(hh, h2q),
         2*(La + 12)/(La + 2)**2 + R(9, 2)/La + I*(R(1, 2) + 6/La + 18/(La + 2)**2))
check("at Lambda = 4 these are < 5/2 and = 5/2", R(32, 36) + R(9, 8) < R(5, 2) and R(1, 2) + R(6, 4) + R(18, 36) == R(5, 2))

section("Proposition 4.4.2 [prop:nustar]")
Wq = symbols("W", positive=True)            # |2y - w|^2
identity("(39) [eq:nu]: c G (1 + W/k^2) = Lambda/(rho + 4) (1 + varsigma (W - eta_0^2)/Lambda^2) with k^2 = c^2 eta_0^2/S",
         cq2*La/(rho + 4)*(1 + Wq*Sq/(cq2*e02)), La/(rho + 4)*(1 + vs*(Wq - e02)/La**2))
o1, ep1 = symbols("omega_0 kappa_1", positive=True)
nst = (La + vs*o1)/(rho + 4)
identity("(1 - kappa*(1 + j(1 + kappa_1))) T (rho + 4)^2/varsigma",
         (1 - nst*(1 + jq*(1 + ep1)))*Tq*(rho + 4)**2/vs,
         Tq*((4 - o1)*rho - 4*o1) + rho**2*(2 + 2*vs - vs*o1 - ep1*(La + vs*o1)))
identity("(10/9)(8(Lambda + 2)/Lambda + 4(Lambda - 4))/(16(Lambda + 4))",
         R(10, 9)*(8*(La + 2)/La + 4*(La - 4))/(16*(La + 4)), R(5, 18)*(La**2 - 2*La + 4)/(La*(La + 4)))
br = lambda z_: R(3, 2)*z_*(z_ + 4) - R(5, 18)*(z_**2 - 2*z_ + 4)*(z_ + R(5, 2))
check("the last function is > 26 at 4 and > 9 at 36/5, and its second derivative 3 - (5/18)(6 Lambda + 1) is < 0 on [4, 36/5]",
      br(R(4)) > 26 and br(R(36, 5)) > 9 and is_zero(sp.diff(br(La), La, 2) - (3 - R(5, 18)*(6*La + 1))) and 3 - R(5, 18)*25 < 0)
identity("(Lambda + 4 varsigma rho/(rho + 4))/(rho + 4) = 1 - varsigma vartheta^2", (La + 4*vs*rho/(rho + 4))/(rho + 4), 1 - vs*vth**2)
identity("1 - (1 - varsigma vartheta^2)(1 + j) = 2 varsigma vartheta^2 (Lambda + 4 varsigma)/((rho + 4) T)",
         1 - (1 - vs*vth**2)*(1 + jq), 2*vs*vth**2*(La + 4*vs)/((rho + 4)*Tq))
check("S <= sin^2(pi/10) = (3 - sqrt5)/8 < 12/125 < 1/10: 5 > (279/125)^2",
      is_zero(sin(pi/10)**2 - (3 - sqrt(5))/8) and (3 - R(279, 125))/8 == R(12, 125) and R(279, 125)**2 < 5 and R(12, 125) < R(1, 10))

section("Theorem 4.4.3 [thm:cone]")
sD, cD, bb = symbols("sin_D cos_D b_e", positive=True)
identity("e^(2b) sin^2 + e^(-2b) cos^2 = cosh(2b) - cos(2 chi) sinh(2b) when sin^2 + cos^2 = 1",
         (bb*sD**2 + (1 - sD**2)/bb), (bb + 1/bb)/2 - (1 - 2*sD**2)*(bb - 1/bb)/2)
identity("Z c^2 sin^2(theta) - (delta - S)^2 = delta (delta (3 - 2 delta + S) - 2S) with Z = 2 delta - S",
         (2*dl - Sx)*(2*dl - dl**2 - Sx) - (dl - Sx)**2, dl*(dl*(3 - 2*dl + Sx) - 2*Sx))

section("Lemma 4.5.1 [lem:circle]")
d1, e1, rr, ph = symbols("d_1 e_1 r_1 phi_1", real=True)
co, si = symbols("co si", real=True)       # cos(phi), sin(phi); si^2 = 1 - co^2
Nn = 1 + d1**2 + e1**2
um1, um2 = 2*d1/Nn + rr*co, 2*e1/Nn + rr*si
up1, up2 = 2 - (d1*um1 + e1*um2), -(d1*um2 - e1*um1)
redsi = lambda E_: sp.rem(expand(sp.fraction(sp.together(E_))[0]), si**2 + co**2 - 1, si)
check("|U_-|^2 + |U_+|^2 = 4/N + N r^2 for U_- = 2 conj(zeta)/N + r e^(i phi), U_+ = 2 - zeta U_-",
      expand(redsi(um1**2 + um2**2 + up1**2 + up2**2 - 4/Nn - Nn*rr**2)) == 0)
check("(Re U_+)^2 + (Im U_-)^2 = 4e^2/N^2 - 4 r d cos(phi)/N + r^2 ((d cos(phi) + epsilon sin(phi))^2 + sin^2(phi))",
      expand(redsi(up1**2 + um2**2 - (4*(1 + e1**2)/Nn**2 - 4*rr*d1*co/Nn + rr**2*((d1*co + e1*si)**2 + si**2)))) == 0)
identity("e^2 ((d cos + epsilon sin)^2 + sin^2) - d^2 cos^2 is the square of d epsilon cos + e^2 sin",
         (1 + e1**2)*((d1*co + e1*si)**2 + si**2) - d1**2*co**2, (d1*e1*co + (1 + e1**2)*si)**2)

section("Lemma 4.5.3 [lem:reduce]")
hs = R(7, 2) + R(29, 2)/hh + hh*(R(5, 8) - (La**2 + 6)/(La + 2)**2)
identity("7/2 - 6t^2 + (5/8) h + 29/(2h) - eta_0^2 = Q of (41) for t^2 = h/(Lambda + 2)^2",
         R(7, 2) - 6*tL + R(5, 8)*hh + R(29, 2)/hh - tL*La**2, hs)
identity("1 - Lambda/(rho + 4) = varsigma vartheta and Lambda/(rho + 4) = vartheta Lambda/rho", 1 - La/(rho + 4) + I*La/(rho + 4), vs*vth + I*vth*La/rho)
check("6 + 3/(1 - 1/10) = 28/3; (4)/(28/3)^2 = 9/196; 4*2/(28/3) = 6/7; 15 * 64 < 31^2, so sqrt15/4 < 31/32",
      6 + 3/(1 - R(1, 10)) == R(28, 3) and 4/R(28, 3)**2 == R(9, 196) and 8/R(28, 3) == R(6, 7) and 15*64 < 31**2)
identity("(1 - varsigma vartheta^2) = (Lambda + 4 varsigma vartheta)/(rho + 4)", 1 - vs*vth**2, (La + 4*vs*vth)/(rho + 4))
identity("(1 + 4 varsigma vartheta/Lambda)/vartheta = 1 + 4/Lambda + 16/(rho Lambda)", (1 + 4*vs*vth/La)/vth, 1 + 4/La + 16/(rho*La))

section("Section 4.5.3 and Lemma 4.5.4 [lem:abounds]")
rh = symbols("rho_1", positive=True)
aq = La - hs/rh - R(5, 9)*(1 + 4/rh)*tL*La
tau1 = lambda z_: 20*z_/(9*(z_ + 2)**2)
Bq1 = lambda z_: R(77, 8) - (4*z_**2 - R(80, 9)*z_ + 24)/(z_ + 2)**2
Bq2 = lambda z_: R(74, 9) - 3*z_/8 - R(7, 2)/z_ + R(29, 2)*z_/(z_ + 2)**2
identity("a_1, the value at h = 4", aq.subs(hh, 4), La - tau1(La) - Bq1(La)/rh)
identity("a_2, the value at h = (Lambda + 2)^2/Lambda", aq.subs(hh, h2q), La - R(5, 9) - Bq2(La)/rh)
identity("B_0'", sp.diff(tau1(La), La), -20*(La - 2)/(9*(La + 2)**3))
identity("B_1'", sp.diff(Bq1(La), La), -(224*La - 592)/(9*(La + 2)**3))
identity("B_2' = -3/8 + 7/(2 Lambda^2) - 29(Lambda - 2)/(2(Lambda + 2)^3)", sp.diff(Bq2(La), La), -R(3, 8) + R(7, 2)/La**2 - R(29, 2)*(La - 2)/(La + 2)**3)
check("-3/8 + 7/32 < 0", -R(3, 8) + R(7, 32) < 0)
check("the values of B_0, B_1, B_2 at 5 and 6",
      tau1(R(5)) < R(5, 22) and Bq1(R(5)) < R(8002, 1000) and Bq2(R(5)) < R(713, 100)
      and tau1(R(6)) == R(5, 24) and Bq1(R(6)) == R(47, 6) and Bq2(R(6)) < R(27, 4))
check("(a) 5/8 - 22/36 = 1/72; 57/8 + 1/18 < 7.2; 7.2 + 25/18 < 8.6; the values at x = 0, 1 are > 3.72, > 2.77",
      R(5, 8) - R(22, 36) == R(1, 72) and R(57, 8) + R(1, 18) < R(72, 10) and R(72, 10) + R(25, 18) < R(86, 10)
      and R(67, 18) > R(372, 100) and R(67, 72)*5 - R(86, 320)*7 > R(277, 100))
check("(a) S/varsigma < (12/125)/(25/32) < 1/8 and 49/8 is the bound for h", R(12, 125)/R(25, 32) < R(1, 8))
check("(a) x <= 3/10: 1 - 0.09 * 6.3/32 > 0.982 and 0.096 * 6.3^2 < 3.82 < 4 * 0.982",
      1 - R(9, 100)*R(63, 10)/32 > R(982, 1000) and R(96, 1000)*R(63, 10)**2 < R(382, 100) < 4*R(982, 1000))
check("(b) 5/9 - 5/22 > 0.32 > (8.002 - 7.13)/3.2", R(5, 9) - R(5, 22) > R(32, 100) > (R(8002, 1000) - R(713, 100))/R(32, 10))
check("(c) 1.35 * 7.35 < 10; the bounds at x = 2", R(135, 100)*R(735, 100) < 10 and 6 - R(5, 24) - R(47, 12) == R(15, 8) and 6 - R(5, 9) - R(27, 8) > 2)
check("(c) |B_0'| <= 1/25 and |B_1'| <= 1/4 on [5, 6]", 20*R(4)/(9*R(7)**3) < R(1, 25) and (R(224)*6 - 592)/(9*R(7)**3) < R(1, 4))
g1 = 6 - uu - R(5, 24) - uu/25 - (R(47, 6) + uu/4)*(16 - 10*uu + uu**2)/32
g2 = 6 - uu - R(5, 9) - R(713, 100)*(16 - 10*uu + uu**2)/32
c1, c2_ = sp.Poly(expand(g1), uu).all_coeffs()[::-1], sp.Poly(expand(g2), uu).all_coeffs()[::-1]
check("(c) the coefficients of the two expansions", c1[0] == R(15, 8) and c1[1] >= R(128, 100) and c1[2] >= -R(17, 100) and c1[3] >= -R(1, 100)
      and c2_[0] >= R(15, 8) and c2_[1] >= R(122, 100) and c2_[2] >= -R(23, 100))
U = R(65, 100)
check("(c) both exceed 15/8 + u for 0 < u < 0.65", R(28, 100) - R(17, 100)*U - R(1, 100)*U**2 > 0 and R(22, 100) - R(23, 100)*U > 0)

section("Proposition 4.5.5 [prop:twovar]")
identity("varsigma rho/T = 8S/x", vs*rho/Tq, 8*Sq/xq)
f1 = lambda z_: R(9, 196)*z_*(4 + z_)**2*((372 - 95*z_)/100)**3
f2 = lambda z_: R(31, 32)*(8 + 4*z_ + z_**2/2)*(z_ + R(96, 125))
check("Case 1 at x = 3/10 and x = 1", f1(R(3, 10)) > R(103, 10) and f2(R(3, 10)) < R(96, 10) and f1(R(1)) > R(243, 10) and f2(R(1)) < R(215, 10))
check("Case 1: 1/x + 2/(4 + x) - 285/(372 - 95x) is positive at x = 1 (it decreases) and less than 1/x at x = 3/10 (hence on [3/10, 1])",
      1 + R(2, 5) - R(285, 277) > 0 and R(20, 43) < R(2850, 3435))
check("Case 2: rho* > 5", 4*R(576, 125) > (5 - R(96, 125))**2)
Pst = lambda z_: (1 + R(36, 5)/(4 + z_))*(1 + R(96, 125)/z_)
al = lambda z_: 4 + z_ - R(5, 9) - R(713, 3200)*z_*(z_ + 6)
Vq = lambda z_: R(9, 196)*(4 + z_)*al(z_)**3
check("Case 2: P(16/5) at x = 1 is 3.68 and (31/32) 3.68 < 3.6", (1 + R(9, 5))*R(46, 35) == R(368, 100) and R(31, 32)*R(368, 100) < R(36, 10))
check("Case 2: Lambda a^3 decreases for 1 <= x <= 1.36", R(1, 5) + 3*(1 - R(713, 3200)*8)/al(R(1)) < 0 and al(R(136, 100)) > 0)
check("Case 2: the three comparisons", Vq(R(6, 5)) > R(47, 10) and R(31, 32)*Pst(R(1)) < R(42, 10) and Vq(R(136, 100)) > R(41, 10)
      and R(31, 32)*Pst(R(6, 5)) < R(38, 10) and R(5, 9) + R(713, 320) < R(279, 100) and R(9, 196)*R(536, 100)*R(257, 100)**3 > R(41, 10)
      and R(31, 32)*Pst(R(136, 100)) < R(36, 10))
identity("Case 3: 1/(rho + 4) - (25/1089)(46/5 - rho) = (25/1089)(rho - 13/5)^2/(rho + 4)", 1/(rh + 4) - R(25, 1089)*(R(46, 5) - rh), R(25, 1089)*(rh - R(13, 5))**2/(rh + 4))
check("Case 3: the constants", R(6, 7)*36*R(15, 8)/8 == R(405, 56) and R(9, 196)*6*R(15, 8)**3 > R(1816, 1000)
      and R(405, 56)*R(25, 1089)*R(36, 5) > R(1195, 1000) and R(405, 56)*R(25, 1089)*6 > R(996, 1000))
Pt = lambda z_, L_: (1 + 4/L_ + 16/(z_*L_))*(z_ + 6)/(L_ + 2)
check("Case 3: P(2) = 3 and P(16/5) = 23/8 at x = 2, and the two comparisons", Pt(R(2), R(6)) == 3 and Pt(R(16, 5), R(6)) == R(23, 8)
      and R(31, 32)*3 < R(2907, 1000) < R(3011, 1000) and R(31, 32)*R(23, 8) < R(2786, 1000) < R(2812, 1000))
identity("Case 3: P(2) for Lambda = 6 - u", Pt(R(2), 6 - uu), 8*(18 - uu)/((6 - uu)*(8 - uu)))
identity("Case 3: P(16/5) for Lambda = 6 - u", Pt(R(16, 5), 6 - uu), 46*(15 - uu)/(5*(6 - uu)*(8 - uu)))
check("Case 3: the logarithmic derivatives", -2/R(535, 100) + 1/R(2525, 1000) + R(1, 8) > 0 and 3/R(2525, 1000) - 1/R(535, 100) > 1
      and 1/R(535, 100) + 1/R(735, 100) < R(1, 3))
check("Case 3: e^(u/3) <= 1/(1 - u/3) <= 1 + u/2 for 0 <= u <= 1 (equality at 1), and 2.907/2 < 1.816",
      is_zero((1 + uu/2)*(1 - uu/3) - 1 - uu*(1 - uu)/6) and R(2907, 2000) < R(1816, 1000))

print("\n%d checks, all passed." % COUNT[0] if not FAIL else "\nFAILED: %d of %d checks" % (len(FAIL), COUNT[0]))
sys.exit(1 if FAIL else 0)
