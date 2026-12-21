"""Symbolic verification of the polynomial identities, and of the numerical
comparisons, in Sections 2.2, 2.3, 3.2, 4.1, 4.4, 4.5 and 4.7 of the paper and in
its Appendices B, C and D, and of Section 2.2 of the supplement.

Paper: K. Gongopadhyay and A. Pratoussevitch, Schwartz's conjecture for
(n, infinity, infinity) complex hyperbolic triangle groups.  Numbers such as
"Lemma 2.2.5" refer to the current version of the paper; the LaTeX label is
given in brackets, e.g. [lem:discWB].

What is checked, in the order of the paper:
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
  Proposition 2.3.7 [prop:third]   the identities and comparisons in its proof,
                                 including F'(delta) and delta_0 K(1/3) = P(epsilon)
  Lemma 2.3.8 [lem:cubicP]         the decomposition of P(epsilon) and the signs
                                 of its three coefficients
  Supplement, Lemma 2.1 [lem:C0] and
  Proposition 2.2 [prop:endpoint]   the comparisons at theta = pi/n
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
  Lemma 4.2.2 [lem:range]          (29) [eq:L0] and the derivative identities in
                                 its proof and in that of Lemma 4.2.3
  Lemma 4.3.1 [lem:slices]         (b) the Apollonius disc D_g; (c) <M_w, M_w>;
                                 (30) [eq:wmeaning]
  Proposition 4.5.1 [prop:sliceformula]
                                 the slice disc, x_w, r_w, T_w, x_w^- x_w^+
  Proposition 4.5.2 [prop:structure]
                                 (a) the formula for M_+- and the ratio bound;
                                 (c) rho_N, rho_E and varrho_0
  Lemma 4.5.3 [lem:quartic]        the quartic, (35) [eq:Psiw], and the
                                 Cauchy-Schwarz step of Proposition 4.5.4
  Proposition 4.4.4 [prop:closed]  (31) [eq:qpm], k_+-, j_+-, the closed forms
                                 of beta', varsigma_*/S and E_*/S, and
                                 E_0 (2E_* - eta~^2 varsigma_* - 4 beta_*/eta)/S
                                 = U + beta' V (proof in Appendix B); the
                                 identities in Lemma B.1 and Proposition B.2
  Proposition 4.7.1 [prop:dual]    (40) [eq:fz] and the quadratic in x
  Lemma D.1 [lem:dualconst]        (a)-(d)
  Lemma D.2 [lem:box]              the derivatives of h_+-, of G and of N
                                 (the paper's factor in dN/dLambda is 2)
  Proposition C.2 [prop:slicebounds]
                                 the identities and derivatives in its proof

How it is checked.  Every identity is decided exactly by sympy: the
difference of the two sides is written as a single fraction, and its
numerator is expanded and must be 0.  The coefficients are rational numbers
and square roots of positive integers.  Relations between the variables,
such as c^2 + s^2 = 1 or t^2 = S + x, are used by substitution, as stated
at each check.  Every numerical comparison is reduced, as in the paper, to
a comparison of integers or rational numbers, which is decided exactly.  No
floating-point number decides anything.

Relations between the variables, such as c^2 = 1 - S, y^2 = 1 - t^2 and the
trace relation Theta = 0, are used by reduction (polynomial remainder in the
variable concerned) exactly where the text uses them, as stated at each check.

Not checked: the analytic (non-algebraic) steps of the proofs, and the
inequalities, which are checked by free_bounds.py.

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

section("Proposition 2.3.7 [prop:third]")
check("sqrt(1 + (12/5)^2) = 13/5 = k_0", sqrt(1 + R(12, 5)**2) == R(13, 5))
check("delta < 1/8 gives cos(theta) > 7/8, so sin^2(theta) < 15/64, and x/sqrt(1-x^2) < sqrt15/7 < 5/9 (15*81 = 1215 < 1225 = 25*49)",
      1 - R(7, 8)**2 == R(15, 64) and R(15, 64)/(1 - R(15, 64)) == R(15, 49)
      and 15*81 == 1215 and 25*49 == 1225 and 1215 < 1225)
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
identity("delta_0 K(1/3) = P(epsilon) of Lemma 2.3.8", (2*d0 - S0)*k1_0 + k2*S0 - k0*d0, Peps)

section("Lemma 2.3.8 [lem:cubicP]")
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

# ============================================================ Section 3.2 ===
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
E3 = c**2*eta0**2 - 4*Sx*y**2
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

section("Lemma 4.2.2 [lem:range] and Lemma 4.2.3 [lem:tenclose]")
rad = 16*(t**2 - Sx)*(t**4 + (3 - Sx)*t**2 + Sx)
identity("(29) [eq:L0]: Lambda = eta/t - 2 = 4(1 + t^2 - S) + sqrt(radicand)/t by (22), since 4t^2 + m + 1 = 4(1 + t^2 - S) for m = 3 - 4S",
         t*(4*t**2 + (3 - 4*Sx) + 3)/t - 2, 4*(1 + t**2 - Sx))
identity("(29): radicand/t^2 = 16 (1 - S/t^2)(t^4 + (3 - S) t^2 + S), so sqrt(radicand)/t = 4 sqrt((1 - S/t^2)(t^4 + (3 - S) t^2 + S)) for t > 0",
         rad/t**2, 16*(1 - Sx/t**2)*(t**4 + (3 - Sx)*t**2 + Sx))
Sf = symbols("S_f")
identity("d/dS [(t^2 - S)(t^4 + (3 - S) t^2 + S)] = -2t^2 (1 + t^2) - 2S(1 - t^2)",
         sp.diff((t**2 - Sf)*(t**4 + (3 - Sf)*t**2 + Sf), Sf), -2*t**2*(1 + t**2) - 2*Sf*(1 - t**2))
identity("m + 4t^2 - 3 = 4(t^2 - S) and 12t^2 + m + 3 = 6 + 12t^2 - 4S for m = 3 - 4S", (3 - 4*Sx) + 4*t**2 - 3 + I*(12*t**2 + (3 - 4*Sx) + 3), 4*(t**2 - Sx) + I*(6 + 12*t**2 - 4*Sx))
check("eta(1/3, .) increases with m: (8/9)(m - 23/9)(41/9 - m) is a concave quadratic in m with its maximum at m = 32/9 > 3",
      sp.Poly(R(8, 9)*(m - R(23, 9))*(R(41, 9) - m), m).coeffs()[0] < 0 and sp.solve(sp.diff(R(8, 9)*(m - R(23, 9))*(R(41, 9) - m), m), m) == [R(32, 9)] and R(32, 9) > 3)
etaf = sp.Function("eta")(t)
identity("Lemma 4.2.3: d/dt [y (eta + 2t)] = y^(-1) (y^2 (eta' + 2) - t (eta + 2t)) for y = sqrt(1 - t^2)",
         sp.diff(sqrt(1 - t**2)*(etaf + 2*t), t), (sqrt(1 - t**2)**2*(sp.diff(etaf, t) + 2) - t*(etaf + 2*t))/sqrt(1 - t**2))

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
identity("(30) [eq:wmeaning]: <v, e_->/<v, e_+> = (-A - i kappa B)/(-A + i kappa B) = (w + i kappa)/(w - i kappa) for w = A/B",
         (-(A1 + I*A2) - I*ka*(B1 + I*B2))/(-(A1 + I*A2) + I*ka*(B1 + I*B2)), ((A1 + I*A2)/(B1 + I*B2) + I*ka)/((A1 + I*A2)/(B1 + I*B2) - I*ka))

section("Proposition 4.5.1 [prop:sliceformula]")
mp, mm, xr, up = symbols("m_+ m_- x upsilon", positive=True)   # m_+- = |M_+-|; z = x + i upsilon
P_, Q_ = mp**2, mm**2
x_w = (P_ - Q_)/(P_ + Q_)
r_w2 = 4*P_*Q_*(P_ + Q_ - 1)/(P_ + Q_)**2
identity("|v_+|^2 + |v_-|^2 - 1 = [|1+z|^2 |M_-|^2 + |1-z|^2 |M_+|^2 - 4|M_+ M_-|^2]/(4|M_+ M_-|^2) for v_+ = (1+z)/(2 conj(M_+)), v_- = (1-z)/(2 conj(M_-))",
         ((1 + xr)**2 + up**2)/(4*P_) + ((1 - xr)**2 + up**2)/(4*Q_) - 1,
         (((1 + xr)**2 + up**2)*Q_ + ((1 - xr)**2 + up**2)*P_ - 4*P_*Q_)/(4*P_*Q_))
identity("completing the square: |1+z|^2 |M_-|^2 + |1-z|^2 |M_+|^2 - 4|M_+ M_-|^2 = (|M_+|^2 + |M_-|^2)(|z - x_w|^2 - r_w^2)",
         ((1 + xr)**2 + up**2)*Q_ + ((1 - xr)**2 + up**2)*P_ - 4*P_*Q_, (P_ + Q_)*((xr - x_w)**2 + up**2 - r_w2))
identity("x_w^- x_w^+ = x_w^2 - r_w^2 = 1 - 4|M_+ M_-|^2/(|M_+|^2 + |M_-|^2)", x_w**2 - r_w2, 1 - 4*P_*Q_/(P_ + Q_))
T_w = (mp - mm)/(mp + mm)
identity("x_w = 2 T_w/(1 + T_w^2) for T_w = (|M_+| - |M_-|)/(|M_+| + |M_-|)", x_w, 2*T_w/(1 + T_w**2))
identity("x_w - T_w = T_w (1 - T_w^2)/(1 + T_w^2)", x_w - T_w, T_w*(1 - T_w**2)/(1 + T_w**2))
identity("r_w/sqrt(<M_w,M_w>) = 2|M_+||M_-|/(|M_+|^2 + |M_-|^2) = (1 - T_w^2)/(1 + T_w^2)", 2*mp*mm/(P_ + Q_), (1 - T_w**2)/(1 + T_w**2))
identity("(1 - T_w)/(1 + T_w) = |M_-|/|M_+|, so |v_+/v_-| = (1 + x)/(1 - x) (1 - T_w)/(1 + T_w) at z = x",
         ((1 + xr)/(1 - xr))*(1 - T_w)/(1 + T_w), ((1 + xr)/(1 - xr))*mm/mp)

section("Proposition 4.5.2 [prop:structure]")
Wb, d, ep_ = symbols("wbar d epsilon_w")                 # conj(w) as an independent symbol
zeta_b = s*(2*y - Wb)/(c*eta0)                       # conj(zeta_w) for zeta_w = s(2y - w)/(c eta_0)
identity("(a) M_+ = a_+ - conj(w) b_+ = (c eta_0/s) b_+ (1 + conj(zeta_w))", ap - Wb*bp, (c*eta0/s)*bp*(1 + zeta_b))
identity("(a) M_- = a_- + conj(w) b_- = (c eta_0/s) b_- (1 - conj(zeta_w))", am + Wb*bm, (c*eta0/s)*bm*(1 - zeta_b))
identity("(a) ((1-d)^2 + eps^2)/((1+d)^2 + eps^2) = ((1-d)/(1+d))^2 (1 + 4 d eps^2/((1-d)^2 ((1+d)^2 + eps^2)))",
         ((1 - d)**2 + ep_**2)/((1 + d)**2 + ep_**2),
         ((1 - d)/(1 + d))**2*(1 + 4*d*ep_**2/((1 - d)**2*((1 + d)**2 + ep_**2))))
identity("(c) b_+/b_- = (N_+/N_-)(E_0 - s E_1)/(E_0 + s E_1)", bp/bm, (Np/Nm)*(E0 - s*E1)/(E0 + s*E1))
identity("(c) (N_+ - N_-)/(N_+ + N_-) = (N_+^2 - N_-^2)/(N_+^2 + N_-^2 + 2 N_+ N_-)", (Np - Nm)/(Np + Nm), (Np**2 - Nm**2)/(Np**2 + Nm**2 + 2*Np*Nm))
identity("(c) with Lemma 4.1.3(c): (N_+^2 - N_-^2)/(N_+^2 + N_-^2 + 2 N_+ N_-) = s sin(theta)/(delta + (delta - S)/c)",
         (2*s*sig/Sx)/(2*dl/Sx + 2*(dl - Sx)/(c*Sx)), s*sig/(dl + (dl - Sx)/c))
rho0 = c*sig/(s*r)                                   # varrho_0 = c sin(theta)/sqrt(Z) with sqrt(Z) = s r
identity("(c) s sin(theta)/(delta + (delta - S)/c) = s sqrt(Z) varrho_0/((1 + c) delta - S) for varrho_0 = c sin(theta)/sqrt(Z)",
         s*sig/(dl + (dl - Sx)/c), s*(s*r)*rho0/((1 + c)*dl - Sx))
identity("varrho_0^2 = (Z - delta^2)/Z = 1 - Z/4 - S/2 - S^2/(4Z) for delta = (Z + S)/2", (Zs - ((Zs + Sx)/2)**2)/Zs, 1 - Zs/4 - Sx/2 - Sx**2/(4*Zs))

section("Lemma 4.5.3 [lem:quartic] and Proposition 4.5.4 [prop:quartic]")
Xw, Yw = symbols("X Y", real=True)
Wc, Wcb = Xw + I*Yw, Xw - I*Yw
Mp_w, Mm_w = ap - Wcb*bp, am + Wcb*bm              # M_w = (M_+, M_-, 1)
d_w = s*(2*y - Xw)/(c*eta0)
eps_w = s*Yw/(c*eta0)
zeta_w = d_w - I*eps_w
identity("zeta_w = s(2y - w)/(c eta_0) = d_w - i epsilon_w", s*(2*y - Wc)/(c*eta0), zeta_w)
identity("b_+ M_- + b_- conj(M_+) = C - 2iY b_+ b_- = C(1 - i epsilon_w)", bp*Mm_w + bm*conj(Mp_w), Cq*(1 - I*eps_w))
identity("b_+ M_- - b_- conj(M_+) = -(a_+ b_- - a_- b_+) + 2X b_+ b_- = -C d_w", bp*Mm_w - bm*conj(Mp_w), -Cq*d_w)
identity("hence b_+ M_- = C(1 - conj(zeta_w))/2", bp*Mm_w, Cq*(1 - conj(zeta_w))/2)
identity("and b_- conj(M_+) = C(1 + zeta_w)/2", bm*conj(Mp_w), Cq*(1 + zeta_w)/2)
zc = xr + I*up
Mpb, Mmc, CC = symbols("Mpbar M_- C")                # conj(M_+), M_- and C as independent symbols
identity("xi_1 = b_+ (1+z)/(2 conj(M_+)) + b_- (1 - conj(z))/(2 M_-) = C[(1 - conj(zeta_w))(1 + z) + (1 + zeta_w)(1 - conj(z))]/(4 conj(M_+) M_-)",
         (CC*(1 - (d + I*ep_))/(2*Mmc))*(1 + zc)/(2*Mpb) + (CC*(1 + (d - I*ep_))/(2*Mpb))*(1 - conj(zc))/(2*Mmc),
         CC*((1 - (d + I*ep_))*(1 + zc) + (1 + (d - I*ep_))*(1 - conj(zc)))/(4*Mpb*Mmc))
brack = (1 - (d + I*ep_))*(1 + zc) + (1 + (d - I*ep_))*(1 - conj(zc))
identity("(1 - conj(zeta_w))(1 + z) + (1 + zeta_w)(1 - conj(z)) = 2(1 - d_w x + epsilon_w upsilon) + 2i(upsilon - epsilon_w)",
         expand(brack), 2*(1 - d*xr + ep_*up) + 2*I*(up - ep_))
identity("|(1+z)(1-conj(z))|^2 = |1 - z^2|^2 = (1 + |z|^2)^2 - 4x^2",
         ((1 + xr)**2 + up**2)*((1 - xr)**2 + up**2), (1 + xr**2 + up**2)**2 - 4*xr**2)
Psi_w = (1 - d*xr + ep_*up)**2 + (up - ep_)**2 - ((1 + xr**2 + up**2)**2 - 4*xr**2)
identity("|xi_1|^2 - 4|xi_2|^2 = C^2 [|bracket|^2 - 4|(1+z)(1-conj(z))|^2]/(16 |M_+ M_-|^2) = C^2 Psi_w(z)/(4|M_+ M_-|^2)",
         CC**2*(4*((1 - d*xr + ep_*up)**2 + (up - ep_)**2) - 4*((1 + xr)**2 + up**2)*((1 - xr)**2 + up**2))/(16*mp**2*mm**2),
         CC**2*Psi_w/(4*mp**2*mm**2))
identity("(35) [eq:Psiw]: Psi_w = 3x^2 - 2dx - |z|^2 (1 + |z|^2) + (dx - eps upsilon)^2 + eps^2",
         Psi_w, 3*xr**2 - 2*d*xr - (xr**2 + up**2)*(1 + xr**2 + up**2) + (d*xr - ep_*up)**2 + ep_**2)
rho_ = symbols("varrho")
identity("Cauchy-Schwarz in the proof of Proposition 4.5.4: ((dx - eps upsilon)^2 + eps^2)(1 + upsilon^2) - (dx)^2 = ((dx - eps upsilon) upsilon - eps)^2 >= 0",
         ((d*xr - ep_*up)**2 + ep_**2)*(1 + up**2) - (d*xr)**2, ((d*xr - ep_*up)*up - ep_)**2)
Qw = 3*xr**2 - 2*d*xr - rho_*(1 + rho_) + d**2*xr**2/(1 + rho_ - xr**2)
identity("Lemma C.1: dQ/d varrho = -1 - 2 varrho - d^2 x^2/(1 + varrho - x^2)^2", sp.diff(Qw, rho_), -1 - 2*rho_ - d**2*xr**2/(1 + rho_ - xr**2)**2)
identity("Lemma C.1: dQ/dd = -2x (1 - dx/(1 + varrho - x^2))", sp.diff(Qw, d), -2*xr*(1 - d*xr/(1 + rho_ - xr**2)))

section("Proposition 4.4.4 [prop:closed] and its proof in Appendix B")
sinD = (Np + r*Nm)/(1 + r**2)
cosD = (r*Np - Nm)/(1 + r**2)
RN = [(Nm, 1 + r**2 - Np**2)]                        # N_+^2 + N_-^2 = 1 + r^2
rel_identity("(31) [eq:qpm]: sin^2(chi_D) + cos^2(chi_D) = 1 for N_+^2 + N_-^2 = 1 + r^2", sinD**2 + cosD**2, 1, RN)
identity("(31): sin(chi_D)/cos(chi_D) = (N_+ + r N_-)/(r N_+ - N_-) = kappa_D", sinD/cosD, (Np + r*Nm)/(r*Np - Nm))
k_p, k_m = sinD*Np/r, cosD*Nm/r
identity("k_+ = sin(chi_D) N_+/r = (N_+^2/r + N_+ N_-)/(1 + r^2)", k_p, (Np**2/r + Np*Nm)/(1 + r**2))
identity("k_- = cos(chi_D) N_-/r = (N_+ N_- - N_-^2/r)/(1 + r^2)", k_m, (Np*Nm - Nm**2/r)/(1 + r**2))
rel_identity("k_+ - k_- = 1/r for N_+^2 + N_-^2 = 1 + r^2", k_p - k_m, 1/r, RN)
U1 = (1/c)*(1 - (Sx/dl)*(1 - rho0))                   # U_1 with varrho_0 = c sin(theta)/sqrt(Z), sqrt(Z) = s r
identity("k_+ + k_- = (2 N_+ N_- + (N_+^2 - N_-^2)/r)/(1 + r^2) = U_1 with N_+ N_- = (delta - S)/(cS), N_+^2 - N_-^2 = 2 s sin(theta)/S, "
         "1 + r^2 = 2 delta/S and U_1 = (1 - (S/delta)(1 - varrho_0))/c",
         (2*(dl - Sx)/(c*Sx) + (2*s*sig/Sx)/r)/(2*dl/Sx), U1)
sqZ = s*r
j_p = (U1 + s/sqZ)/2/(E0 + s*E1)                      # j_+- = k_+-/(E_0 +- s E_1) with k_+- = (U_1 +- s/sqrt(Z))/2
j_m = (U1 - s/sqZ)/2/(E0 - s*E1)
betap = (E0/sqZ - E1*U1)/E2
jstar = (U1*E0 - Sx*E1/sqZ)/E2
identity("1 - E_* = sin(chi_D) a_+ + cos(chi_D) a_- = j_+ (c eta_0 + 2sy) + j_- (c eta_0 - 2sy) for j_+- = k_+-/(E_0 +- s E_1)",
         sinD*ap + cosD*am, k_p*(c*eta0 + 2*s*y)/(E0 + s*E1) + k_m*(c*eta0 - 2*s*y)/(E0 - s*E1))
identity("beta_* = sin(chi_D) b_+ - cos(chi_D) b_- = s(j_+ - j_-)", sinD*bp - cosD*bm, s*(k_p/(E0 + s*E1) - k_m/(E0 - s*E1)))
identity("varsigma_* = sin(chi_D) b_+^2/a_+ + cos(chi_D) b_-^2/a_- = S[j_+/(c eta_0 + 2sy) + j_-/(c eta_0 - 2sy)]",
         sinD*bp**2/ap + cosD*bm**2/am, Sx*(k_p/(E0 + s*E1)/(c*eta0 + 2*s*y) + k_m/(E0 - s*E1)/(c*eta0 - 2*s*y)))
identity("j_+ - j_- = s(E_0/sqrt(Z) - E_1 U_1)/E_2 = s beta' for k_+- = (U_1 +- s/sqrt(Z))/2", j_p - j_m, s*betap)
identity("j_+ + j_- = (U_1 E_0 - S E_1/sqrt(Z))/E_2 = j_*", j_p + j_m, jstar)
identity("j_* = (U_1 - S E_1 beta')/E_0", jstar, (U1 - Sx*E1*betap)/E0)
identity("varsigma_*/S = (c eta_0 j_* - 2 S y beta')/E_3", j_p/(c*eta0 + 2*s*y) + j_m/(c*eta0 - 2*s*y), (c*eta0*jstar - 2*Sx*y*betap)/E3)
identity("1 - E_* = c eta_0 j_* + 2 S y beta' = c eta_0 U_1/E_0 + S beta'(2y - c eta_0 E_1/E_0)",
         j_p*(c*eta0 + 2*s*y) + j_m*(c*eta0 - 2*s*y), c*eta0*U1/E0 + Sx*betap*(2*y - c*eta0*E1/E0))
identity("E_0 - c U_1 eta_0 = S(eta_0 (1 - varrho_0)/delta + 4t)", E0 - c*U1*eta0, Sx*(eta0*(1 - rho0)/dl + 4*t))
rel_identity("2y E_0 - c eta_0 E_1 = -2y((2c^2 - 1) eta_0 - 4 S t)  (c^2 = 1 - S)", 2*y*E0 - c*eta0*E1, -2*y*((2*c**2 - 1)*eta0 - 4*Sx*t), RC)
Estar = Sx*(eta0*(1 - rho0)/dl + 4*t + 2*y*betap*((2*c**2 - 1)*eta0 - 4*Sx*t))/E0
rel_identity("E_*/S = [eta_0 (1 - varrho_0)/delta + 4t + 2y beta'((2c^2 - 1) eta_0 - 4St)]/E_0  (c^2 = 1 - S)",
             1 - (c*eta0*U1/E0 + Sx*betap*(2*y - c*eta0*E1/E0)), Estar, RC)
rel_identity("(E_2 - E_3)/S = eta_0^2 + 8 t eta_0 + 16 S t^2 - (12 - 16 S) y^2  (c^2 = 1 - S)",
             (E2 - E3)/Sx, eta0**2 + 8*t*eta0 + 16*Sx*t**2 - (12 - 16*Sx)*y**2, RC)
nu0 = 1 + 4*y**2/eta0**2
rel_identity("E_3 = c^2 eta_0^2 - 4 S y^2 = eta_0^2 (1 - S nu_0) with nu_0 = 1 + 4y^2/eta_0^2  (c^2 = 1 - S)", E3, eta0**2*(1 - Sx*nu0), RC)
AA, BB = symbols("A B")
identity("(B + 4A/5)^2 - (A^2 + B^2) = A(8B/5 - 9A/25)", (BB + R(4, 5)*AA)**2 - (AA**2 + BB**2), AA*(R(8, 5)*BB - R(9, 25)*AA))
Yc = eta - 2/eta
etat2 = eta**2 - R(4, 5)*Yc/eta
identity("Y_c^2 + 4/eta^2 + 16 Y_c/(5 eta) = eta~^2 := eta^2 - (4/5) Y_c/eta, since Y_c + 2/eta = eta", Yc**2 + 4/eta**2 + R(16, 5)*Yc/eta, etat2)
identity("Y_c/eta^3 = eta^(-2) - 2 eta^(-4)", Yc/eta**3, eta**-2 - 2*eta**-4)
check("1 - (4/5)(eta^(-2) - 2 eta^(-4)) is 9/10 at eta = 2 and kappa_0 = 10889/12005 at eta = 7/3",
      1 - R(4, 5)*(R(1, 4) - R(2, 16)) == R(9, 10) and 1 - R(4, 5)*(R(9, 49) - R(2*81, 2401)) == R(10889, 12005))
# The identity for U + beta' V: beta', U_1, varrho_0 and eta~^2 are now independent symbols.
bpr, U1s, rh0, et2 = symbols("beta' U_1 varrho_0 eta~^2")
Es = Sx*(eta0*(1 - rh0)/dl + 4*t + 2*y*bpr*((2*c**2 - 1)*eta0 - 4*Sx*t))/E0
vs = Sx*(c*eta0*(U1s - Sx*E1*bpr)/E0 - 2*Sx*y*bpr)/E3
bs = Sx*bpr
Uq = 2*eta0*(1 - rh0)/dl + 8*t - et2*c*eta0*U1s/E3
Vq = 4*y*((2*c**2 - 1)*eta0 - 4*Sx*t) - 4*E0/eta + et2*Sx*y*(4*c**2*eta0 + 2*E0)/E3
identity("(E_0/S)(2 E_* - eta~^2 varsigma_* - (4/eta) beta_*) = U + beta' V with the three closed forms and E_0 j_* = U_1 - S E_1 beta'",
         (E0/Sx)*(2*Es - et2*vs - (4/eta)*bs), Uq + bpr*Vq)
Lam = eta0/t
identity("Lemma B.1: delta/(2Z) = 1/4 + S/(t eta_0) for delta = (Z + S)/2, Z = t eta_0/4", ((t*eta0/4 + Sx)/2)/(2*(t*eta0/4)), R(1, 4) + Sx/(t*eta0))
identity("Lemma B.1: eta = eta_0 (1 + 2/Lambda) and E_0 = eta_0 (1 + 4S/Lambda) for Lambda = eta_0/t", eta + I*E0, eta0*(1 + 2/Lam) + I*eta0*(1 + 4*Sx/Lam))
rel_identity("Lemma B.1: 2c^2 - 1 = 1 - 2S", 2*c**2 - 1, 1 - 2*Sx, RC)
uu, kap0 = symbols("u kappa_0")
V0 = 4*y*(1 - 2*Sx - 4*Sx*uu) - 2*(1 + 4*Sx*uu) + R(27, 5)*Sx*y*(1 + 2*uu)**2
identity("Proposition B.2: V_0 = 4y - 2 - S[8y + 16 u y + 8 u - (27/5) y (1 + 2u)^2] for u = 1/Lambda",
         V0, 4*y - 2 - Sx*(8*y + 16*uu*y + 8*uu - R(27, 5)*y*(1 + 2*uu)**2))
TT = (1 - R(2987, 1000)*Sx)*(R(1, 2) + 8*uu + R(36, 10)*Sx) - kap0*(1 + 2*uu)**2 + R(1723, 10000)
identity("Proposition B.2: dT/du = 8(1 - 2.987 S) - 4 kappa_0 (1 + 2u)", sp.diff(TT, uu), 8*(1 - R(2987, 1000)*Sx) - 4*kap0*(1 + 2*uu))
check("Proposition B.2: T(S, u) is a concave quadratic in S (its coefficient of S^2 is -2.987 * 3.6 < 0)",
      sp.Poly(expand(TT), s).coeff_monomial(s**4) == -R(2987, 1000)*R(36, 10) < 0)

section("Proposition 4.7.1 [prop:dual]: (40) [eq:fz]")
g1, g2 = symbols("g1 g2", real=True)
gam = g1 + I*g2                                     # gamma_v = conj(v_-)/v_+, x = |gamma_v|^2
xg = g1**2 + g2**2
Fa, Fb = a_p + a_m*gam, b_p + b_m*gam
Ycs = symbols("Y_c")
identity("|F_a - i Y_c F_b|^2 = |F_a|^2 + Y_c^2 |F_b|^2 - 2 Y_c Im(F_a conj(F_b))",
         absq(Fa - I*Ycs*Fb), absq(Fa) + Ycs**2*absq(Fb) - 2*Ycs*(Fa*conj(Fb) - conj(Fa)*Fb)/(2*I))
identity("Im(F_a conj(F_b)) = -(a_+ b_- - a_- b_+) Im(gamma_v)", (Fa*conj(Fb) - conj(Fa)*Fb)/(2*I), -(a_p*b_m - a_m*b_p)*g2)
identity("|F_a|^2 - (a_+ a_-/(b_+ b_-)) |F_b|^2 = (a_+ b_- - a_- b_+)(a_+/b_- - x a_-/b_+)",
         absq(Fa) - (a_p*a_m/(b_p*b_m))*absq(Fb), (a_p*b_m - a_m*b_p)*(a_p/b_m - xg*a_m/b_p))
identity("(a_+ b_- - a_- b_+) a_+/b_- = 4y a_+ b_+ = m_+ for (27), since b_+ b_- = S varpi and a_+ b_- - a_- b_+ = 4 S y varpi", (ap*bm - am*bp)*ap/bm, 4*y*ap*bp)
identity("(a_+ b_- - a_- b_+) a_-/b_+ = 4y a_- b_- = m_-", (ap*bm - am*bp)*am/bp, 4*y*am*bm)
identity("m_0 = 8 S y Y_c varpi = 2 Y_c (a_+ b_- - a_- b_+)", 8*Sx*y*Ycs*varpi, 2*Ycs*(ap*bm - am*bp))
Fa_, Fb_ = ap + am*gam, bp + bm*gam
identity("(40): |F_*|^2 = (a_+ a_-/(b_+ b_-) + Y_c^2) |b_+ + b_- gamma_v|^2 + m_+ - m_- x + m_0 Im(gamma_v)  (with (27))",
         absq(Fa_ - I*Ycs*Fb_), (ap*am/(bp*bm) + Ycs**2)*absq(Fb_) + 4*y*ap*bp - 4*y*am*bm*xg + 8*Sx*y*Ycs*varpi*g2)
K0, K1, Kp, Km, mP, mM = symbols("K_0 K_1 K_+ K_- m_+ m_-", positive=True)
identity("K_0 (1+x)^2 - (1+x)(m_+ - m_- x) - K_1 x = K_+ x^2 + (K_- + K_+ - K_1) x + K_- for K_- = K_0 - m_+, K_+ = K_0 + m_-",
         K0*(1 + x)**2 - (1 + x)*(mP - mM*x) - K1*x, (K0 + mM)*x**2 + ((K0 - mP) + (K0 + mM) - K1)*x + (K0 - mP))
identity("K_+ x^2 + (K_- + K_+ - K_1) x + K_- = (sqrt(K_+) x - sqrt(K_-))^2 + x((sqrt(K_-) + sqrt(K_+))^2 - K_1)",
         Kp**2*x**2 + (Km**2 + Kp**2 - K1)*x + Km**2, (Kp*x - Km)**2 + x*((Km + Kp)**2 - K1))
identity("Lemma D.1(d): a_+ a_-/(b_+ b_-) = (c^2 eta_0^2 - 4 S y^2)/S = E_3/S", ap*am/(bp*bm), E3/Sx)

section("Lemma D.1 [lem:dualconst] and Lemma D.2 [lem:box]")
chi = symbols("chi")
npl = (1 + chi)/2 + sqrt(chi - Sx*(1 + chi)**2/4)/c
nmi = (1 - chi)**2/(4*c**2*npl)
identity("(a) (N_+/r)^2 - (1 + chi_Z)/2 = (delta + s sin(theta))/Z - delta/Z = s sin(theta)/Z for chi_Z = S/Z, delta = (Z + S)/2",
         ((Zs + Sx)/2 + s*sig)/Zs - (1 + Sx/Zs)/2, s*sig/Zs)
identity("(a) c^2 (s sin(theta)/Z)^2 = S (Z - delta^2)/Z^2 = chi_Z - S(1 + chi_Z)^2/4 when c^2 sin^2(theta) = Z - delta^2",
         Sx*(Zs - ((Zs + Sx)/2)**2)/Zs**2, Sx/Zs - Sx*(1 + Sx/Zs)**2/4)
identity("(a) N_+ N_-/r^2 = (delta - S)/(cZ) = (1 - chi_Z)/(2c)", ((Zs + Sx)/2 - Sx)/(c*Zs), (1 - Sx/Zs)/(2*c))
identity("(a) n_+(chi) n_-(chi) = (1 - chi)^2/(4c^2)", npl*nmi, (1 - chi)**2/(4*c**2))
identity("(a) d/dchi [chi - S(1 + chi)^2/4] = 1 - S(1 + chi)/2", sp.diff(chi - Sx*(1 + chi)**2/4, chi), 1 - Sx*(1 + chi)/2)
identity("(a) chi - S(1 + chi)^2/4 - (chi - S) = S(1 - chi)(3 + chi)/4, nonnegative for chi <= 1", chi - Sx*(1 + chi)**2/4 - (chi - Sx), Sx*(1 - chi)*(3 + chi)/4)
xh = symbols("x_h")
h_p = (c*xh + 2*s*y)/(xh + 4*Sx*t + 4*s*c*y)**2
h_m = (c*xh - 2*s*y)/(xh + 4*Sx*t - 4*s*c*y)**2
identity("(b) E_0 +- s E_1 = eta_0 + 4St +- 4scy", (E0 + s*E1) + I*(E0 - s*E1), (eta0 + 4*Sx*t + 4*s*c*y) + I*(eta0 + 4*Sx*t - 4*s*c*y))
identity("(b) m_+ = 4y a_+ b_+ = 4sy (N_+/r)^2 h_+(eta_0, t, y)", 4*y*ap*bp, 4*s*y*(Np/r)**2*h_p.subs(xh, eta0))
identity("(b) m_- = 4y a_- b_- = 4sy (N_-/r)^2 h_-(eta_0, t, y)", 4*y*am*bm, 4*s*y*(Nm/r)**2*h_m.subs(xh, eta0))
identity("(c) E_2 = (eta_0 + 4St)^2 - 16 S c^2 y^2", E2, (eta0 + 4*Sx*t)**2 - 16*Sx*c**2*y**2)
Lm, vg = symbols("Lambda varsigma", positive=True)
Gcal = Lm*(Lm - 4*vg)/(Lm**2 + 8*Sx*Lm + 16*Sx - 16*c**2*vg)
subsG = {eta: t*Lm + 2*t, s: t*sqrt(vg)}            # eta_0 = t Lambda, S = t^2 varsigma_t, so chi_Z = 4 varsigma_t/Lambda
RG = [(c, 1 - t**2*vg), (y, 1 - t**2)]
rel_identity("(d) C = 2sc eta_0 varpi = s eta_0 (1 - chi_Z)/E_2 = (s/eta_0) G(Lambda, varsigma_t) for eta_0 = t Lambda, varsigma_t = S/t^2  (c^2 = 1 - S, y^2 = 1 - t^2)",
             (s*eta0*(1 - 4*vg/Lm)/E2).subs(subsG), (s/eta0*Gcal).subs(subsG), RG)
rel_identity("(d) K_1 = 4 C^2 (E_3/S + Y_c^2) = 4 c^2 G^2 (1 - varsigma_t (4y^2 - Y_c^2)/(c^2 Lambda^2))  (S/eta_0^2 = varsigma_t/Lambda^2)",
             (4*(s/eta0*Gcal)**2*(E3/Sx + Yc**2)).subs(subsG), (4*c**2*Gcal**2*(1 - vg*(4*y**2 - Yc**2)/(c**2*Lm**2))).subs(subsG), RG)
Dp = xh + 4*Sx*t + 4*s*c*y
Dm = xh + 4*Sx*t - 4*s*c*y
mq = 4*c**2 - 1
rel_identity("Lemma D.2: D_+^3 dh_+/dx = -cx + 4S(ct - sy)  (c^2 = 1 - S)", Dp**3*sp.diff(h_p, xh), -c*xh + 4*Sx*(c*t - s*y), RC)
rel_identity("Lemma D.2: D_-^3 dh_-/dx = -cx + 4S(ct + sy)", Dm**3*sp.diff(h_m, xh), -c*xh + 4*Sx*(c*t + s*y), RC)
rel_identity("Lemma D.2: D_+^3 dh_+/dt = -8S(cx + 2sy)", Dp**3*sp.diff(h_p, t), -8*Sx*(c*xh + 2*s*y), RC)
rel_identity("Lemma D.2: D_-^3 dh_-/dt = -8S(cx - 2sy)", Dm**3*sp.diff(h_m, t), -8*Sx*(c*xh - 2*s*y), RC)
rel_identity("Lemma D.2: D_+^3 dh_+/dy = -2s(mx - 4St + 4scy) with m = 4c^2 - 1", Dp**3*sp.diff(h_p, y), -2*s*(mq*xh - 4*Sx*t + 4*s*c*y), RC)
rel_identity("Lemma D.2: D_-^3 dh_-/dy = +2s(mx - 4St - 4scy)", Dm**3*sp.diff(h_m, y), 2*s*(mq*xh - 4*Sx*t - 4*s*c*y), RC)
Gden = Lm**2 + 8*Sx*Lm + 16*Sx - 16*c**2*vg
Ncal = Lm**2*(2*Sx + vg) + 8*(Lm - 2*vg)*(Sx - c**2*vg)
rel_identity("Lemma D.2: dG/dvarsigma = -4 Lambda (Lambda(Lambda - 4) + 12 S Lambda + 16 S)/den^2  (c^2 = 1 - S)",
             sp.diff(Gcal, vg), -4*Lm*(Lm*(Lm - 4) + 12*Sx*Lm + 16*Sx)/Gden**2, RC)
identity("Lemma D.2: dG/dLambda = 4 N(Lambda, varsigma)/den^2 with N = Lambda^2 (2S + varsigma) + 8(Lambda - 2 varsigma)(S - c^2 varsigma)",
         sp.diff(Gcal, Lm), 4*Ncal/Gden**2)
identity("Lemma D.2: dN/dLambda = 2[varsigma (Lambda - 4c^2) + 2S(Lambda + 2)]", sp.diff(Ncal, Lm), 2*(vg*(Lm - 4*c**2) + 2*Sx*(Lm + 2)))
ta, La, ya = symbols("t_a Lambda_a y_a", positive=True)
identity("Lemma D.2: E_{2,a} = E_a^- (eta_{0,a} + 4 S t_a + 4 s c y_a)",
         (ta*La + 4*Sx*ta)**2 - 16*Sx*c**2*ya**2, (ta*La + 4*Sx*ta - 4*s*c*ya)*(ta*La + 4*Sx*ta + 4*s*c*ya))

section("Proposition C.2 [prop:slicebounds]: the identities in its proof")
identity("((1 + c) delta - S)/Z = (1 + c)/2 - (1 - c) S/(2Z) for delta = (Z + S)/2", ((1 + c)*(Zs + Sx)/2 - Sx)/Zs, (1 + c)/2 - (1 - c)*Sx/(2*Zs))
identity("Z = t^2 Lambda/4 = (t sqrt(Lambda)/2)^2 and E_0 = eta_0 (1 + 4S/Lambda) for eta_0 = t Lambda", t**2*Lm/4 + I*(t*Lm + 4*Sx*t), (t*sqrt(Lm)/2)**2 + I*t*Lm*(1 + 4*Sx/Lm))
identity("epsilon_w <= s eta/(c eta_0) = s(1 + 2/Lambda)/c for eta = eta_0 + 2t, Lambda = eta_0/t", s*eta/(c*eta0), s*(1 + 2/Lam)/c)
identity("artanh(8d/7) - artanh(d) = artanh(u_d) with u_d = (8d/7 - d)/(1 - 8d^2/7) = d/(7 - 8d^2)  (Lemma 4.2.1(c))",
         (R(8, 7)*d - d)/(1 - R(8, 7)*d**2), d/(7 - 8*d**2))
Aj, Bj = symbols("A_j B_j", positive=True)
# g_j = (A_j - B_j y)/t with y = sqrt(1 - t^2), y' = -t/y: g_j' = B_j/y - (A_j - B_j y)/t^2
rel_identity("g_j'(t) = B_j/y - (A_j - B_j y)/t^2 = (B_j/y - A_j)/t^2  (y^2 = 1 - t^2)", Bj/y - (Aj - Bj*y)/t**2, (Bj/y - Aj)/t**2, [(y, 1 - t**2)])
identity("phi(t)^2 = (1 - t^2)/(t(2 - 2t)^3) = (1 + t)/(8t(1 - t)^2)", (1 - t**2)/(t*(2 - 2*t)**3), (1 + t)/(8*t*(1 - t)**2))
identity("d/dt [(1 + t)/(t(1 - t)^2)] = (2t^2 + 3t - 1)/(t^2 (1 - t)^3)", sp.diff((1 + t)/(t*(1 - t)**2), t), (2*t**2 + 3*t - 1)/(t**2*(1 - t)**3))
aQ, bQ, Ss = symbols("a b S_", positive=True)
identity("d/dS [(1 - aS)/(7 - bS)] = (b - 7a)/(7 - bS)^2  (negative when b = 8 dbar^2 < 7a = 7 * 5.894)", sp.diff((1 - aQ*Ss)/(7 - bQ*Ss), Ss), (bQ - 7*aQ)/(7 - bQ*Ss)**2)
identity("d/dS [S(1 - aS)/(1 - bS)^2] = (1 + (b - 2a) S)/(1 - bS)^3  (a = 5.894, b = dbar^2)", sp.diff(Ss*(1 - aQ*Ss)/(1 - bQ*Ss)**2, Ss), (1 + (bQ - 2*aQ)*Ss)/(1 - bQ*Ss)**3)

print("\n%d checks, all passed." % COUNT[0] if not FAIL else "\nFAILED: %d of %d checks" % (len(FAIL), COUNT[0]))
sys.exit(1 if FAIL else 0)
