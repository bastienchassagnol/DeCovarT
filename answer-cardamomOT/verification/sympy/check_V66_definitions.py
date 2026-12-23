# /// script
# requires-python = ">=3.10"
# dependencies = ["sympy==1.14.0", "mpmath"]
# ///
"""V66: definitions of the lexicon (article/glossary.tex) used in
article/decovart.tex (Methods, Steps 2-4) and article/decovart-appendix.tex.

V66a: Zyskind-Kruskal (Kruskal 1968; McAleer 1992): if col(X) is spanned by
eigenvectors of S, OLS and GLS coincide for every y; for a generic X they
do not.
V66b: one estimable function g'beta: its OLS estimate is the BLUE iff
S X (X'X)^-1 g lies in col(X); a g that satisfies it has OLS/GLS variance
ratio 1 while the full condition fails, another g has a ratio > 1.
V66c: congruence keeps the split: B'(I_Mah + I_cov)B = B'I_Mah B + B'I_cov B.
V66d: the Wilson bounds solve (p_hat - p)^2 = z^2 p(1-p)/R (score-test
inversion) and lie in [0, 1].
V66e: MSE of lambda T + (1 - lambda) U for theta, with E U = theta,
Var U = v and a fixed target T: lambda^2 (T - theta)^2 + (1 - lambda)^2 v
(bias^2 + variance); minimised at lambda* = v / {(T - theta)^2 + v}.
V66f: for an orthonormal basis B of T = {t : 1't = 0},
B (B'IB)^-1 B' is the Moore-Penrose inverse of P I P, P = B B' (congruence
inverts on T; projection alone does not invert).
V66g: Figure 2 design: with unit variances, every mixture of 2 x 2
correlation matrices has eigenvectors (1, 1) and (1, -1); the mean difference
(-2, 2) is one, so constrained OLS and GLS coincide (Zyskind condition with
one free coordinate).
V66h: y ~ N(c mu p, phi S_W(p)), S_W linear in p: without the simplex
constraint the Fisher information of (c, phi, p) is singular along the
scaling direction (-c, -phi, p); restricted to the tangent space of the
constraint (Stoica and Ng 1998, Proposition 1) it is non-singular.
"""

from __future__ import annotations

import sympy as sp


def _rec(id_, claim, kind, status, detail, tex_line, detail_full=None):
    return {
        "id": id_,
        "claim": claim,
        "kind": kind,
        "status": status,
        "detail": detail,
        "detail_full": detail if detail_full is None else detail_full,
        "tex_line": tex_line,
    }


def _zero(expr) -> bool:
    if isinstance(expr, sp.MatrixBase):
        return all(_zero(e) for e in expr)
    e = sp.simplify(expr)
    if e == 0:
        return True
    return sp.cancel(sp.together(sp.expand(expr))) == 0


def _ols(X):
    return (X.T * X).inv() * X.T


def _gls(X, S):
    Si = S.inv()
    return (X.T * Si * X).inv() * X.T * Si


def _fisher(dm, dS, S):
    """Slepian-Bangs: I_ab = dm_a' S^-1 dm_b + 1/2 tr(S^-1 dS_a S^-1 dS_b)."""
    Si = S.inv()
    k = len(dm)
    out = sp.zeros(k, k)
    for a in range(k):
        for b in range(k):
            out[a, b] = (dm[a].T * Si * dm[b])[0] + sp.Rational(1, 2) * (
                Si * dS[a] * Si * dS[b]).trace()
    return out


def run():
    out = []

    # Orthogonal matrix with rational entries (Cayley transform of a skew A).
    A = sp.Matrix([[0, 1, 2, 0], [-1, 0, 1, 3], [-2, -1, 0, 1], [0, -3, -1, 0]])
    I4 = sp.eye(4)
    Q = (I4 - A) * (I4 + A).inv()
    assert _zero(Q.T * Q - I4)
    S = Q * sp.diag(1, 2, 5, 7) * Q.T

    # V66a ----------------------------------------------------------------------
    X_eig = Q[:, :2] * sp.Matrix([[2, 1], [1, 3]])  # spans two eigenvectors
    X_gen = sp.Matrix([[1, 0], [2, 1], [0, 3], [1, 1]])
    ok_a1 = _zero(_ols(X_eig) - _gls(X_eig, S))
    ok_a2 = not _zero(_ols(X_gen) - _gls(X_gen, S))
    out.append(_rec(
        "V66a",
        "Zyskind--Kruskal: OLS equals GLS for every $y$ when $\\mathrm{col}(X)$ "
        "is spanned by eigenvectors of $S$, not for a generic $X$",
        "exact", "pass" if (ok_a1 and ok_a2) else "fail",
        f"eigenvector design: {ok_a1}; generic design differs: {ok_a2}", "",
    ))

    # V66b ----------------------------------------------------------------------
    X = sp.Matrix.hstack(Q[:, 0], sp.Matrix([1, 2, 0, 1]))
    XtX = X.T * X
    cov_ols = _ols(X) * S * _ols(X).T
    cov_gls = (X.T * S.inv() * X).inv()
    P_X = X * XtX.inv() * X.T

    def cond_and_ratio(g):
        v = S * X * XtX.inv() * g
        resid = v - P_X * v
        ratio = (g.T * cov_ols * g)[0] / (g.T * cov_gls * g)[0]
        return _zero(resid), sp.nsimplify(sp.simplify(ratio))

    g_ok = XtX * sp.Matrix([1, 0])  # X (X'X)^-1 g = first eigenvector
    g_bad = sp.Matrix([0, 1])
    c1, r1 = cond_and_ratio(g_ok)
    c2, r2 = cond_and_ratio(g_bad)
    full = _zero(_ols(X) - _gls(X, S))
    ok_b = c1 and _zero(r1 - 1) and (not c2) and float(r2) > 1 and not full
    out.append(_rec(
        "V66b",
        "One function $g^{\\top}\\beta$: OLS is the BLUE iff "
        "$SX(X^{\\top}X)^{-1}g\\in\\mathrm{col}(X)$",
        "exact", "pass" if ok_b else "fail",
        f"satisfying $g$: condition {c1}, ratio {r1}; other $g$: condition {c2}, "
        f"ratio {float(r2):.4f}; full condition holds: {full}", "",
    ))

    # V66c ----------------------------------------------------------------------
    a = sp.symbols("a0:6", real=True)
    b_ = sp.symbols("b0:6", real=True)
    sym = lambda s: sp.Matrix([[s[0], s[1], s[2]], [s[1], s[3], s[4]],
                               [s[2], s[4], s[5]]])
    B3 = sp.Matrix([[1, 1], [-1, 1], [0, -2]]) * sp.diag(1 / sp.sqrt(2),
                                                         1 / sp.sqrt(6))
    ok_c = _zero(B3.T * (sym(a) + sym(b_)) * B3
                 - (B3.T * sym(a) * B3 + B3.T * sym(b_) * B3))
    out.append(_rec(
        "V66c", "Congruence keeps the split $I^{\\mathrm{Mah}}+I^{\\mathrm{cov}}$",
        "exact", "pass" if ok_c else "fail", f"{ok_c}", "",
    ))

    # V66d ----------------------------------------------------------------------
    p, ph, z, R = sp.symbols("p p_hat z R", positive=True)
    sols = sp.solve(sp.Eq((ph - p) ** 2, z**2 * p * (1 - p) / R), p)
    centre = (ph + z**2 / (2 * R)) / (1 + z**2 / R)
    half = z * sp.sqrt(ph * (1 - ph) / R + z**2 / (4 * R**2)) / (1 + z**2 / R)
    wil = [centre - half, centre + half]
    ok_d1 = all(any(_zero(sp.expand(s - w)) or
                    abs(float((s - w).subs({ph: sp.Rational(3, 10), z: 2, R: 50})))
                    < 1e-12 for s in sols) for w in wil)
    inside = True
    for phv in [0, sp.Rational(1, 100), sp.Rational(95, 100), 1]:
        lo, hi = [float(w.subs({ph: phv, z: sp.Rational(196, 100), R: 1000}))
                  for w in wil]
        inside = inside and (-1e-15 <= lo <= hi <= 1 + 1e-15)
    out.append(_rec(
        "V66d",
        "Wilson bounds are the roots of $(\\hat p-p)^2=z^2p(1-p)/R$ and stay "
        "in $[0,1]$",
        "exact", "pass" if (ok_d1 and inside) else "fail",
        f"roots match: {ok_d1}; inside [0,1] at $\\hat p\\in\\{{0,0.01,0.95,1\\}}$: "
        f"{inside}", "",
    ))

    # V66e ----------------------------------------------------------------------
    lam, T, th, v = sp.symbols("lambda T theta v", real=True)
    # E[(lam T + (1-lam) U - th)^2] with E U = th, E U^2 = v + th^2.
    EU, EU2 = th, v + th**2
    mse = sp.expand(lam**2 * T**2 + 2 * lam * (1 - lam) * T * EU
                    + (1 - lam) ** 2 * EU2 - 2 * th * (lam * T + (1 - lam) * EU)
                    + th**2)
    target = lam**2 * (T - th) ** 2 + (1 - lam) ** 2 * v
    lam_star = sp.solve(sp.diff(target, lam), lam)[0]
    ok_e = _zero(mse - target) and _zero(lam_star - v / ((T - th) ** 2 + v))
    out.append(_rec(
        "V66e",
        "Shrinkage MSE $=\\lambda^2(T-\\theta)^2+(1-\\lambda)^2v$ "
        "(bias$^2$ + variance), minimised at $v/\\{(T-\\theta)^2+v\\}$",
        "exact", "pass" if ok_e else "fail", f"{ok_e}", "",
    ))

    # V66f ----------------------------------------------------------------------
    Inum = sp.Matrix([[3, 1, 0], [1, 2, 1], [0, 1, 4]])
    P = B3 * B3.T
    lhs = B3 * (B3.T * Inum * B3).inv() * B3.T
    ok_f1 = _zero(lhs - (P * Inum * P).pinv())
    ok_f2 = not _zero(lhs - Inum.inv())
    out.append(_rec(
        "V66f",
        "Congruence inverts on the tangent space: "
        "$B(B^{\\top}IB)^{-1}B^{\\top}=(PIP)^{+}$, $P=BB^{\\top}$",
        "exact", "pass" if (ok_f1 and ok_f2) else "fail",
        f"equals $(PIP)^+$: {ok_f1}; differs from $I^{{-1}}$: {ok_f2}", "",
    ))

    # V66g ----------------------------------------------------------------------
    r1_, r2_, p1 = sp.symbols("rho1 rho2 p1", real=True)
    Rm = lambda r: sp.Matrix([[1, r], [r, 1]])
    Smix = p1 * Rm(r1_) + (1 - p1) * Rm(r2_)
    d = sp.Matrix([-2, 2])
    ok_g1 = _zero(Smix * d - (1 - (p1 * r1_ + (1 - p1) * r2_)) * d)
    ok_g2 = _zero(Smix * sp.Matrix([1, 1])
                  - (1 + p1 * r1_ + (1 - p1) * r2_) * sp.Matrix([1, 1]))
    Xd = d  # one free coordinate after the constraint: z - mu p0 = d u + e
    ok_g3 = _zero(_ols(Xd) - _gls(Xd, Smix))
    out.append(_rec(
        "V66g",
        "Figure 2: the mean difference $(-2,2)$ is an eigenvector of every "
        "mixture covariance, so constrained OLS equals GLS",
        "exact", "pass" if (ok_g1 and ok_g2 and ok_g3) else "fail",
        f"eigenvectors: {ok_g1 and ok_g2}; OLS = GLS: {ok_g3}", "",
    ))

    # V66h ----------------------------------------------------------------------
    mu = sp.Matrix([[3, 1], [1, 2], [2, 4]])
    S1 = sp.Matrix([[2, 1, 0], [1, 3, 1], [0, 1, 2]])
    S2 = sp.Matrix([[1, 0, 0], [0, 2, -1], [0, -1, 3]])
    c0, phi0 = sp.Rational(3), sp.Rational(2)
    p0 = sp.Matrix([sp.Rational(1, 3), sp.Rational(2, 3)])
    SW = p0[0] * S1 + p0[1] * S2
    S = phi0 * SW
    zG = sp.zeros(3, 1)
    dm = [mu * p0, zG, c0 * mu[:, 0], c0 * mu[:, 1]]  # d/dc, d/dphi, d/dp1, d/dp2
    dS = [sp.zeros(3, 3), SW, phi0 * S1, phi0 * S2]
    Ifull = _fisher(dm, dS, S)
    orbit = sp.Matrix([-c0, -phi0, p0[0], p0[1]])
    ok_h1 = _zero(Ifull * orbit) and Ifull.det() == 0
    # Tangent space of 1'p = 1 in (c, phi, p): basis of {t : t_p1 + t_p2 = 0}.
    U = sp.Matrix([[1, 0, 0], [0, 1, 0], [0, 0, 1 / sp.sqrt(2)],
                   [0, 0, -1 / sp.sqrt(2)]])
    ok_h2 = sp.simplify((U.T * Ifull * U).det()) != 0
    out.append(_rec(
        "V66h",
        "Without $\\mathbf 1^{\\top}p=1$ the information of $(c,\\phi,p)$ is "
        "singular along $(-c,-\\phi,p)$; on the tangent space it is not",
        "exact", "pass" if (ok_h1 and ok_h2) else "fail",
        f"null along the scaling orbit: {ok_h1}; $U^{{\\top}}IU$ non-singular: "
        f"{ok_h2}", "",
    ))
    return out


if __name__ == "__main__":
    import json

    print(json.dumps(run(), indent=2, default=str))
