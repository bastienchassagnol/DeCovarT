# /// script
# requires-python = ">=3.10"
# dependencies = ["sympy==1.14.0"]
# ///
"""V69: Gaussian latent factors and the cell-size axes
(article/decovart-appendix.tex, Appendix E.3).

V69a: mixing keeps the factor form. With loadings Gamma_j (G x q) and diagonal
Psi_j, sum_j p_j (Gamma_j Gamma_j' + Psi_j) = Gamma(p) Gamma(p)' + Psi(p),
Gamma(p) = [sqrt(p_1) Gamma_1, ..., sqrt(p_J) Gamma_J], Psi(p) diagonal.
V69b: the size axes lie in the span of the mean signatures X = mu,
sum_j p_j nu mu_j mu_j' = X K X', K = nu diag(p). For S = E + X K X' and any
K >= 0: the generalised least-squares estimate of beta = c p is that of E; its
variance gains phi K; the residual quadratic form is that of E; and
det S = det E det(I + K X'E^-1 X) >= det E. With the covariance frozen, the
profile log-likelihood therefore decreases with the weight of the size axes,
whatever the truth.
V69c: loadings with Gamma' Psi^-1 X = 0 (Psi common) leave generalised least
squares equal to weighted least squares with weights Psi^-1.
"""

from __future__ import annotations

import json

import sympy as sp

R = sp.Rational


def _rec(id_, claim, kind, status, detail, tex_line=""):
    return {"id": id_, "claim": claim, "kind": kind, "status": status,
            "detail": detail, "detail_full": detail, "tex_line": tex_line}


def _zero(a):
    return sp.Matrix(a).applyfunc(lambda e: sp.cancel(sp.together(e))).is_zero_matrix


def run():
    out = []

    # V69a ----------------------------------------------------------------
    p = sp.symbols("p1:3", positive=True)
    gam = [sp.Matrix(3, 1, sp.symbols(f"g{j}_1:4", real=True)) for j in (1, 2)]
    psi = [sp.diag(*sp.symbols(f"s{j}_1:4", positive=True)) for j in (1, 2)]
    mix = sum((p[j] * (gam[j] * gam[j].T + psi[j]) for j in range(2)),
              sp.zeros(3, 3))
    stack = sp.Matrix.hstack(*[sp.sqrt(p[j]) * gam[j] for j in range(2)])
    rest = (mix - stack * stack.T).applyfunc(sp.simplify)
    ok = rest.is_diagonal() and stack.shape == (3, 2)
    out.append(_rec("V69a", "A mixture of factor covariances is a factor "
                    "covariance with the stacked loadings", "exact",
                    "pass" if ok else "fail",
                    "symbolic, G = 3, J = 2, one factor per type"))

    # V69b ----------------------------------------------------------------
    # nu symbolic, three rational compositions; every identity is a matrix
    # identity in nu, so it holds for every bulk profile y
    nu = sp.symbols("nu", positive=True)
    X = sp.Matrix([[3, 1], [1, 2], [2, 5], [4, 1]])
    E = sp.Matrix([[3, 1, 0, 0], [1, 2, R(1, 2), 0], [0, R(1, 2), 4, 1],
                   [0, 0, 1, 2]])
    Ei = E.inv()
    M = X.T * Ei * X
    vE = M.inv()
    gls = vE * X.T * Ei
    span = inv = same = var = quad = det = pos = True
    for p1 in (R(1, 10), R(1, 2), R(9, 10)):
        w = (p1, 1 - p1)
        K = nu * sp.diag(*w)
        S = E + X * K * X.T
        axes = sum((nu * w[j] * X[:, j] * X[:, j].T for j in range(2)),
                   sp.zeros(4, 4))
        span &= _zero(axes - X * K * X.T)
        Si = (Ei - Ei * X * (K.inv() + M).inv() * X.T * Ei).applyfunc(sp.cancel)
        inv &= _zero(S * Si - sp.eye(4))
        vS = (X.T * Si * X).applyfunc(sp.cancel).inv().applyfunc(sp.cancel)
        same &= _zero(vS * X.T * Si - gls)
        var &= _zero(vS - vE - K)
        res = sp.eye(4) - X * gls          # residual maker of the GLS fit
        quad &= _zero(res.T * (Si - Ei) * res)
        fac = sp.expand((sp.eye(2) + K * M).det())
        det &= sp.expand(S.det() - E.det() * fac) == 0
        pos &= all(c > 0 for c in sp.Poly(fac - 1, nu).all_coeffs()[:-1])
    ok = span and inv and same and var and quad and det and pos
    out.append(_rec("V69b", "Cell-size axes leave the GLS estimate unchanged, "
                    "add phi K to its variance, and lower the frozen-covariance "
                    "likelihood through the determinant only", "exact",
                    "pass" if ok else "fail",
                    f"G = 4, J = 2, symbolic nu, three compositions: span "
                    f"{span}, estimate {same}, variance {var}, quadratic form "
                    f"{quad}, determinant {det}, factor above one {pos}"))

    # V69c ----------------------------------------------------------------
    s = sp.symbols("s1:5", positive=True)
    Psi = sp.diag(*s)
    t = sp.symbols("t", real=True)
    basis = (X.T * Psi.inv()).nullspace()
    g = basis[0] + t * basis[1]
    S2 = Psi + g * g.T
    S2i = Psi.inv() - Psi.inv() * g * g.T * Psi.inv() / (
        1 + (g.T * Psi.inv() * g)[0])
    inv = _zero(S2 * S2i - sp.eye(4))
    lhs = X.T * S2i
    ok = inv and _zero(lhs - X.T * Psi.inv())
    out.append(_rec("V69c", "Factors orthogonal to every signature in the "
                    "metric of Psi^-1: GLS equals WLS", "exact",
                    "pass" if ok else "fail",
                    "G = 4, J = 2, symbolic Psi, one factor in the null space"))
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, default=str))
