# /// script
# requires-python = ">=3.10"
# dependencies = ["sympy==1.14.0"]
# ///
"""V73: covariance of the linearised dynamics
(article/decovart-appendix.tex, Appendix E.1, app:covariance-dynamics).

Linear dynamics dx = Xi (x - m) dt + dW, noise covariance Upsilon dt. The exact
transition over h is x(t+h) - m = e^{Xi h}(x(t) - m) + e, with
Cov e = int_0^h e^{Xi s} Upsilon e^{Xi' s} ds.

V73a: the covariance of that transition, derived at h = 0, follows
dSigma/dt = Xi Sigma + Sigma Xi' + Upsilon, and the solution started from any
Sigma_0 converges to the stationary covariance of V5a.
V73b: one Sigma, two networks: gene 1 activating gene 2 and gene 2 activating
gene 1 give the same stationary covariance, with diagonal noises.
V73c: two genes, det of the linear map Sigma -> Xi Sigma + Sigma Xi' on the
symmetric matrices is 4 tr(Xi) det(Xi): non-zero when Xi is stable, so the
stationary covariance is unique.
"""

from __future__ import annotations

import json

import sympy as sp

R = sp.Rational


def _rec(id_, claim, kind, status, detail, tex_line=""):
    return {"id": id_, "claim": claim, "kind": kind, "status": status,
            "detail": detail, "detail_full": detail, "tex_line": tex_line}


def _zero(a):
    return sp.Matrix(a).applyfunc(sp.simplify).is_zero_matrix


def _stationary(xi, ups):
    s = sp.symbols("s11 s12 s22")
    S = sp.Matrix([[s[0], s[1]], [s[1], s[2]]])
    M = xi * S + S * xi.T + ups
    return S.subs(sp.solve([M[0, 0], M[0, 1], M[1, 1]], s, dict=True)[0])


def run():
    out = []
    a1, a2, q1, q2, h, u = sp.symbols("a1 a2 q1 q2 h u", positive=True)
    b = sp.symbols("b", real=True)

    # V73a: a1 != a2 in the exponential, symbolic start -------------------
    xi = sp.Matrix([[-a1, 0], [b, -a2]])
    ups = sp.diag(q1, q2)
    # e^{Xi h}, checked against its defining equation
    def expo(t):
        return sp.Matrix([
            [sp.exp(-a1 * t), 0],
            [b * (sp.exp(-a1 * t) - sp.exp(-a2 * t)) / (a2 - a1),
             sp.exp(-a2 * t)]])
    is_exp = (_zero(expo(h).diff(h) - xi * expo(h))
              and _zero(expo(h).subs(h, 0) - sp.eye(2)))
    c = sp.symbols("c11 c12 c22", real=True)
    S0 = sp.Matrix([[c[0], c[1]], [c[1], c[2]]])
    noise = (expo(u) * ups * expo(u).T).applyfunc(
        lambda e: sp.integrate(sp.expand(e), (u, 0, h)))
    St = expo(h) * S0 * expo(h).T + noise
    ode = _zero(St.diff(h).subs(h, 0) - (xi * S0 + S0 * xi.T + ups))
    lim = St.applyfunc(lambda e: sp.limit(sp.expand(e).subs(
        {a1: 1, a2: 3}), h, sp.oo))
    Sinf = _stationary(xi, ups)
    conv = _zero(lim - Sinf.subs({a1: 1, a2: 3}))
    v5a = _zero(sp.Matrix([Sinf[0, 0] - q1 / (2 * a1),
                           Sinf[0, 1] - b * q1 / (2 * a1 * (a1 + a2))]))
    ok = is_exp and ode and conv and v5a
    out.append(_rec("V73a", "The covariance of the linearised dynamics follows "
                    "dSigma/dt = Xi Sigma + Sigma Xi' + Upsilon and converges "
                    "to the stationary solution of V5a", "exact",
                    "pass" if ok else "fail",
                    f"exact transition, G = 2: exponential {is_exp}, derivative "
                    f"{ode}, limit at decays 1 and 3 {conv}, V5a {v5a}"))

    # V73b ----------------------------------------------------------------
    fwd = _stationary(sp.Matrix([[-1, 0], [R(1, 2), -1]]), sp.eye(2))
    rev = _stationary(sp.Matrix([[-1, R(4, 9)], [0, -1]]),
                      sp.diag(R(8, 9), R(9, 8)))
    ok = fwd == rev and fwd.is_positive_definite
    out.append(_rec("V73b", "Two networks with opposite directions share one "
                    "stationary covariance", "exact", "pass" if ok else "fail",
                    "decays 1; 1 to 2 of strength 1/2 with noises 1, 1; 2 to 1 "
                    "of strength 4/9 with noises 8/9, 9/8: both give "
                    f"{fwd.tolist()}"))

    # V73c ----------------------------------------------------------------
    x = sp.symbols("x11 x12 x21 x22", real=True)
    X = sp.Matrix([[x[0], x[1]], [x[2], x[3]]])
    M = X * S0 + S0 * X.T
    L = sp.Matrix([M[0, 0], M[0, 1], M[1, 1]]).jacobian(sp.Matrix(c))
    ok = sp.expand(L.det() - 4 * X.trace() * X.det()) == 0
    out.append(_rec("V73c", "The stationary covariance is unique when the "
                    "regime is stable", "exact", "pass" if ok else "fail",
                    "G = 2: determinant of the linear map 4 tr(Xi) det(Xi), "
                    "negative when both eigenvalues have a negative real part"))
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, default=str))
