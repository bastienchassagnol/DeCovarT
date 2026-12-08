# /// script
# requires-python = ">=3.10"
# dependencies = ["sympy==1.14.0"]
# ///
"""V58: closed form of the single-cell Fisher information of p_1 in the
bivariate toy (vignettes/R3-bivariate-single-cell.qmd, after tbl-scb-fcov).

Derivation route: build V(p_1) = p_1 R_1 + (1 - p_1) R_2 with unit variances
and correlations rho_1, rho_2, take d = (-delta, delta), and compute the two
parts of the Gaussian information from first principles (mean part
d' V^-1 d, covariance part 1/2 tr[(V^-1 dV/dp_1)^2]); compare with the
printed closed forms. V58c evaluates them at the two table entries.
"""
import json

import sympy as sp


def _rec(i, claim, kind, ok, detail):
    return {
        "id": i,
        "claim": claim,
        "kind": kind,
        "status": "pass" if ok else "fail",
        "detail": detail,
        "tex_line": "",
    }


def _parts(p1, r1, r2, delta):
    R = lambda r: sp.Matrix([[1, r], [r, 1]])
    V = p1 * R(r1) + (1 - p1) * R(r2)
    d = sp.Matrix([-delta, delta])
    Vi = V.inv()
    i_mean = (d.T * Vi * d)[0, 0]
    A = Vi * sp.diff(V, p1)
    i_cov = sp.Rational(1, 2) * (A * A).trace()
    return i_mean, i_cov


def _closed(p1, r1, r2, delta):
    rb = p1 * r1 + (1 - p1) * r2
    return 2 * delta**2 / (1 - rb), sp.Rational(1, 2) * (r1 - r2) ** 2 * ((1 + rb) ** -2 + (1 - rb) ** -2)


def run():
    p1, r1, r2, delta = sp.symbols("p1 rho1 rho2 delta", real=True)
    i_mean, i_cov = _parts(p1, r1, r2, delta)
    c_mean, c_cov = _closed(p1, r1, r2, delta)
    out = [
        _rec(
            "V58a",
            r"Mean part: $\boldsymbol d^\top\boldsymbol V^{-1}\boldsymbol d=2\delta^2/(1-\bar\varrho)$, $\bar\varrho=p_1\varrho_1+p_2\varrho_2$",
            "exact", sp.simplify(i_mean - c_mean) == 0,
            r"symbolic $p_1,\varrho_1,\varrho_2,\delta$; $\boldsymbol d=(-\delta,\delta)$, unit variances",
        ),
        _rec(
            "V58b",
            r"Covariance part: $\tfrac12\operatorname{tr}[(\boldsymbol V^{-1}(\boldsymbol R_1-\boldsymbol R_2))^2]=\tfrac12(\varrho_1-\varrho_2)^2[(1+\bar\varrho)^{-2}+(1-\bar\varrho)^{-2}]$",
            "exact", sp.simplify(i_cov - c_cov) == 0,
            r"symbolic $p_1,\varrho_1,\varrho_2$",
        ),
    ]
    vals = []
    for pp, want in [(sp.Rational(1, 2), sp.Rational(24, 100)), (sp.Rational(17, 20), sp.Rational(58, 100))]:
        at = {p1: pp, r1: sp.Rational(-4, 5), r2: sp.Rational(4, 5), delta: 2}
        m, c = sp.simplify(i_mean.subs(at)), sp.simplify(i_cov.subs(at))
        f = sp.nsimplify(c / (m + c))
        vals.append((pp, m, c, f, abs(sp.N(f) - want) < sp.Rational(5, 1000)))
    out.append(_rec(
        "V58c",
        r"At $(\varrho_1,\varrho_2)=(-0.8,0.8)$, $\delta=2$: $f_{\mathrm{cov}}=0.24$ (balanced) and $0.58$ ($p_1=0.85$), as in the table",
        "numeric", all(v[-1] for v in vals),
        "; ".join(rf"$p_1={v[0]}$: $I_{{\mathrm{{mean}}}}={sp.latex(v[1])}$, $I_{{\mathrm{{cov}}}}={sp.latex(v[2])}$, $f={float(v[3]):.4f}$" for v in vals),
    ))
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
