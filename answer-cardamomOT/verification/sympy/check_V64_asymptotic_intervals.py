# /// script
# requires-python = ">=3.10"
# dependencies = ["sympy==1.14.0"]
# ///
"""V64: asymptotic intervals in article/decovart.tex (Step 4 and the
Discussion paragraph "Which asymptotics").

V64a: a group-difference interval centred on an estimate with a fixed bias b
and standard error sigma/sqrt(N) has coverage
    C(N) = Phi(z - k sqrt(N)) - Phi(-z - k sqrt(N)),  k = b/sigma,
which decreases with N for every k != 0. This is the mechanism behind the
loss of coverage of MEAD (Xie et al., arXiv v5, Theorem 4, pp. 16-17; Table
5, p. 27): the error of each estimated proportion shrinks with the genes, not
with the individuals.
V64b: k matched to the MEAD coverage 0.927 at N = 86 (Table 5, different group
means, a = 5) predicts the coverage at N = 500 and 1000; compared with 0.861
and 0.810. The model is a one-parameter caricature, so a gap is reported as
a flag, not a failure.
V64c: the delta method of Step 4. For p = softmax(V rho) with V the Helmert
basis (J = 3), the Jacobian J_p = (diag(p) - p p') V has rank J - 1 at an
interior point, and 1' J_p = 0, so J_p I^{-1} J_p' has zero row sums: the
first-order variance of p lies in the tangent space of the simplex.
"""

from __future__ import annotations

import sympy as sp


def _rec(id_, claim, kind, status, detail, tex_line, detail_full=None):
    """detail: short text for the ledger table, with $...$ LaTeX (sympy.latex);
    detail_full: the full engine output, kept in ledger.json."""
    return {
        "id": id_,
        "claim": claim,
        "kind": kind,
        "status": status,
        "detail": detail,
        "detail_full": detail if detail_full is None else detail_full,
        "tex_line": tex_line,
    }


def _phi(x):
    return sp.exp(-x**2 / 2) / sp.sqrt(2 * sp.pi)


def _Phi(x):
    return (1 + sp.erf(x / sp.sqrt(2))) / 2


def run() -> list[dict]:
    out: list[dict] = []

    # V64a ------------------------------------------------------------------
    z, k, n = sp.symbols("z k N", positive=True)
    u = k * sp.sqrt(n)
    cov = _Phi(z - u) - _Phi(-z - u)
    deriv = sp.diff(cov, n)
    target = -k / (2 * sp.sqrt(n)) * (_phi(z - u) - _phi(z + u))
    same = sp.simplify(deriv - target) == 0
    ratio = sp.simplify(_phi(z - u) / _phi(z + u))
    ratio_ok = sp.simplify(ratio - sp.exp(2 * z * u)) == 0
    # exp(2 z u) > 1 for z, u > 0, so phi(z - u) > phi(z + u) and dC/dN < 0;
    # C is even in k, so the same holds for k < 0 with |k|.
    km = sp.Symbol("km", negative=True)
    cov_neg = _Phi(z - km * sp.sqrt(n)) - _Phi(-z - km * sp.sqrt(n))
    sym_ok = sp.simplify(cov_neg.subs(km, -k) - cov) == 0
    status = "pass" if (same and ratio_ok and sym_ok) else "fail"
    out.append(_rec(
        "V64a",
        "Coverage of a fixed-bias interval, $C(N)=\\Phi(z-k\\sqrt{N})"
        "-\\Phi(-z-k\\sqrt{N})$, decreases in $N$ for $k\\neq0$",
        "exact", status,
        "$\\partial_N C=-\\frac{k}{2\\sqrt{N}}\\{\\phi(z-k\\sqrt{N})"
        "-\\phi(z+k\\sqrt{N})\\}$ and $\\phi(z-u)/\\phi(z+u)=e^{2zu}>1$; "
        "$C$ is even in $k$",
        "",
        detail_full=f"derivative identity {same}; ratio identity {ratio_ok}; "
                    f"evenness {sym_ok}",
    ))

    # V64b ------------------------------------------------------------------
    zq = sp.sqrt(2) * sp.erfinv(sp.Rational(95, 100))
    kk = sp.Symbol("kk", positive=True)
    cov_k = lambda nn: _Phi(zq - kk * sp.sqrt(nn)) - _Phi(-zq - kk * sp.sqrt(nn))
    k_fit = sp.nsolve(cov_k(86) - sp.Rational(927, 1000), kk, 0.02, prec=30)
    pred = {nn: sp.N(cov_k(nn).subs(kk, k_fit), 6) for nn in (500, 1000)}
    observed = {500: 0.861, 1000: 0.810}
    gap = max(abs(float(pred[nn]) - observed[nn]) for nn in observed)
    status = "pass" if gap < 0.03 else "flag"
    out.append(_rec(
        "V64b",
        "Bias matched to MEAD coverage 0.927 at $N=86$ predicts the drop at "
        "$N=500$ and $1000$ (Table 5: 0.861, 0.810)",
        "numeric", status,
        f"$k={sp.N(k_fit, 4)}$; predicted ${sp.N(pred[500], 3)}$ and "
        f"${sp.N(pred[1000], 3)}$; largest gap ${gap:.3f}$",
        "",
        detail_full=f"k={k_fit}; predicted {pred}; observed {observed}; gap {gap}",
    ))

    # V64c ------------------------------------------------------------------
    r1, r2 = sp.symbols("rho1 rho2", real=True)
    V = sp.Matrix([
        [1 / sp.sqrt(2), 1 / sp.sqrt(6)],
        [-1 / sp.sqrt(2), 1 / sp.sqrt(6)],
        [0, -2 / sp.sqrt(6)],
    ])
    eta = V * sp.Matrix([r1, r2])
    den = sum(sp.exp(e) for e in eta)
    p = sp.Matrix([sp.exp(e) / den for e in eta])
    jac = p.jacobian([r1, r2])
    closed = (sp.diag(*p) - p * p.T) * V
    jac_ok = sp.simplify(jac - closed) == sp.zeros(3, 2)
    colsum_ok = sp.simplify(sp.ones(1, 3) * jac) == sp.zeros(1, 2)
    a, b, c = sp.symbols("a b c", positive=True)
    info_inv = sp.Matrix([[a, c], [c, b]])
    var_p = jac * info_inv * jac.T
    rows_ok = sp.simplify(var_p * sp.ones(3, 1)) == sp.zeros(3, 1)
    rank_at = jac.subs({r1: sp.Rational(1, 3), r2: -sp.Rational(1, 5)}).rank(
        simplify=True)
    status = "pass" if (jac_ok and colsum_ok and rows_ok and rank_at == 2) else "fail"
    out.append(_rec(
        "V64c",
        "Delta method through the inverse ILR transformation: $J_p=(\\mathrm{diag}\\,p-pp^{\\top})V$, "
        "rank $J-1$, and $J_p I^{-1}J_p^{\\top}$ has zero row sums",
        "exact", status,
        f"Jacobian identity {jac_ok}; $1^{{\\top}}J_p=0$: {colsum_ok}; "
        f"zero row sums: {rows_ok}; rank at an interior point: {rank_at}",
        "",
    ))
    return out


if __name__ == "__main__":
    import json

    print(json.dumps(run(), indent=2, default=str))
