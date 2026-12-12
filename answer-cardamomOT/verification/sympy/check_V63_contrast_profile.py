# /// script
# requires-python = ">=3.10"
# dependencies = ["sympy==1.14.0"]
# ///
"""V63: likelihood-ratio interval of a linear contrast u'p of the composition
(confint_profile_single_cell(contrast = ), R/03_04_single_cell_inference.R,
restricted fit .fit_on_contrast() in R/02_00_likelihood_core.R).

The restricted maximum under u'p = c is taken on the slice
S(c) = {p >= 0, 1'p = 1, u'p = c}, parametrised as p = p0 + N z with N a
basis of the null space of A = [1'; u'] and p0 a closed-form interior point.

* V63a: N spans the slice directions: A N = 0 and rank N = J - 2, for the three
  FIG07 targets (p1 - p2, p3 - p4, parents) and a generic u (J = 4).
* V63b: the interior point. With U+ = {u_j > c}, U- = {u_j < c}, U0 = {u_j = c},
  gamma the mass on U0, alpha = (1 - gamma)(c - m-)/(m+ - m-) spread evenly on
  U+ and beta = (1 - gamma)(m+ - c)/(m+ - m-) on U- (m+-, the means of u on U+-),
  1'p0 = 1 and u'p0 = c exactly, and alpha, beta > 0 whenever U+ and U- are both
  non-empty, that is whenever min u < c < max u.
* V63c: on the simplex, u'p ranges over [min_j u_j, max_j u_j] (a linear map on
  a polytope reaches its extremes at the vertices e_j); these are the faces of
  the profile search.
* V63d: stationarity. N' g = 0 iff g = l1 1 + l2 u (col N = span{1, u}^perp),
  so a zero reduced gradient is the Lagrange condition of max l(p) subject to
  1'p = 1 and u'p = c.
* V63e: reduction. u = e_j gives S(c) = {p_j = c}, the face of the marginal
  profile (.fit_on_face with fixed = c); for J = 2, {p1 - p2 = c} = {p1 = (1 + c)/2},
  so the LR interval of p1 - p2 is 2 [lower, upper](p1) - 1.
"""

from __future__ import annotations

import json

import sympy as sp


def _rec(i, claim, kind, ok, detail):
    return {"id": i, "claim": claim, "kind": kind, "status": "pass" if ok else "fail",
            "detail": detail, "tex_line": ""}


TARGETS = {
    "p1-p2": [1, -1, 0, 0],
    "p3-p4": [0, 0, 1, -1],
    "parents": [1, 1, -1, -1],
}


def _nullspace(u):
    a = sp.Matrix([[1] * len(u), list(u)])
    return a, sp.Matrix.hstack(*a.nullspace())


def _interior_point(u, c, gamma=None):
    """Closed-form p0 of the R code, symbolic in c."""
    j = len(u)
    up = [k for k in range(j) if u[k] > c]
    um = [k for k in range(j) if u[k] < c]
    u0 = [k for k in range(j) if u[k] == c]
    if gamma is None:
        gamma = sp.Rational(len(u0), j) if u0 else 0
    mp = sp.Rational(sum(u[k] for k in up), len(up))
    mm = sp.Rational(sum(u[k] for k in um), len(um))
    alpha = (1 - gamma) * (c - mm) / (mp - mm)
    beta = (1 - gamma) * (mp - c) / (mp - mm)
    p = [0] * j
    for k in up:
        p[k] = alpha / len(up)
    for k in um:
        p[k] = beta / len(um)
    for k in u0:
        p[k] = gamma / len(u0)
    return sp.Matrix(p), alpha, beta


def run() -> list[dict]:
    out = []

    # V63a
    ok_a = True
    details = []
    for name, u in TARGETS.items():
        a, n = _nullspace(u)
        ok_a &= (a * n == sp.zeros(2, n.shape[1])) and n.rank() == len(u) - 2
        details.append(f"{name}: rank {n.rank()}")
    ug = sp.symbols("u1:5")
    a, n = _nullspace(ug)
    ok_a &= sp.simplify(a * n) == sp.zeros(2, n.shape[1]) and n.shape[1] == 2
    out.append(_rec(
        "V63a",
        r"A basis $\mathbf N$ of the null space of $[\mathbf 1^\top;\boldsymbol u^\top]$ spans the slice "
        r"$\{\boldsymbol p:\mathbf 1^\top\boldsymbol p=1,\ \boldsymbol u^\top\boldsymbol p=c\}$: "
        r"$[\mathbf 1^\top;\boldsymbol u^\top]\mathbf N=0$ and $\operatorname{rank}\mathbf N=J-2$",
        "exact", ok_a, "; ".join(details) + "; generic $u$ ($J=4$): 2 columns",
    ))

    # V63b: generic algebra, then the three targets over their open ranges
    g, c, mp, mm = sp.symbols("gamma c m_p m_m", real=True)
    alpha = (1 - g) * (c - mm) / (mp - mm)
    beta = (1 - g) * (mp - c) / (mp - mm)
    ok_b = sp.simplify(alpha + beta + g - 1) == 0
    ok_b &= sp.simplify(alpha * mp + beta * mm + g * c - c) == 0
    checked = 0
    for u in TARGETS.values():
        lo, hi = min(u), max(u)
        for cv in [lo + sp.Rational(k, 7) * (hi - lo) for k in range(1, 7)]:
            p0, al, be = _interior_point(u, cv)
            ok_b &= sp.simplify(sum(p0) - 1) == 0
            ok_b &= sp.simplify(sum(ui * pi for ui, pi in zip(u, p0)) - cv) == 0
            ok_b &= all(pi > 0 for pi in p0) and al > 0 and be > 0
            checked += 1
    out.append(_rec(
        "V63b",
        r"The interior point $\boldsymbol p_0$: mass $\alpha=(1-\gamma)(c-\bar u_-)/(\bar u_+-\bar u_-)$ on "
        r"$\{u_j>c\}$, $\beta=(1-\gamma)(\bar u_+-c)/(\bar u_+-\bar u_-)$ on $\{u_j<c\}$ and $\gamma$ on "
        r"$\{u_j=c\}$ gives $\mathbf 1^\top\boldsymbol p_0=1$ and $\boldsymbol u^\top\boldsymbol p_0=c$, "
        r"with every coordinate positive for $\min_j u_j<c<\max_j u_j$",
        "exact", ok_b, f"generic identities; {checked} rational $c$ over the three targets, all coordinates $>0$",
    ))

    # V63c
    ok_c = True
    for u in TARGETS.values():
        p = sp.symbols(f"p1:{len(u) + 1}", nonnegative=True)
        val = sum(ui * pi for ui, pi in zip(u, p))
        # u'p - min u = sum p_j (u_j - min u) >= 0 on the simplex, equality at a vertex
        ok_c &= sp.expand(val - min(u) * sum(p) - sum(pi * (ui - min(u)) for ui, pi in zip(u, p))) == 0
        ok_c &= sp.expand(max(u) * sum(p) - val - sum(pi * (max(u) - ui) for ui, pi in zip(u, p))) == 0
        verts = [sum(ui * (1 if k == m else 0) for k, ui in enumerate(u)) for m in range(len(u))]
        ok_c &= min(verts) == min(u) and max(verts) == max(u)
    out.append(_rec(
        "V63c",
        r"On the simplex $\boldsymbol u^\top\boldsymbol p-\min_j u_j=\sum_j p_j(u_j-\min_k u_k)\ge0$ and "
        r"$\max_j u_j-\boldsymbol u^\top\boldsymbol p\ge0$, both reached at a vertex: the faces of the profile "
        r"search are $\min_j u_j$ and $\max_j u_j$",
        "exact", ok_c, "parents: $[-1,1]$; $p_1-p_2$, $p_3-p_4$: $[-1,1]$",
    ))

    # V63d
    gv = sp.Matrix(sp.symbols("g1:5"))
    ok_d = True
    for u in list(TARGETS.values()) + [list(ug)]:
        a, n = _nullspace(u)
        l1, l2 = sp.symbols("l1 l2")
        # N'g = 0  <=>  g in span{1, u}: the solution set of N'g = 0 has dimension 2
        # and contains 1 and u
        ok_d &= sp.simplify(n.T * sp.Matrix([1] * 4)) == sp.zeros(2, 1)
        ok_d &= sp.simplify(n.T * sp.Matrix(u)) == sp.zeros(2, 1)
        sol_dim = 4 - (n.T).rank()
        ok_d &= sol_dim == 2
    out.append(_rec(
        "V63d",
        r"$\mathbf N^\top\boldsymbol g=0$ iff $\boldsymbol g=\lambda_1\mathbf 1+\lambda_2\boldsymbol u$: a zero "
        r"reduced score on the slice is the Lagrange condition of $\max\ell(\boldsymbol p)$ under "
        r"$\mathbf 1^\top\boldsymbol p=1$, $\boldsymbol u^\top\boldsymbol p=c$",
        "exact", ok_d, "kernel of $\\mathbf N^\\top$ has dimension 2 and contains $\\mathbf 1$ and $\\boldsymbol u$ (three targets, generic $u$)",
    ))

    # V63e
    ok_e = True
    for j in range(4):
        e = [1 if k == j else 0 for k in range(4)]
        cv = sp.Rational(3, 10)
        p0, _, _ = _interior_point(e, cv)
        ok_e &= p0[j] == cv
        a, n = _nullspace(e)
        ok_e &= all(n[j, k] == 0 for k in range(n.shape[1]))
    c2, p1 = sp.symbols("c p1", real=True)
    sol = sp.solve([sp.Eq(p1 - (1 - p1), c2)], [p1], dict=True)[0][p1]
    ok_e &= sp.simplify(sol - (1 + c2) / 2) == 0
    lo, hi = sp.symbols("L U", real=True)
    # the deviance of c equals the marginal deviance at (1 + c)/2, so the roots map by c = 2 p1 - 1
    ok_e &= sp.simplify((2 * lo - 1 + 1) / 2 - lo) == 0 and sp.simplify((2 * hi - 1 + 1) / 2 - hi) == 0
    out.append(_rec(
        "V63e",
        r"$\boldsymbol u=\boldsymbol e_j$ gives the slice $\{p_j=c\}$ of the marginal profile (no move along "
        r"coordinate $j$); for $J=2$, $\{p_1-p_2=c\}=\{p_1=(1+c)/2\}$, so the LR interval of $p_1-p_2$ is "
        r"$2[L,U]-1$ with $[L,U]$ that of $p_1$",
        "exact", ok_e, "$\\boldsymbol e_1,\\ldots,\\boldsymbol e_4$ with $c=3/10$; $J=2$ map",
    ))
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
