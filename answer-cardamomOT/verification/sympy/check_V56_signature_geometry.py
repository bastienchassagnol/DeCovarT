# /// script
# requires-python = ">=3.10"
# dependencies = ["sympy==1.14.0"]
# ///
"""V56: geometry of a cellGeometry-style signature (vignette 03-1).

Derivation routes (nothing is copied from the vignettes):
* V56a: with the sphere-scaled signature H = Phi G, Omega = diag(1/||H_.j||^2),
  projection A = Y_e' H Omega and spillover S = H' H Omega, the compensated
  amounts T = A S^-1 equal the least-squares coefficients of Y_e on H, i.e.
  weighted least squares of Y on G with gene weights e_g^2 = 1/||G_g.||^2.
* V56b: S is similar to the cosine Gram C = Omega^(1/2) H'H Omega^(1/2) of
  the columns of H (unit diagonal): same characteristic polynomial, so the
  spillover eigenvalues, and their ratio, are those of the cosine matrix of
  the cell-type vectors; S = I iff the columns of H are orthogonal.
"""

from __future__ import annotations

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


def run():
    out = []
    G = sp.Matrix([[5, 1, 0], [2, 4, 1], [0, 1, 6], [3, 3, 1], [1, 0, 2]])  # m = 5 genes, n = 3 types
    y = sp.Matrix(sp.symbols("y1:6"))
    e = [1 / sp.sqrt(sum(v ** 2 for v in G.row(g))) for g in range(G.rows)]
    Phi = sp.diag(*e)
    H = Phi * G
    Ye = Phi * y
    Om = sp.diag(*[1 / (H.col(j).T * H.col(j))[0, 0] for j in range(H.cols)])
    A = Ye.T * H * Om
    S = H.T * H * Om
    T = A * S.inv()
    wls = ((G.T * Phi ** 2 * G).inv() * G.T * Phi ** 2 * y).T
    ok_a = all(sp.simplify(d) == 0 for d in (T - wls))
    ok_a &= all(sp.simplify(S[j, j] - 1) == 0 for j in range(S.cols))
    out.append(_rec(
        "V56a",
        r"With sphere-scaled genes $\mathbf H=\boldsymbol\Phi\mathbf G$, projection $\mathbf A=\boldsymbol Y_e^\top\mathbf H\boldsymbol\Omega$ and spillover $\mathbf S=\mathbf H^\top\mathbf H\boldsymbol\Omega$ (unit diagonal), the compensated amounts $\mathbf A\mathbf S^{-1}$ are the weighted least-squares coefficients of $\boldsymbol y$ on $\mathbf G$ with gene weights $1/\lVert\mathbf G_{g\cdot}\rVert^2$",
        "exact", ok_a, r"$5$ genes, $3$ types, rational signature, symbolic bulk",
    ))
    Omh = sp.diag(*[sp.sqrt(Om[j, j]) for j in range(Om.rows)])
    C = Omh * H.T * H * Omh
    lam = sp.Symbol("lam")
    ok_b = sp.simplify(S.charpoly(lam).as_expr() - C.charpoly(lam).as_expr()) == 0
    ok_b &= all(sp.simplify(C[j, j] - 1) == 0 for j in range(C.cols))
    Ho = sp.Matrix([[2, 0], [0, 3], [0, 0]])
    So = Ho.T * Ho * sp.diag(*[1 / (Ho.col(j).T * Ho.col(j))[0, 0] for j in range(2)])
    ok_b &= So == sp.eye(2)
    out.append(_rec(
        "V56b",
        r"The spillover $\mathbf S=\mathbf H^\top\mathbf H\boldsymbol\Omega$ is similar to the cosine matrix $\boldsymbol\Omega^{1/2}\mathbf H^\top\mathbf H\boldsymbol\Omega^{1/2}$ of the cell-type vectors (same characteristic polynomial, unit diagonal), and equals $\mathbf I$ for orthogonal cell-type vectors",
        "exact", ok_b, r"same signature as V56a; orthogonal $3\times2$ example",
    ))
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
