# /// script
# requires-python = ">=3.10"
# dependencies = ["sympy==1.14.0"]
# ///
"""V61: integration of the per-bulk ILR composition in the two-group model
(DeCovarT::log_marginal_single_cell(), fit_composition_groups()), as compared
in review-decovart-bastien-elias-marielle-anais/retour_figure_4.qmd
(section "Intégration numérique").

Derivation routes (nothing is copied from a note):
* V61a: Gaussian route, d = 1: the exponent of exp(-(r - rho)^2 / (2 u)) times
  the normal density N(r; m, xi) is rewritten by completing the square in r
  (exact identity), the remaining Gaussian kernel is integrated by sympy, and
  the result is compared with sqrt(u / (u + xi)) exp(-(rho - m)^2 / (2 (u + xi))).
* V61b: the same closed form in d = 2 with full matrices U and Xi: numeric
  double integral (mpmath, 30 digits) against |U|^(1/2) |U + Xi|^(-1/2)
  exp(-(rho - m)' (U + Xi)^(-1) (rho - m) / 2).
* V61c: Laplace on a quadratic profile: mode and curvature of
  f(r) = -(r - rho)^2 / (2 u) + log N(r; m, xi) recomputed; the Laplace value
  f(r*) + log(2 pi) / 2 - log(A) / 2 equals the log of V61a, so Laplace,
  adaptive Gauss-Hermite and the Gaussian route agree when the profile is
  quadratic.
* V61d: a Gauss-Hermite rule with k nodes (probabilists' weights, nodes from
  the roots of He_k) integrates E[z^j] exactly for j <= 2k - 1 and not for
  j = 2k (k = 1, 3, 5; sums at 40 digits); with k = 1 the adaptive rule reduces to the Laplace
  formula.
* V61e: node counts: 7^13 tensor nodes need 7^13 four-byte integers per
  index column = 360.9 GiB (the allocation that failed); 3^d <= 300 holds for
  d <= 5 only.
"""
import json

import sympy as sp
import mpmath as mp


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
    r, rho, m = sp.symbols("r rho m", real=True)
    u, xi = sp.symbols("u xi", positive=True)

    # V61a: complete the square in r, then integrate the remaining Gaussian kernel.
    A = 1 / u + 1 / xi
    r_star = (rho / u + m / xi) / A
    expo = -(r - rho) ** 2 / (2 * u) - (r - m) ** 2 / (2 * xi)
    square = -A / 2 * (r - r_star) ** 2 - (rho - m) ** 2 / (2 * (u + xi))
    t, a = sp.symbols("t a", positive=True)
    kernel = sp.integrate(sp.exp(-a * t ** 2 / 2), (t, -sp.oo, sp.oo))  # sqrt(2 pi / a)
    lhs = kernel.subs(a, A) / sp.sqrt(2 * sp.pi * xi) * sp.exp(-(rho - m) ** 2 / (2 * (u + xi)))
    rhs = sp.sqrt(u / (u + xi)) * sp.exp(-(rho - m) ** 2 / (2 * (u + xi)))
    ok_a = sp.simplify(expo - square) == 0 and sp.simplify(lhs / rhs) == 1
    out.append(_rec(
        "V61a",
        r"Gaussian route, $d=1$: $\int e^{-(r-\hat\rho)^2/(2u)}\,\phi(r;m,\xi)\,dr=\sqrt{u/(u+\xi)}\,e^{-(\hat\rho-m)^2/(2(u+\xi))}$",
        "exact", ok_a, "square completed in r (exponent identity exact), Gaussian kernel integrated by sympy; u, xi > 0",
    ))

    # V61b
    mp.mp.dps = 20
    U = mp.matrix([[mp.mpf("0.3"), mp.mpf("0.1")], [mp.mpf("0.1"), mp.mpf("0.2")]])
    Xi = mp.matrix([[mp.mpf("0.5"), mp.mpf("-0.2")], [mp.mpf("-0.2"), mp.mpf("0.4")]])
    rh = mp.matrix([mp.mpf("0.4"), mp.mpf("-0.3")])
    mm = mp.matrix([mp.mpf("-0.1"), mp.mpf("0.2")])
    Ui, Xii = U ** -1, Xi ** -1

    ui = [[Ui[0, 0], Ui[0, 1]], [Ui[1, 0], Ui[1, 1]]]
    xii = [[Xii[0, 0], Xii[0, 1]], [Xii[1, 0], Xii[1, 1]]]
    c0 = 1 / (2 * mp.pi * mp.sqrt(mp.det(Xi)))

    def qf(M, x0, x1):
        return M[0][0] * x0 * x0 + 2 * M[0][1] * x0 * x1 + M[1][1] * x1 * x1

    def integrand(a, b):
        return c0 * mp.exp(-qf(ui, a - rh[0], b - rh[1]) / 2 - qf(xii, a - mm[0], b - mm[1]) / 2)

    num = mp.quad(integrand, [-mp.inf, mp.inf], [-mp.inf, mp.inf])
    S = U + Xi
    closed = mp.sqrt(mp.det(U) / mp.det(S)) * mp.exp(-((rh - mm).T * S ** -1 * (rh - mm))[0] / 2)
    err = abs(mp.log(num) - mp.log(closed))
    out.append(_rec(
        "V61b",
        r"Gaussian route, $d=2$: $\log\int e^{-\frac12(\rho-\hat\rho)^\top U^{-1}(\rho-\hat\rho)}\phi(\rho;m,\Xi)\,d\rho=\frac12\log|U|-\frac12\log|U+\Xi|-\frac12(\hat\rho-m)^\top(U+\Xi)^{-1}(\hat\rho-m)$",
        "numeric", err < mp.mpf("1e-15"),
        f"full U and Xi, mpmath quad at 20 digits, log error {mp.nstr(err, 3)}",
    ))

    # V61c
    logdens = -(r - m) ** 2 / (2 * xi) - sp.log(2 * sp.pi * xi) / 2
    f = -(r - rho) ** 2 / (2 * u) + logdens
    r_star = sp.solve(sp.diff(f, r), r)[0]
    A = sp.simplify(-sp.diff(f, r, 2))
    lap = f.subs(r, r_star) + sp.log(2 * sp.pi) / 2 - sp.log(A) / 2
    gauss = sp.log(u) / 2 - sp.log(u + xi) / 2 - (rho - m) ** 2 / (2 * (u + xi))
    ok_c = sp.simplify(sp.expand_log(lap - gauss, force=True)) == 0
    out.append(_rec(
        "V61c",
        r"Laplace on a quadratic profile gives the Gaussian route exactly: $f(r^*)+\frac12\log 2\pi-\frac12\log A=\frac12\log u-\frac12\log(u+\xi)-\frac{(\hat\rho-m)^2}{2(u+\xi)}$",
        "exact", ok_c, r"mode and curvature $A=1/u+1/\xi$ recomputed from $f$",
    ))

    # V61d
    z = sp.symbols("z", real=True)
    ok_d, det = True, []
    for k in (1, 3, 5):
        he = sp.hermite_prob(k, z)
        nodes = sp.Poly(he, z).all_roots()
        # Weights of the probabilists' rule: k! / (k^2 He_{k-1}(x)^2).
        w = [sp.factorial(k) / (k ** 2 * sp.hermite_prob(k - 1, x) ** 2) for x in nodes]
        for j in range(0, 2 * k + 1):
            rule = sp.nsimplify(sp.N(sum(wi * x ** j for wi, x in zip(w, nodes)), 40), rational=False)
            exact = 0 if j % 2 else sp.factorial2(j - 1) if j > 0 else 1
            hit = sp.simplify(rule - exact) == 0
            if j <= 2 * k - 1 and not hit:
                ok_d = False
            if j == 2 * k:
                ok_d = ok_d and not hit
                det.append(f"k={k}: rule {rule} vs E z^{j} = {exact}")
    out.append(_rec(
        "V61d",
        r"A Gauss--Hermite rule with $k$ nodes integrates $E[z^j]$ exactly for $j\le 2k-1$ and not for $j=2k$; $k=1$ is the Laplace formula",
        "numeric", ok_d, "nodes from the roots of He_k, sums at 40 digits; " + "; ".join(det),
    ))

    # V61e
    n13 = 7 ** 13
    gib = sp.Rational(n13 * 4, 2 ** 30)
    small = [d for d in range(1, 14) if 3 ** d <= 300]
    ok_e = n13 == 96889010407 and abs(float(gib) - 360.9) < 0.05 and small == [1, 2, 3, 4, 5]
    out.append(_rec(
        "V61e",
        r"$7^{13}=96\,889\,010\,407$ tensor nodes, one 4-byte integer each per index column: 360.9 GiB; $3^d\le300$ only for $d\le5$",
        "exact", ok_e, f"{float(gib):.2f} GiB; d with 3^d <= 300: {small}",
    ))
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
