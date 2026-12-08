# /// script
# requires-python = ">=3.10"
# dependencies = ["sympy==1.14.0"]
# ///
"""V59: claims behind Fig. 2 (article/scripts/fig02_bivariate_single_cell.*),
panel a (bulk law without normalisation) and panel d (iso-rho_1 paths,
the [0, 1] ceiling of the interval width, the p_1* = 0.99 exclusion and the
locality of the covariance information).

Derivation route: V59a sums m_j = n p_j cells ~ N(mu_j, n R_j) and recomputes
the Fisher information of p_1 for y from first principles; V59b-e start from
the V58 Gaussian information of the single-cell law (derived there).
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


R = lambda r: sp.Matrix([[1, r], [r, 1]])


def _info(mean, cov, p):
    """Gaussian Fisher information of a scalar p: mean part + covariance part."""
    ci = cov.inv()
    dm = sp.diff(mean, p)
    a = ci * sp.diff(cov, p)
    return sp.simplify((dm.T * ci * dm)[0, 0]), sp.simplify(sp.Rational(1, 2) * (a * a).trace())


def run():
    p1, r1, r2, delta, n = sp.symbols("p1 rho1 rho2 delta n", real=True)
    mu1 = sp.Matrix(sp.symbols("mu11 mu21", real=True))
    mu2 = sp.Matrix(sp.symbols("mu12 mu22", real=True))
    out = []

    # V59a: bulk law of the sum, and the same information for y and y / n
    m1, m2 = n * p1, n * (1 - p1)
    mean_y = m1 * mu1 + m2 * mu2
    cov_y = m1 * n * R(r1) + m2 * n * R(r2)
    V = p1 * R(r1) + (1 - p1) * R(r2)
    mean_z = p1 * mu1 + (1 - p1) * mu2
    iy = _info(mean_y, cov_y, p1)
    iz = _info(mean_z, V, p1)
    ok = (sp.simplify(cov_y - n**2 * V) == sp.zeros(2, 2)
          and sp.simplify(mean_y - n * mean_z) == sp.zeros(2, 1)
          and all(sp.simplify(a - b) == 0 for a, b in zip(iy, iz)))
    out.append(_rec(
        "V59a",
        r"$m_j=np_j$ cells $\sim\mathcal N(\boldsymbol\mu_j,n\boldsymbol R_j)$ sum to $\boldsymbol y\sim\mathcal N(n\tilde{\boldsymbol\mu}\boldsymbol p,n^2(p_1\boldsymbol R_1+p_2\boldsymbol R_2))$, with the same $I(p_1)$ as $\boldsymbol y/n$",
        "exact", ok, r"symbolic $n,p_1,\varrho_1,\varrho_2,\boldsymbol\mu_1,\boldsymbol\mu_2$; both information parts compared",
    ))

    # V59b: monotone mean part, covariance part minimised at rho_2 = rho_1
    rb = p1 * r1 + (1 - p1) * r2
    i_mean = 2 * delta**2 / (1 - rb)
    i_cov = sp.Rational(1, 2) * (r1 - r2) ** 2 * ((1 + rb) ** -2 + (1 - rb) ** -2)
    d_mean = sp.simplify(sp.diff(i_mean, r2) - 2 * delta**2 * (1 - p1) / (1 - rb) ** 2) == 0
    zero_at = sp.simplify(i_cov.subs(r2, r1)) == 0 and sp.simplify(sp.diff(i_cov, r2).subs(r2, r1)) == 0
    out.append(_rec(
        "V59b",
        r"$\partial I_{\mathrm{mean}}/\partial\varrho_2=2\delta^2p_2/(1-\bar\varrho)^2>0$; $I_{\mathrm{cov}}\ge0$ vanishes with zero slope at $\varrho_2=\varrho_1$ (fold of the iso-$\varrho_1$ paths)",
        "exact", d_mean and zero_at, r"closed forms of V58; $I_{\mathrm{cov}}=\tfrac12(\varrho_1-\varrho_2)^2\times$ a positive factor",
    ))

    # V59c: the asymptotic LR width exceeds the width of [0, 1] below I = 15.37
    z = sp.sqrt(2) * sp.erfinv(sp.Rational(95, 100))
    i_star = sp.N((2 * z) ** 2, 30)
    out.append(_rec(
        "V59c",
        r"$2z_{0.975}/\sqrt I>1\iff I<(2z_{0.975})^2=15.37$",
        "numeric", abs(i_star - sp.Float("15.3664")) < 1e-3, rf"$(2z_{{0.975}})^2={float(i_star):.4f}$ (30 digits)",
    ))

    # V59d: mass of N(0.99, 1/I) above 1 over the p_1* = 0.99 grid
    grid = [sp.Rational(k, 5) for k in range(-4, 5)]
    vals = [(i_mean + i_cov).subs({p1: sp.Rational(99, 100), delta: 2, r1: a, r2: b}) for a in grid for b in grid]
    lo, hi = min(vals, key=sp.N), max(vals, key=sp.N)
    phi_up = lambda i: 1 - (1 + sp.erf(sp.Rational(1, 100) * sp.sqrt(i) / sp.sqrt(2))) / 2
    mass = (sp.N(phi_up(hi), 20), sp.N(phi_up(lo), 20))
    out.append(_rec(
        "V59d",
        r"For $p_1^\star=0.99$ the Gaussian limit $\mathcal N(p_1^\star,1/I)$ puts 47--49\,\% of its mass above 1 on the whole $(\varrho_1,\varrho_2)$ grid",
        "numeric", 0.465 < mass[0] and mass[1] < 0.495, rf"$I\in[{float(lo):.2f},{float(hi):.2f}]$; mass in $[{float(mass[0]):.4f},{float(mass[1]):.4f}]$",
    ))

    # V59e: locality of the covariance information at the outlier row
    at = {delta: 2, r1: sp.Rational(-4, 5), r2: sp.Rational(4, 5)}
    c99 = sp.N(i_cov.subs(at).subs(p1, sp.Rational(99, 100)), 20)
    c94 = sp.N(i_cov.subs(at).subs(p1, sp.Rational(94, 100)), 20)
    out.append(_rec(
        "V59e",
        r"At $p_1^\star=0.99$, $(\varrho_1,\varrho_2)=(-0.8,0.8)$, $I_{\mathrm{cov}}$ falls by about half when $p_1$ moves 0.05 towards $0.5$",
        "numeric", 0.4 < c94 / c99 < 0.6, rf"$I_{{\mathrm{{cov}}}}(0.99)={float(c99):.2f}$, $I_{{\mathrm{{cov}}}}(0.94)={float(c94):.2f}$, ratio ${float(c94 / c99):.3f}$",
    ))
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
