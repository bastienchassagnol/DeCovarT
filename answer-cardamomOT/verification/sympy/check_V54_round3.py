# /// script
# requires-python = ">=3.10"
# dependencies = ["sympy==1.14.0"]
# ///
"""V54: identifiability bounds, the barycentre effect of the population law,
the Cramer-Rao gain of a rank-one information term, the spiked-subspace
cosine, and the volume-only (VII) arm of the matched core (vignettes
R2-matched-core, R4-reference-estimation, 04-3).

Derivation routes (nothing is copied from the vignettes):
* V54a: free parameters of Sigma = B B' + Psi after removing the d(d-1)/2
  rotations of B, against the G(G+1)/2 of an unrestricted covariance; the
  Ledermann inequality (G - d)^2 >= G + d, its root (2G + 1 - sqrt(8G + 1))/2,
  checked against brute force for G = 1..80; the isotropic bound d <= G - 1.
* V54b: Celeux-Govaert covariance counts rebuilt from volume (1 or K),
  shape (d - 1 per shape matrix) and orientation (d(d-1)/2 per orthogonal
  matrix) for the 14 models, equal to Table 1 (p. 784) with beta = d(d+1)/2.
* V54c: rank of the within-type scatter of C draws and of the pooled scatter
  (random rational draws, sympy rank): a sampling check, not a proof.
* V54d: population law with equal covariances: expected log-likelihood along
  p0 + eps d from the Gaussian KL formula; no eps^2 term from the variance at
  the barycentre, a negative eps^4 term; an eps^2 term away from it; the
  single-cell variance channel constant.
* V54e: trace of the inverse after a rank-one information term
  (Sherman-Morrison), and a 2 x 2 example where a one-third trace share
  lowers the Cramer-Rao trace by 0.3% or by 97% depending on its direction.
* V54f: asymptotic squared cosine of a sample spike eigenvector,
  c^2 = (1 - g/(l-1)^2) / (1 + g/(l-1)): zero at the threshold
  l - 1 = sqrt(g), in [0, 1] above it, one as g -> 0.
* V54g: volume-only arm Sigma_W,j = kappa (1 + t a_j) I with a = A w: the
  single-cell tangent covariance information is (G/2) t^2 w w' (rank one),
  t(f) solves the share equation, and the population law (Sigma_B,j =
  Sigma_W,j / (n0 p0_j)) has the same mean and four times the covariance
  information, so f_pop = 4f / (1 + 3f).
"""

from __future__ import annotations

import json
import random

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


def _helmert3():
    a = sp.Matrix([[1, 1], [-1, 1], [0, -2]])
    return sp.Matrix.hstack(a[:, 0] / sp.sqrt(2), a[:, 1] / sp.sqrt(6))


def run():
    out = []
    G, d, K = sp.symbols("G d K", positive=True)

    # V54a: factor-model bounds.
    unrestricted = G * (G + 1) / 2
    diag_params = G * d + G - d * (d - 1) / 2
    iso_params = G * d + 1 - d * (d - 1) / 2
    slack_diag = sp.expand(2 * (unrestricted - diag_params))
    ok_a = sp.simplify(slack_diag - ((G - d) ** 2 - (G + d))) == 0
    root = sp.solve(sp.Eq((G - d) ** 2, G + d), d)
    small = (2 * G + 1 - sp.sqrt(8 * G + 1)) / 2
    ok_a &= any(sp.simplify(r - small) == 0 for r in root)
    brute = []
    for g in range(1, 81):
        best = max([k for k in range(0, g + 1) if (g - k) ** 2 >= g + k])
        closed = int(sp.floor(sp.Rational(2 * g + 1, 2) - sp.sqrt(8 * g + 1) / 2))
        brute.append(best == max(closed, 0))
    ok_a &= all(brute)
    ok_a &= int(sp.floor(small.subs(G, 6))) == 3
    slack_iso = sp.factor(sp.expand(unrestricted - iso_params))
    ok_a &= sp.simplify(slack_iso - ((G - d) * (G - d + 1) / 2 - 1)) == 0
    ok_a &= sp.simplify(slack_iso.subs(d, G - 1)) == 0
    ok_a &= sp.simplify(slack_iso.subs(d, G)) < 0
    out.append(_rec(
        "V54a",
        r"Factor model $BB^\top+\Psi$: with diagonal $\Psi$, $d$ factors are identifiable only if $(G-d)^2\ge G+d$, i.e. $d\le\lfloor(2G+1-\sqrt{8G+1})/2\rfloor$ ($3$ for $G=6$); with $\Psi=\sigma^2I$, $d\le G-1$",
        "exact", ok_a,
        rf"$2(\beta-p_{{\rm diag}})={sp.latex(sp.factor(slack_diag))}$; brute force $G=1..80$ agrees; isotropic slack ${sp.latex(slack_iso)}$, zero at $d=G-1$",
    ))

    # V54b: Celeux-Govaert counts from volume, shape and orientation.
    beta = d * (d + 1) / 2
    vol = {"E": 1, "V": K}
    shape = {"I": 0, "E": d - 1, "V": K * (d - 1)}
    orient = {"I": 0, "E": d * (d - 1) / 2, "V": K * d * (d - 1) / 2}
    table1 = {
        "EEE": beta, "VEE": beta + K - 1, "EVE": beta + (K - 1) * (d - 1),
        "VVE": beta + (K - 1) * d, "EEV": K * beta - (K - 1) * d,
        "VEV": K * beta - (K - 1) * (d - 1), "EVV": K * beta - (K - 1),
        "VVV": K * beta, "EEI": d, "VEI": d + K - 1, "EVI": K * d - K + 1,
        "VVI": K * d, "EII": 1, "VII": K,
    }
    bad = []
    for name, expected in table1.items():
        built = vol[name[0]] + shape[name[1] if name[1] != "I" else "I"] + orient[name[2]]
        if name[1:] == "II":
            built = vol[name[0]]
        if sp.simplify(built - expected) != 0:
            bad.append(name)
    ok_b = not bad
    out.append(_rec(
        "V54b",
        r"The 14 Celeux--Govaert covariance models, counted from volume ($1$ or $K$), shape ($d-1$ each) and orientation ($d(d-1)/2$ each), have the free-parameter numbers of Table 1 of Celeux and Govaert (1995), $\beta=d(d+1)/2$",
        "exact", ok_b, "all 14 models agree" if ok_b else f"mismatch: {bad}",
    ))

    # V54c: scatter ranks (sampling check).
    rng = random.Random(20261201)

    def scatter(c, g):
        x = sp.Matrix(c, g, lambda i, j: sp.Rational(rng.randint(-50, 50), rng.randint(1, 9)))
        centred = x - sp.ones(c, 1) * (sp.ones(1, c) * x) / c
        return centred.T * centred

    ok_c = True
    cases = []
    for c, g in [(3, 6), (6, 6), (7, 6), (10, 5), (4, 8)]:
        r = scatter(c, g).rank()
        ok_c &= r == min(c - 1, g)
        cases.append(f"C={c},G={g}: {r}")
    pooled = scatter(3, 7) + scatter(3, 7) + scatter(3, 7)
    ok_c &= pooled.rank() == min(3 * 2, 7)
    pooled2 = scatter(4, 7) + scatter(4, 7) + scatter(4, 7)
    ok_c &= pooled2.rank() == 7
    out.append(_rec(
        "V54c",
        r"The scatter of $C$ draws in $\mathbb R^G$ has rank $\min(C-1,G)$ and the pooled scatter of $J$ types rank $\min(\sum_j(C_j-1),G)$: a covariance family needing one type's scatter inverse needs $C_j\ge G+1$, a shared covariance $\sum_j(C_j-1)\ge G$",
        "rational-sampling", ok_c, "; ".join(cases) + "; pooled 3x(C=3), G=7: rank 6; 3x(C=4): rank 7",
    ))

    # V54d: the variance channel of the population law at the barycentre.
    eps, s0, nd2, a = sp.symbols("epsilon s_0 n_d a", positive=True)
    # E log-lik of N(m, v I_G) under N(m0, v0 I_G), variance part only.
    def var_part(v, v0):
        return -sp.Rational(1, 2) * G * (sp.log(v) + v0 / v)
    # s(p0 + eps d) = s0 + eps^2 ||d||^2 (p0 . d = 0); away from p0 a linear term.
    at_p0 = sp.series(var_part(s0 + eps**2 * nd2, s0) - var_part(s0, s0), eps, 0, 6).removeO()
    ok_d = sp.simplify(at_p0.coeff(eps, 2)) == 0
    ok_d &= sp.simplify(at_p0.coeff(eps, 4) + G * nd2**2 / (4 * s0**2)) == 0
    away = sp.series(var_part(s0 + 2 * a * eps + eps**2 * nd2, s0) - var_part(s0, s0), eps, 0, 3).removeO()
    ok_d &= sp.simplify(away.coeff(eps, 2) + G * (2 * a) ** 2 / (4 * s0**2)) == 0
    p1, p2 = sp.symbols("p1 p2")
    p = sp.Matrix([p1, p2, 1 - p1 - p2])
    gap = sp.expand((p.T * p)[0, 0] - sp.Rational(1, 3))
    ok_d &= sp.simplify(gap - ((p - sp.ones(3, 1) / 3).T * (p - sp.ones(3, 1) / 3))[0, 0]) == 0
    kappa = sp.symbols("kappa", positive=True)
    s_w = sum(p[j] * kappa for j in range(3))
    ok_d &= sp.simplify(sp.diff(s_w, p1)) == 0 and sp.simplify(sp.diff(s_w, p2)) == 0
    out.append(_rec(
        "V54d",
        r"Population law, equal covariances: $\lVert\boldsymbol p\rVert^2=1/J+\lVert\boldsymbol p-\boldsymbol p_0\rVert^2$ is smallest at the barycentre; along $\boldsymbol p_0+\epsilon\boldsymbol d$ the variance term of the expected log-likelihood has no $\epsilon^2$ term and the $\epsilon^4$ term $-G\epsilon^4\lVert\boldsymbol d\rVert^4/(4s_0^2)$, while away from $\boldsymbol p_0$ it has the $\epsilon^2$ term of the Fisher information; the single-cell variance $\sum_jp_j\kappa$ does not depend on $\boldsymbol p$",
        "series", ok_d,
        rf"at $p_0$: ${sp.latex(sp.simplify(at_p0))}$; away: $\epsilon^2$ coefficient ${sp.latex(sp.simplify(away.coeff(eps, 2)))}$",
    ))

    # V54e: Cramer-Rao trace after a rank-one information term.
    a11, a12, a22, c, v1, v2 = sp.symbols("a11 a12 a22 c v1 v2", real=True)
    A = sp.Matrix([[a11, a12], [a12, a22]])
    v = sp.Matrix([v1, v2])
    lhs = (A.inv() - (A + c * v * v.T).inv()).trace()
    rhs = c * (v.T * A.inv() ** 2 * v)[0, 0] / (1 + c * (v.T * A.inv() * v)[0, 0])
    ok_e = sp.simplify(lhs - rhs) == 0
    Am = sp.diag(100, 1)
    cc = sp.Rational(101, 2)
    share = cc / (Am.trace() + cc)
    drop_aligned = 1 - (Am + cc * sp.diag(1, 0)).inv().trace() / Am.inv().trace()
    drop_orth = 1 - (Am + cc * sp.diag(0, 1)).inv().trace() / Am.inv().trace()
    ok_e &= share == sp.Rational(1, 3)
    ok_e &= abs(sp.N(drop_aligned) - 0.0033) < 5e-4 and abs(sp.N(drop_orth) - 0.97) < 0.01
    out.append(_rec(
        "V54e",
        r"A rank-one information term $c\boldsymbol v\boldsymbol v^\top$ lowers $\mathrm{tr}\,\mathbf I^{-1}$ by $c\,\boldsymbol v^\top\mathbf I^{-2}\boldsymbol v/(1+c\,\boldsymbol v^\top\mathbf I^{-1}\boldsymbol v)$: with a one-third trace share the Cram\'er--Rao trace falls by $0.3\%$ along a well-identified direction and by $97\%$ along a poorly identified one",
        "exact", ok_e,
        rf"$\mathbf I=\mathrm{{diag}}(100,1)$, $c=101/2$: trace share ${sp.latex(share)}$, drop {sp.N(drop_aligned, 3)} (along $e_1$) and {sp.N(drop_orth, 3)} (along $e_2$)",
    ))

    # V54f: spiked-eigenvector squared cosine.
    l, g = sp.symbols("ell gamma", positive=True)
    c2 = (1 - g / (l - 1) ** 2) / (1 + g / (l - 1))
    ok_f = sp.simplify(c2.subs(l, 1 + sp.sqrt(g))) == 0
    ok_f &= sp.limit(c2, g, 0) == 1
    samples = [(sp.Rational(7), sp.Rational(1, 10)), (sp.Rational(4), sp.Rational(1)),
               (sp.Rational(4), sp.Rational(20)), (sp.Rational(7), sp.Rational(20))]
    vals = []
    for lv, gv in samples:
        val = c2.subs({l: lv, g: gv})
        above = lv - 1 > sp.sqrt(gv)
        vals.append(f"l={lv},g={gv}: {sp.N(val, 3)}")
        ok_f &= (0 <= val <= 1) if above else (val <= 0)
    out.append(_rec(
        "V54f",
        r"Spiked covariance (spike $\ell$ in units of the residual, $\gamma=G/C_j$): the squared cosine between the sample and the true eigenvector, $c^2=(1-\gamma/(\ell-1)^2)/(1+\gamma/(\ell-1))$, is zero at the threshold $\ell-1=\sqrt\gamma$, lies in $[0,1]$ above it and tends to one as $\gamma\to0$",
        "exact", ok_f, "; ".join(vals) + " (non-positive below the threshold: no alignment)",
    ))

    # V54g: volume-only (VII) arm.
    t, n, n0, k_, w1, w2 = sp.symbols("t n n_0 kappa w1 w2", positive=True)
    Ah = _helmert3()
    w = sp.Matrix([w1, w2])
    avec = Ah * w
    lam = [1 + t * avec[j] for j in range(3)]
    pp = sp.Matrix(sp.symbols("q1:4"))
    p0 = {pp[j]: sp.Rational(1, 3) for j in range(3)}
    s_sc = sum(pp[j] * k_ * lam[j] for j in range(3))
    grad_sc = [sum(sp.diff(s_sc, pp[j]) * Ah[j, r] for j in range(3)) for r in range(2)]
    info_sc = sp.Matrix(2, 2, lambda r, q: G / 2 * grad_sc[r] * grad_sc[q] / s_sc**2).subs(p0)
    ok_g = sp.simplify(s_sc.subs(p0) - k_) == 0
    ok_g &= sp.simplify(info_sc - G / 2 * t**2 * w * w.T).is_zero_matrix
    ok_g &= sp.simplify(info_sc.det()) == 0
    s_pop = sum(pp[j] ** 2 * 3 * k_ * lam[j] / n0 for j in range(3))
    grad_pop = [sum(sp.diff(s_pop, pp[j]) * Ah[j, r] for j in range(3)) for r in range(2)]
    info_pop = sp.Matrix(2, 2, lambda r, q: G / 2 * grad_pop[r] * grad_pop[q] / s_pop**2).subs(p0)
    ok_g &= sp.simplify(s_pop.subs(p0) - k_ / n0) == 0
    ok_g &= sp.simplify(info_pop - 4 * info_sc).is_zero_matrix
    f, M1 = sp.symbols("f M_1", positive=True)
    share_eq = sp.Eq(f, (G / 2 * t**2) / (G / 2 * t**2 + n0 * M1 / k_))
    t_closed = sp.sqrt(2 * f * n0 * M1 / ((1 - f) * k_ * G))
    ok_g &= sp.simplify(share_eq.rhs.subs(t, t_closed) - f) == 0
    cov_pop = 4 * f / (1 - f)
    f_pop = sp.simplify(cov_pop / (cov_pop + 1))
    ok_g &= sp.simplify(f_pop - 4 * f / (1 + 3 * f)) == 0
    out.append(_rec(
        "V54g",
        r"Volume-only arm $\boldsymbol\Sigma_{W,j}=\kappa(1+ta_j)\mathbf I$, $\boldsymbol a=\mathbf A\boldsymbol w$, $\lVert\boldsymbol w\rVert=1$: $\boldsymbol S_W(\boldsymbol p_0)=\kappa\mathbf I$; the tangent covariance information is $(G/2)t^2\boldsymbol w\boldsymbol w^\top$ (rank one); $t=\sqrt{2fn_0M_1/((1-f)\kappa G)}$ gives the share $f$ at $n_0$; the population law has four times this information, so $f_{\rm pop}=4f/(1+3f)$",
        "exact", ok_g, r"$G$, $t$, $\kappa$, $n_0$, $\boldsymbol w$ symbolic; Helmert $\mathbf A$",
    ))
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
