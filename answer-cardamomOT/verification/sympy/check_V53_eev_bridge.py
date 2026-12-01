# /// script
# requires-python = ">=3.10"
# dependencies = ["sympy==1.14.0"]
# ///
"""V53: the flat-spectrum EEV construction of the matched core (vignettes
R2-matched-core, 04-3 #sec-cs-eev-flat, 02-3 #sec-bridge-fisher).

Derivation routes (nothing is copied from the vignettes):
* V53a: the two block modes H1 = diag(I, -I)/sqrt(G), H2 = [[0, I], [I, 0]]
  / sqrt(G) are traceless, of unit Frobenius norm, orthogonal and
  anticommuting, with H_q^2 = I / G (G = 4 and 20, exact).
* V53b: with orthonormal tangent loadings (rows of squared norm 2/3),
  B_j = a_j1 H1 + a_j2 H2 satisfies B_j^2 = 2/(3G) I, so I + t B_j has the
  eigenvalues 1 +/- t sqrt(2/(3G)) (half each) for every type; the first
  eigenvalue vanishes at t_max = sqrt(3G/2); the condition number at
  t = x t_max is (1 + x)/(1 - x).
* V53c: with S = I, the single-cell Gaussian information at the barycentre,
  computed from the mean and covariance derivatives along the tangent
  basis, is I_mean,T = (n/kappa) A' mu' mu A and I_cov,T = (t^2/2) I_2,
  free of kappa and n (G = 4, symbolic mu, kappa, n, t).
* V53d: solving f = t_l^2 / (n0 M1 / kappa + t_l^2) for kappa gives
  kappa = n0 M1 f / ((1 - f) t_l^2), and then tr I_T(n0) = t_l^2 / f.
* V53e: with Sigma_B,j = Sigma_W,j / (n0 p0_j), the population information
  at p0 has the same mean part as the single-cell one at n = n0 and four
  times its covariance part, so f_pop = 4 f / (1 + 3 f) (G = 4, J = 3).
* V53f: equal covariances sigma^2 I: the population tangent covariance
  information is (2G/||p||^4)(B'p)(B'p)', of rank one, zero at the
  barycentre; the single-cell one is zero everywhere (G = 4 and 6).
* V53g: numbers quoted for the cosine-0.8 Gram, f_max = 0.10, t = 0.7 t_max,
  G = 20: share of the 1-2 contrast in the mean information, directional
  covariance shares, Cramer-Rao standard deviations at n in {100, 10^3, 10^4}.
"""

from __future__ import annotations

import json

import sympy as sp


def _flat_modes(g):
    h = g // 2
    eye, zero = sp.eye(h), sp.zeros(h, h)
    h1 = sp.BlockMatrix([[eye, zero], [zero, -eye]]).as_explicit() / sp.sqrt(g)
    h2 = sp.BlockMatrix([[zero, eye], [eye, zero]]).as_explicit() / sp.sqrt(g)
    return h1, h2


def _helmert3():
    # Orthonormal basis of the plane orthogonal to (1, 1, 1).
    a = sp.Matrix([[1, 1], [-1, 1], [0, -2]])
    return sp.Matrix.hstack(a[:, 0] / sp.sqrt(2), a[:, 1] / sp.sqrt(6))


def _zero(m):
    return all(sp.simplify(x) == 0 for x in m)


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
    A = _helmert3()

    # V53a
    ok_a = True
    for g in (4, 20):
        h1, h2 = _flat_modes(g)
        ok_a &= h1.trace() == 0 and h2.trace() == 0
        ok_a &= sp.simplify((h1 * h1).trace()) == 1 and sp.simplify((h2 * h2).trace()) == 1
        ok_a &= _zero(h1 * h2 + h2 * h1) and sp.simplify((h1 * h2).trace()) == 0
        ok_a &= _zero(h1 * h1 - sp.eye(g) / g) and _zero(h2 * h2 - sp.eye(g) / g)
    out.append(_rec(
        "V53a",
        r"$\mathbf H_1,\mathbf H_2$ traceless, $\lVert\mathbf H_q\rVert_F=1$, $\mathbf H_1\mathbf H_2+\mathbf H_2\mathbf H_1=\mathbf 0$, $\mathbf H_q^2=\mathbf I/G$",
        "exact", ok_a, r"block construction, $G\in\{4,20\}$; residuals $0$",
    ))

    # V53b
    t, x = sp.symbols("t x", positive=True)
    ok_b = all(sp.simplify((A[j, :] * A[j, :].T)[0, 0] - sp.Rational(2, 3)) == 0 for j in range(3))
    for g in (4, 20):
        h1, h2 = _flat_modes(g)
        for j in range(3):
            b = A[j, 0] * h1 + A[j, 1] * h2
            ok_b &= _zero(b * b - sp.Rational(2, 3) / g * sp.eye(g))
            ev = (sp.eye(g) + t * b).eigenvals()
            lam = sp.sqrt(sp.Rational(2, 3) / g)
            ok_b &= set(sp.simplify(k - 1) for k in ev) == {t * lam, -t * lam}
            ok_b &= all(m == g // 2 for m in ev.values())
        gg = sp.Symbol("G", positive=True)
        t_max = sp.solve(sp.Eq(1 - t * sp.sqrt(sp.Rational(2, 3) / gg), 0), t)[0]
        ok_b &= sp.simplify(t_max - sp.sqrt(3 * gg / 2)) == 0
        cond = (1 + x * t_max * sp.sqrt(sp.Rational(2, 3) / gg)) / (1 - x * t_max * sp.sqrt(sp.Rational(2, 3) / gg))
        ok_b &= sp.simplify(cond - (1 + x) / (1 - x)) == 0
    out.append(_rec(
        "V53b",
        r"$\mathbf B_j^2=\tfrac{2}{3G}\mathbf I$: every type has the eigenvalues $1\pm t\sqrt{2/(3G)}$, $t_{\max}=\sqrt{3G/2}$, condition $(1+x)/(1-x)$ at $t=xt_{\max}$",
        "exact", ok_b, r"orthonormal Helmert loadings, $G\in\{4,20\}$, symbolic $t$, $G$, $x$",
    ))

    # V53c: Gaussian information at p0 from derivatives, G = 4.
    g = 4
    h1, h2 = _flat_modes(g)
    kap, n = sp.symbols("kappa n", positive=True)
    mu = sp.Matrix(g, 3, lambda i, j: sp.Symbol(f"m{i}{j}", real=True))
    sig = [kap * (sp.eye(g) + t * (A[j, 0] * h1 + A[j, 1] * h2)) for j in range(3)]
    p0 = [sp.Rational(1, 3)] * 3
    S_p0 = sum((p0[j] * sig[j] for j in range(3)), sp.zeros(g, g))
    V = S_p0 / n
    Vi = V.inv()
    dV = [sum((A[j, r] * sig[j] for j in range(3)), sp.zeros(g, g)) / n for r in range(2)]
    dm = [mu * A[:, r] for r in range(2)]
    I_cov = sp.Matrix(2, 2, lambda r, s: sp.Rational(1, 2) * (Vi * dV[r] * Vi * dV[s]).trace())
    I_mean = sp.Matrix(2, 2, lambda r, s: (dm[r].T * Vi * dm[s])[0, 0])
    ok_c = _zero(S_p0 - kap * sp.eye(g))
    ok_c &= _zero(I_cov - t**2 / 2 * sp.eye(2))
    ok_c &= _zero(I_mean - n / kap * A.T * mu.T * mu * A)
    out.append(_rec(
        "V53c",
        r"$\boldsymbol S=\mathbf I$: $\boldsymbol S_W(\boldsymbol p_0)=\kappa\mathbf I$, $\mathbf I_T^{\mathrm{cov}}=\tfrac{t^2}{2}\mathbf I_2$ (free of $\kappa$ and $n$), $\mathbf I_T^{\mathrm{mean}}=\tfrac{n}{\kappa}\mathbf A^{\top}\tilde{\boldsymbol\mu}^{\top}\tilde{\boldsymbol\mu}\mathbf A$",
        "exact", ok_c, r"Gaussian information from mean and covariance derivatives, $G=4$, symbolic $\tilde{\boldsymbol\mu}$, $\kappa$, $n$, $t$",
    ))

    # V53d
    f, n0, m1, tl = sp.symbols("f n0 M1 t_l", positive=True)
    k_sol = sp.solve(sp.Eq(f, tl**2 / (n0 * m1 / kap + tl**2)), kap)[0]
    ok_d = sp.simplify(k_sol - n0 * m1 * f / ((1 - f) * tl**2)) == 0
    ok_d &= sp.simplify((n0 * m1 / k_sol + tl**2) - tl**2 / f) == 0
    out.append(_rec(
        "V53d",
        r"$\kappa=n_0M_1f/\{(1-f)t_l^2\}$, and then $\operatorname{tr}\mathbf I_T(n_0)=t_l^2/f$, whatever $\tilde{\boldsymbol\mu}$",
        "exact", ok_d, r"solved symbolically in $\kappa$",
    ))

    # V53e: population at p0 with the anchor.
    sig_b = [sig[j] / (n0 * p0[j]) for j in range(3)]
    Vp = sum((p0[j] ** 2 * sig_b[j] for j in range(3)), sp.zeros(g, g))
    Vpi = Vp.inv()
    dVp = [sum((2 * p0[j] * A[j, r] * sig_b[j] for j in range(3)), sp.zeros(g, g)) for r in range(2)]
    Ip_cov = sp.Matrix(2, 2, lambda r, s: sp.Rational(1, 2) * (Vpi * dVp[r] * Vpi * dVp[s]).trace())
    Ip_mean = sp.Matrix(2, 2, lambda r, s: (dm[r].T * Vpi * dm[s])[0, 0])
    ok_e = _zero(Ip_cov - 4 * I_cov) and _zero(Ip_mean - I_mean.subs(n, n0))
    M, C = sp.symbols("M C", positive=True)
    share_sc = C / (M + C)
    share_pop = 4 * C / (M + 4 * C)
    ok_e &= sp.simplify(share_pop.subs(C, f * M / (1 - f)) - 4 * f / (1 + 3 * f)) == 0
    ok_e &= sp.simplify(share_sc.subs(C, f * M / (1 - f)) - f) == 0
    out.append(_rec(
        "V53e",
        r"At $\boldsymbol p_0$ with $\boldsymbol\Sigma_{B,j}=\boldsymbol\Sigma_{W,j}/(n_0p_{0j})$: equal mean information at $n=n_0$, covariance information $\times4$, $f_{\mathrm{pop}}=4f/(1+3f)$",
        "exact", ok_e, r"$G=4$, $J=3$, symbolic $\tilde{\boldsymbol\mu}$, $\kappa$, $t$, $n_0$",
    ))

    # V53f: equal covariances.
    p1, p2, s2 = sp.symbols("p1 p2 sigma2", positive=True)
    p = sp.Matrix([p1, p2, 1 - p1 - p2])
    ok_f = True
    for gdim in (4, 6):
        Sb = s2 * sp.eye(gdim)
        Vq = (p.dot(p)) * Sb
        Vqi = Vq.inv()
        dq = [2 * sum(p[j] * A[j, r] for j in range(3)) * Sb for r in range(2)]
        Iq = sp.Matrix(2, 2, lambda r, s: sp.Rational(1, 2) * (Vqi * dq[r] * Vqi * dq[s]).trace())
        bp = A.T * p
        ok_f &= _zero(Iq - 2 * gdim / p.dot(p) ** 2 * bp * bp.T)
        ok_f &= sp.simplify(Iq.det()) == 0
        ok_f &= _zero(Iq.subs({p1: sp.Rational(1, 3), p2: sp.Rational(1, 3)}))
        dsc = [sum(A[j, r] for j in range(3)) * Sb for r in range(2)]
        ok_f &= all(_zero(d) for d in dsc)
    out.append(_rec(
        "V53f",
        r"Equal covariances: $\mathbf I_T^{\mathrm{cov,pop}}=\tfrac{2G}{\lVert\boldsymbol p\rVert^4}(\mathbf B^{\top}\boldsymbol p)(\mathbf B^{\top}\boldsymbol p)^{\top}$, rank one, zero at the barycentre; zero everywhere under the single-cell law",
        "exact", ok_f, r"$G\in\{4,6\}$, symbolic $\boldsymbol p$ and $\sigma^2$",
    ))

    # V53g: numbers of the vignettes.
    c = sp.Rational(4, 5)
    gram = sp.Matrix([[1, c, sp.Rational(1, 10)], [c, 1, sp.Rational(1, 10)], [sp.Rational(1, 10)] * 2 + [1]])
    T = (A.T * gram * A).trace()
    e = sp.Matrix([1, -1, 0]) / sp.sqrt(2)
    hard = (e.T * gram * e)[0, 0]
    share_hard = sp.nsimplify(hard / T)
    tl2 = sp.Rational(49, 100) * 30
    fmax = sp.Rational(1, 10)
    vals = {}
    for fv in (sp.Rational(1, 40), sp.Rational(1, 20), sp.Rational(1, 10)):
        ratio = fv * T / (2 * (1 - fv) * hard)
        vals[str(fv)] = sp.N(ratio / (1 + ratio), 4)
    sds = {}
    for nv in (100, 1000, 10000):
        mean_dir = sp.Rational(nv, 1000) * (1 - fmax) * tl2 * hard / (fmax * T)
        cov_dir = tl2 / 2
        sds[nv] = (sp.N(1 / sp.sqrt(mean_dir), 3), sp.N(1 / sp.sqrt(mean_dir + cov_dir), 3))
    ok_g = T == sp.Rational(4, 3) and share_hard == sp.Rational(3, 20)
    ok_g &= abs(vals["1/10"] - sp.Float("0.270")) < 0.001
    ok_g &= abs(sds[1000][0] - 0.2245) < 5e-4 and abs(sds[1000][1] - 0.1918) < 5e-4
    detail = (
        rf"tangent trace of the Gram ${sp.latex(T)}$; hard-contrast share ${sp.latex(share_hard)}$; "
        rf"directional covariance share at $f=0.025,0.05,0.10$: {', '.join(str(v) for v in vals.values())}; "
        rf"CR SD (mean only, full) at $n=10^2,10^3,10^4$: {sds[100]}, {sds[1000]}, {sds[10000]}"
    )
    out.append(_rec(
        "V53g",
        r"Cosine 0.8, $f_{\max}=0.10$, $t=0.7t_{\max}$, $G=20$: the 1--2 contrast holds $3/20$ of the mean information, $27\%$ of its information is covariance at $n_0$, Cram\'er--Rao SD $0.22$ (mean only) and $0.19$ (full) at $n_0=1000$",
        "numeric", ok_g, detail,
    ))
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
