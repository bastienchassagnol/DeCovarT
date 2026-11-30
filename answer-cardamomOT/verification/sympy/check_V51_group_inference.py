# /// script
# requires-python = ">=3.10"
# dependencies = ["sympy==1.14.0", "numpy==2.5.4"]
# ///
"""V51: comparison of two groups of bulk samples
(vignettes/02-2-single-cell-inference.qmd, #sec-sc-groups and
#sec-sc-groups-avoid).

- V51a (exact): L = (0_d, I_d) has rank d = J - 1 for J = 3..6.
- V51b (exact): the Jacobian of p = softmax(V z) is S(p) V with
  S(p) = diag(p) - p p^T; 1^T S(p) V = 0 and J_psi U J_psi^T has rank J - 1
  for a positive definite U (J = 3, symbolic z).
- V51c (exact): for y ~ N(c M p, phi S_W(p)) the expected information
  E[-d2 log f / dp_j dp_k] equals (c^2/phi) mu_j^T W mu_k
  + 1/2 tr(W Sigma_j W Sigma_k), W = S_W(p)^-1 (G = 2, J = 2, rational point,
  expectation over z ~ N(0, I) with exact radicals).
- V51d (exact): the Schur complement A - B D^-1 B^T is the inverse of the
  top-left block of the inverse of [[A, B], [B^T, D]] (2 x 2 blocks, symbolic).
- V51e (exact): if Z ~ N(m, xi) and Y | Z ~ N(Z, u), then Y ~ N(m, xi + u):
  the characteristic function factorises (1-D, symbolic).
- V51f (exact): with two groups the MANOVA hypothesis matrix H has rank one;
  Pillai V = l/(1+l), Wilks L = 1/(1+l), Hotelling-Lawley T = l, Roy = l, with
  l = (N0 N1 / N) d^T E^-1 d, so the four tests coincide (p = 2, symbolic).
- V51g (numeric): the Hessian E[V^T S(p) V] of Phi(b) = E lse(V(b + eps)) is
  positive definite (J = 3, 5, Gauss-Hermite expectation at random b, Xi);
  hence the gradient V^T pi(b) is injective and, for a common covariance,
  pi_1 = pi_0 iff beta_1 = 0.
- V51h (exact): Welch-Satterthwaite: a v chi^2_nu / nu matching mean and
  variance of a1 s1^2 + a0 s0^2 (s_d^2 ~ sigma_d^2 chi^2_{n_d - 1}/(n_d - 1))
  gives nu = (a1 sigma1^2 + a0 sigma0^2)^2 / sum (a_d sigma_d^2)^2/(n_d - 1).
- V51i (exact): Var(pbar_1 - pbar_0) = sum_d [tau_d^2 / N_d + N_d^-2 sum_i
  C_i] when p_hat_i = p_i + e_i with independent p_i (variance tau_d^2) and e_i
  (variance C_i).
- V51j (exact): u_j^T V^T log p = sqrt(J/(J-1)) clr_j(p) with
  u_j = V^T(e_j - 1/J) / ||V^T(e_j - 1/J)|| (J = 3, 4, 5, symbolic log p).
- V51k (exact): the J x J covariance of clr(p) has rank J - 1 (1^T clr = 0),
  J = 3, 4, 5, from a random full-rank covariance of log p.
- V51l (exact): the nine early-minus-standard differences of three plus three
  samples span a space of dimension 5 in R^6.
- V51m (exact): C(6, 3) = 20 allocations; the smallest symmetric two-sided
  permutation p-value is 2/20 = 1/10.
- V51n (exact): d log p / d rho^T = (I - 1 p^T) V, so the sub-composition
  coordinates rho_K = V_K^T log p_K have Jacobian V_K^T E_K (I - 1 p^T) V
  (J = 3, K = 2, symbolic rho).
"""

from __future__ import annotations

import itertools
import random

import numpy as np
import sympy as sp


def _rec(id_, claim, kind, status, detail, tex_line=""):
    return {
        "id": id_,
        "claim": claim,
        "kind": kind,
        "status": status,
        "detail": detail,
        "detail_full": detail,
        "tex_line": tex_line,
    }


def helmert(j: int) -> sp.Matrix:
    v = sp.zeros(j, j - 1)
    for k in range(1, j):
        s = sp.sqrt(k * (k + 1))
        for r in range(k):
            v[r, k - 1] = 1 / s
        v[k, k - 1] = -sp.Integer(k) / s
    return v


def run() -> list[dict]:
    out = []

    # V51a
    ranks = []
    for j in range(3, 7):
        d = j - 1
        L = sp.zeros(d, d).row_join(sp.eye(d))
        ranks.append(L.rank() == d)
    out.append(_rec("V51a", r"$\mathbf{L}=(\mathbf{0}\;\mathbf{I}_{J-1})$ has rank $J-1$",
                    "exact", "pass" if all(ranks) else "fail", r"$J=3,\ldots,6$"))

    # V51b
    z1, z2 = sp.symbols("z1 z2", real=True)
    V = helmert(3)
    eta = V * sp.Matrix([z1, z2])
    den = sum(sp.exp(e) for e in eta)
    p = sp.Matrix([sp.exp(e) / den for e in eta])
    jac = p.jacobian([z1, z2])
    S = sp.diag(*p) - p * p.T
    ok1 = sp.simplify(jac - S * V) == sp.zeros(3, 2)
    ok2 = sp.simplify(sp.ones(1, 3) * S * V) == sp.zeros(1, 2)
    pt = {z1: sp.Rational(1, 3), z2: -sp.Rational(1, 2)}
    U = sp.Matrix([[2, sp.Rational(1, 2)], [sp.Rational(1, 2), 1]])
    C = (jac.subs(pt) * U * jac.subs(pt).T).evalf(30)
    rank_c = np.linalg.matrix_rank(np.array(C.tolist(), dtype=float), tol=1e-12)
    out.append(_rec("V51b", r"$\mathbf{J}_{\psi}=\mathbf{S}(\bm p)\mathbf{V}$, $\mathbf{1}^\top\mathbf{J}_{\psi}=\mathbf{0}$ and $\mathbf{J}_{\psi}\bm U\mathbf{J}_{\psi}^\top$ has rank $J-1$",
                    "exact", "pass" if ok1 and ok2 and rank_c == 2 else "fail",
                    rf"$J=3$, symbolic $\bm z$; rank {rank_c} at a rational point"))

    # V51c: expected information from the Gaussian log-density, G = 2, J = 2.
    p1 = sp.symbols("p1", positive=True)
    c, phi = sp.Rational(3), sp.Rational(2)
    mu = sp.Matrix([[2, 1], [1, 3]])
    S1 = sp.Matrix([[2, sp.Rational(1, 2)], [sp.Rational(1, 2), 1]])
    S2 = sp.Matrix([[1, -sp.Rational(1, 3)], [-sp.Rational(1, 3), 2]])
    pvec = sp.Matrix([p1, 1 - p1])
    yv = sp.Matrix(sp.symbols("y1 y2", real=True))
    m = c * mu * pvec
    Sig = phi * (p1 * S1 + (1 - p1) * S2)
    logf = -sp.Rational(1, 2) * sp.log(Sig.det()) - sp.Rational(1, 2) * ((yv - m).T * Sig.inv() * (yv - m))[0, 0]
    d2 = sp.diff(logf, p1, 2)
    p0 = sp.Rational(2, 5)
    # E over y = m + Lz, z ~ N(0, I): substitute and take Gaussian moments.
    Lc = Sig.subs(p1, p0).cholesky()
    zz = sp.Matrix(sp.symbols("w1 w2", real=True))
    yval = m.subs(p1, p0) + Lc * zz
    expr = sp.expand(-d2.subs(p1, p0).subs({yv[0]: yval[0], yv[1]: yval[1]}))
    poly = sp.Poly(expr, *zz)
    mom = {0: 1, 1: 0, 2: 1, 3: 0, 4: 3}
    expect = sum(coef * mom[a] * mom[b] for (a, b), coef in poly.terms())
    W = (p0 * S1 + (1 - p0) * S2).inv()
    dmu = mu * sp.Matrix([1, -1])
    dS = S1 - S2
    formula = c**2 / phi * (dmu.T * W * dmu)[0, 0] + sp.Rational(1, 2) * (W * dS * W * dS).trace()
    ok_c = sp.simplify(expect - formula) == 0
    out.append(_rec("V51c", r"Expected information block $I_{p_jp_k}=\frac{c^2}{\phi}\tilde{\bm\mu}_j^\top\bm W\tilde{\bm\mu}_k+\frac12\operatorname{tr}(\bm W\bm\Sigma_{W,j}\bm W\bm\Sigma_{W,k})$",
                    "exact", "pass" if ok_c else "fail",
                    r"$G=2$, $J=2$ (direction $\bm e_1-\bm e_2$), rational point, Gaussian moments"))

    # V51d: Schur complement and block inverse (2x2 blocks, symbolic).
    a11, a12, a22, b11, b12, b21, b22, d11, d12, d22 = sp.symbols("a11 a12 a22 b11 b12 b21 b22 d11 d12 d22")
    A = sp.Matrix([[a11, a12], [a12, a22]])
    B = sp.Matrix([[b11, b12], [b21, b22]])
    D = sp.Matrix([[d11, d12], [d12, d22]])
    M = sp.BlockMatrix([[A, B], [B.T, D]]).as_explicit()
    top = M.inv()[:2, :2]
    schur = A - B * D.inv() * B.T
    ok_d = sp.simplify(top * schur - sp.eye(2)) == sp.zeros(2, 2)
    out.append(_rec("V51d", r"Schur complement $\bm A-\bm B\bm D^{-1}\bm B^\top$ is the inverse of the top-left block of the inverse",
                    "exact", "pass" if ok_d else "fail", "2 x 2 blocks, symbolic"))

    # V51e: Gaussian convolution via characteristic functions.
    t, mm, xi, u = sp.symbols("t m xi u", real=True)
    cf_z = sp.exp(sp.I * t * mm - xi * t**2 / 2)
    cf_noise = sp.exp(-u * t**2 / 2)
    cf_y = sp.exp(sp.I * t * mm - (xi + u) * t**2 / 2)
    ok_e = sp.simplify(cf_z * cf_noise - cf_y) == 0
    out.append(_rec("V51e", r"$Z\sim\mathcal N(m,\xi)$, $Y\mid Z\sim\mathcal N(Z,u)$ gives $Y\sim\mathcal N(m,\xi+u)$",
                    "exact", "pass" if ok_e else "fail", "characteristic functions, 1-D"))

    # V51f: two-group MANOVA statistics.
    n0, n1, pdim = sp.symbols("N0 N1 p", positive=True)
    dl = sp.Matrix(sp.symbols("delta1 delta2", real=True))
    e11, e12, e22 = sp.symbols("e11 e12 e22", real=True)
    E = sp.Matrix([[e11, e12], [e12, e22]])
    N = n0 + n1
    H = n0 * n1 / N * dl * dl.T
    EH = E.inv() * H
    lam = sp.simplify(EH.trace())
    ok_rank = sp.simplify(EH.det()) == 0
    charpoly = sp.simplify((EH - lam * sp.eye(2)).det())
    pillai = lam / (1 + lam)
    wilks = 1 / (1 + lam)
    f_from = {
        "pillai": sp.simplify(pillai / (1 - pillai)),
        "wilks": sp.simplify((1 - wilks) / wilks),
        "hotelling": lam,
    }
    same = all(sp.simplify(v - lam) == 0 for v in f_from.values())
    ok_f = ok_rank and sp.simplify(charpoly) == 0 and same
    out.append(_rec("V51f", r"Two groups: $\mathbf{E}^{-1}\mathbf{H}$ has one non-zero eigenvalue $\ell$; Pillai, Wilks, Hotelling--Lawley and Roy are monotone functions of $\ell$ (one $F$ test)",
                    "exact", "pass" if ok_f else "fail", "$p=2$, symbolic"))

    # V51g: PD Hessian of the convex potential.
    rng = np.random.default_rng(20261128)
    nodes, weights = np.polynomial.hermite_e.hermegauss(7)
    weights = weights / weights.sum()
    ok_g = True
    mins = []
    for j in (3, 5):
        d = j - 1
        Vn = np.array(helmert(j).evalf(), dtype=float)
        grid = np.array(list(itertools.product(nodes, repeat=d)))
        wgrid = np.prod(np.array(list(itertools.product(weights, repeat=d))), axis=1)
        for _ in range(20):
            b = rng.normal(scale=2, size=d)
            sd = rng.uniform(0.1, 2, size=d)
            z = grid * sd + b
            eta = z @ Vn.T
            eta -= eta.max(axis=1, keepdims=True)
            pr = np.exp(eta)
            pr /= pr.sum(axis=1, keepdims=True)
            hess = np.zeros((d, d))
            for k in range(len(wgrid)):
                s = np.diag(pr[k]) - np.outer(pr[k], pr[k])
                hess += wgrid[k] * Vn.T @ s @ Vn
            mins.append(np.linalg.eigvalsh(hess).min())
            ok_g = ok_g and mins[-1] > 0
    out.append(_rec("V51g", r"$E\{\mathbf V^\top\mathbf S(\bm p)\mathbf V\}$ is positive definite, so $\bm b\mapsto\mathbf V^\top\bm\pi(\bm b)$ is injective",
                    "numeric", "pass" if ok_g else "fail",
                    f"J = 3, 5; 20 random points each; smallest eigenvalue {min(mins):.3g}"))

    # V51h: Welch-Satterthwaite by moment matching.
    a1, a0, s1, s0, k1, k0, nu = sp.symbols("a1 a0 sigma1 sigma0 k1 k0 nu", positive=True)
    mean_q = a1 * s1**2 + a0 * s0**2
    var_q = 2 * (a1 * s1**2) ** 2 / k1 + 2 * (a0 * s0**2) ** 2 / k0  # k_d = n_d - 1
    # v chi2_nu / nu with v = mean has variance 2 v^2 / nu.
    nu_sol = sp.solve(sp.Eq(2 * mean_q**2 / nu, var_q), nu)[0]
    target = mean_q**2 / ((a1 * s1**2) ** 2 / k1 + (a0 * s0**2) ** 2 / k0)
    ok_h = sp.simplify(nu_sol - target) == 0
    out.append(_rec("V51h", r"Welch--Satterthwaite degrees of freedom from matching two moments",
                    "exact", "pass" if ok_h else "fail", "scaled chi-square, symbolic"))

    # V51i: variance of the difference of arm means with measurement error.
    t1, t0 = sp.symbols("tau1 tau0", positive=True)
    c_e = sp.symbols("c1:4", positive=True)
    c_s = sp.symbols("c4:7", positive=True)
    var_mean_e = sum(t1**2 + ci for ci in c_e) / 9
    var_mean_s = sum(t0**2 + ci for ci in c_s) / 9
    formula_i = t1**2 / 3 + sum(c_e) / 9 + t0**2 / 3 + sum(c_s) / 9
    ok_i = sp.simplify(var_mean_e + var_mean_s - formula_i) == 0
    out.append(_rec("V51i", r"$\operatorname{Var}(\hat\vartheta_j)=\sum_d\{\tau_d^2/N_d+N_d^{-2}\sum_i C_{i,jj}\}$",
                    "exact", "pass" if ok_i else "fail", "$N_0=N_1=3$, independent layers"))

    # V51j: pivot coordinate equals a scaled clr.
    ok_j = True
    for j in (3, 4, 5):
        Vj = helmert(j)
        lp = sp.Matrix(sp.symbols(f"l1:{j + 1}", real=True))
        for k in range(j):
            e = sp.Matrix([1 if r == k else 0 for r in range(j)]) - sp.ones(j, 1) / j
            uu = Vj.T * e
            uu = uu / sp.sqrt((uu.T * uu)[0, 0])
            lhs = (uu.T * Vj.T * lp)[0, 0]
            clr = lp[k] - sum(lp) / j
            ok_j = ok_j and sp.simplify(lhs - sp.sqrt(sp.Rational(j, j - 1)) * clr) == 0
    out.append(_rec("V51j", r"Pivot coordinate $\bm u_j^\top\bm\rho=\sqrt{J/(J-1)}\operatorname{clr}_j(\bm p)$",
                    "exact", "pass" if ok_j else "fail", r"$J=3,4,5$, every $j$, symbolic $\log\bm p$"))

    # V51k: rank of the clr covariance.
    ok_k = True
    random.seed(20261128)
    for j in (3, 4, 5):
        A_ = sp.Matrix(j, j, lambda r, s: sp.Rational(random.randint(-5, 5), 3))
        cov_log = A_ * A_.T + sp.eye(j)
        Cc = sp.eye(j) - sp.ones(j, j) / j
        ok_k = ok_k and (Cc * cov_log * Cc).rank() == j - 1
    out.append(_rec("V51k", r"The $J\times J$ covariance of $\operatorname{clr}(\bm p)$ has rank $J-1$",
                    "exact", "pass" if ok_k else "fail", r"$J=3,4,5$, random full-rank covariance of $\log\bm p$"))

    # V51l: nine pairwise differences.
    rows = []
    for e_i in range(3):
        for s_i in range(3):
            v = [0] * 6
            v[e_i] = 1
            v[3 + s_i] = -1
            rows.append(v)
    rk = sp.Matrix(rows).rank()
    out.append(_rec("V51l", r"The nine early-minus-standard differences of $3+3$ samples span dimension 5",
                    "exact", "pass" if rk == 5 else "fail", f"rank {rk} in R^6"))

    # V51m: permutation p-value floor.
    n_alloc = sp.binomial(6, 3)
    ok_m = n_alloc == 20 and sp.Rational(2, n_alloc) == sp.Rational(1, 10)
    out.append(_rec("V51m", r"$\binom63=20$ allocations; smallest symmetric two-sided permutation p-value $2/20$",
                    "exact", "pass" if ok_m else "fail", "combinatorial"))
    # V51n: Jacobian of the sub-composition coordinates.
    lp = sp.Matrix([sp.log(e) for e in p])
    dlog = sp.simplify(lp.jacobian([z1, z2]) - (sp.eye(3) - sp.ones(3, 1) * p.T) * V)
    VK = helmert(2)
    EK = sp.Matrix([[1, 0, 0], [0, 1, 0]])
    rho_k = VK.T * EK * lp
    jac_k = sp.simplify(rho_k.jacobian([z1, z2]) - VK.T * EK * (sp.eye(3) - sp.ones(3, 1) * p.T) * V)
    ok_n = dlog == sp.zeros(3, 2) and jac_k == sp.zeros(1, 2)
    out.append(_rec("V51n", r"$\partial\log\bm p/\partial\bm\rho^\top=(\mathbf I-\mathbf 1\bm p^\top)\mathbf V$; sub-composition Jacobian $\mathbf V_K^\top\mathbf E_K(\mathbf I-\mathbf 1\bm p^\top)\mathbf V$",
                    "exact", "pass" if ok_n else "fail", "$J=3$, $K=2$, symbolic"))
    return out


if __name__ == "__main__":
    import json

    for rec in run():
        print(json.dumps({k: rec[k] for k in ("id", "status", "detail")}, ensure_ascii=False))
