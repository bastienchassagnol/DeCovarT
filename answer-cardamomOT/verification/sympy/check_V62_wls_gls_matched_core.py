# /// script
# requires-python = ">=3.10"
# dependencies = ["sympy==1.14.0", "numpy==2.5.4"]
# ///
"""V62: why WLS and GLS nearly agree on the hierarchical matched core (fig07,
Figure 3, vignette R2-matched-core), and the n-cap of the covariance share.

Model of the oracle estimators, interior solutions (the simplex constraint
inactive): the per-cell bulk y/n = mu (p0 + B z) + e, e ~ N(0, S_W(p*)/n),
design X = mu B (a common shift c 1 drops out because 1' B = 0). WLS weighs
by the marginal variances W = diag(S_W(p*))^-1, GLS by S_W(p*)^-1.

* V62a: diag S_W(p) = kappa D for every p (H1, H2 have a zero diagonal), so
  WLS uses W = (kappa D)^-1 = S_W(p0)^-1 everywhere; at p0 the two weight
  matrices are equal and WLS = GLS for every y. G = 8 symbolic.
* V62b: Zyskind-Kruskal condition. After whitening by D^-1/2 the error
  covariance is kappa M, M = I + delta (a H1 + b H2), and WLS = OLS of the
  whitened model; it equals GLS for every y iff M X* lies in span(X*). The
  child directions satisfy it exactly (H2 flips them, H1 swaps them); the
  parent direction does not when the orbit variances differ. G = 8 symbolic
  residuals, then G = 80.
* V62c: Var(WLS) / Var(GLS) per contrast at G = 80, n = 1000, from the
  sandwich formula, against the Monte Carlo RMSE ratios WLS (oracle) /
  GLS (oracle) of the round-4 benchmark (EEV, interior estimators share
  their bulks; interior bulks only; tolerance 0.02 for Monte Carlo error
  and the selection of interior bulks).
* V62d: both estimators are unbiased for any weight (exact); the variance a
  WLS routine reports, (X' W X)^-1 / n with W the inverse marginal
  variances (independent genes), against the true sandwich variance: on
  the child contrasts the reported SD overstates the truth off p0 (by up to
  13% at G = 80), on the parents it can go either way; GLS is never more
  variable than WLS (Aitken) and its model SD is the true one.
* V62e: along a decoupled contrast I_T(n) = n M + C, so the covariance share
  is f(n) = C / (n M + C) = f0 / (f0 + (n/n0)(1 - f0)); f0 = 0.65 at
  n0 = 1000 gives 0.317 at n = 4000, an SD gain 1/sqrt(1 - f) = 1.21 and an
  SD reduction 1 - sqrt(1 - f) = 17.4%.
* V62f: Fisher information along a direction b of the composition, single-cell
  law y ~ N(n Mt p, n S_W(p)), known scales, derived as E[-d^2/dt^2 log f] at
  p + t b (G = 2, J = 2, generic moments): I(b) = n (Mt b)' S_W(p)^-1 (Mt b)
  + 1/2 tr[(S_W(p)^-1 S_W(b))^2], S_W(b) = sum_j b_j Sigma_W,j; on the design,
  S_W(b3) = 0 (b3 = (1, 1, -1, -1)/2), so the trace term vanishes on the
  parent contrast (Figure 3, panel b).
"""

from __future__ import annotations

import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_V55_hierarchical_core as v55  # noqa: E402  (verified design builders)


def _rec(i, claim, kind, ok, detail, status=None):
    return {"id": i, "claim": claim, "kind": kind,
            "status": status or ("pass" if ok else "fail"), "detail": detail, "tex_line": ""}


CONTRASTS = {"p1-p2": np.array([1.0, -1, 0, 0]), "p3-p4": np.array([0, 0, 1.0, -1]),
             "parents": np.array([1.0, 1, -1, -1])}
# Round-4 benchmark (output/fig07/fig07_benchmark.rds, EEV, G = 80, n = 1000):
# RMSE(WLS oracle) / RMSE(GLS oracle) per contrast, from
# article/scripts/fig03_matched_core.R's cache (logged in
# logs/fig03_build_2026-12-11.log); keys (rho, composition).
# Interior bulks only (every proportion of both fits > 1e-8; 671-964 of
# 1,000 bulks): on the child contrasts the two fits agree to 1e-13 per bulk.
OBSERVED = {
    (0.99, "C1", "p1-p2"): 1.0000, (0.99, "C1", "p3-p4"): 1.0000, (0.99, "C1", "parents"): 1.0000,
    (0.90, "C1", "p1-p2"): 1.0000, (0.90, "C1", "p3-p4"): 1.0000, (0.90, "C1", "parents"): 1.0000,
    (0.99, "C2", "p1-p2"): 1.0000, (0.99, "C2", "p3-p4"): 1.0000, (0.99, "C2", "parents"): 1.0103,
    (0.90, "C2", "p1-p2"): 1.0000, (0.90, "C2", "p3-p4"): 1.0000, (0.90, "C2", "parents"): 1.0098,
    (0.99, "C3", "p1-p2"): 1.0000, (0.99, "C3", "p3-p4"): 1.0000, (0.99, "C3", "parents"): 1.0320,
    (0.90, "C3", "p1-p2"): 1.0000, (0.90, "C3", "p3-p4"): 1.0000, (0.90, "C3", "parents"): 1.0339,
    (0.99, "C4", "p1-p2"): 1.0000, (0.99, "C4", "p3-p4"): 1.0000, (0.99, "C4", "parents"): 1.0699,
    (0.90, "C4", "p1-p2"): 1.0000, (0.90, "C4", "p3-p4"): 1.0000, (0.90, "C4", "parents"): 1.0692,
}


def _variances(des, p, n=1000):
    bm = np.array(v55.B.evalf(), dtype=float)
    s = sum(pj * sj for pj, sj in zip(p, des["sigma"]))
    x = des["mu"] @ bm
    w = np.diag(1.0 / np.diag(s))
    sinv = np.linalg.inv(s)
    a_w = np.linalg.inv(x.T @ w @ x)
    v_wls = a_w @ x.T @ w @ s @ w @ x @ a_w / n          # true (sandwich)
    v_naive = a_w / n                                     # reported by WLS
    v_gls = np.linalg.inv(x.T @ sinv @ x) / n
    out = {}
    for k, l in CONTRASTS.items():
        u = bm.T @ l
        out[k] = dict(wls=u @ v_wls @ u, naive=u @ v_naive @ u, gls=u @ v_gls @ u)
    return out


def run():
    out = []
    g8 = 8
    delta, kappa, d1s, d2s = sp.symbols("delta kappa d_1 d_2", positive=True)
    a, b = sp.symbols("a b", real=True)
    h1, h2 = v55._involutions(g8)
    dd = sp.diag(*v55._orbit_diag(g8, [d1s, d2s]))
    droot = sp.diag(*[sp.sqrt(x) for x in v55._orbit_diag(g8, [d1s, d2s])])
    sig = [kappa * droot * (sp.eye(g8) + s * delta * hq) * droot
           for s, hq in ((1, h1), (-1, h1), (1, h2), (-1, h2))]
    pa = [sp.Rational(1, 4) + a / 2, sp.Rational(1, 4) - a / 2,
          sp.Rational(1, 4) + b / 2, sp.Rational(1, 4) - b / 2]
    swp = sum((pj * sj for pj, sj in zip(pa, sig)), sp.zeros(g8, g8))

    # V62a
    ok_a = all(sp.simplify(swp[i, i] - kappa * dd[i, i]) == 0 for i in range(g8))
    sw0 = swp.subs({a: 0, b: 0})
    ok_a &= sp.simplify(sw0 - kappa * dd).is_zero_matrix
    out.append(_rec(
        "V62a",
        r"$\mathrm{diag}\,\boldsymbol S_W(\boldsymbol p)=\kappa\mathbf D$ for every $\boldsymbol p$, so the oracle WLS weight is $(\kappa\mathbf D)^{-1}=\boldsymbol S_W(\boldsymbol p_0)^{-1}$ at every composition; at $\boldsymbol p_0$ WLS and GLS coincide for every bulk",
        "exact", ok_a, r"$G=8$, $a=p_1-p_2$, $b=p_3-p_4$, $\delta,\kappa,d_1,d_2$ symbolic",
    ))

    # V62b: whitened design columns and M = I + delta(a H1 + b H2).
    h = g8 // 2
    i1, i2, n0 = sp.symbols("I_1 I_2 n_0", positive=True)
    sa, sb = sp.symbols("s_A s_B", positive=True)
    v1 = sp.Matrix(v55._alternate(g8, 0)) / sp.sqrt(h)
    v2 = sp.Matrix(v55._alternate(g8, 1)) / sp.sqrt(h)
    # mu B: child columns d_q, parent column m_A - m_B (V55d), whitened by D^-1/2
    xs = [sp.sqrt(i1 * kappa / n0) * v1, sp.sqrt(i2 * kappa / n0) * v2,
          droot.inv() * sp.Matrix([sa] * h + [-sb] * h)]
    xstar = sp.Matrix.hstack(*xs)
    m = sp.eye(g8) + delta * (a * h1 + b * h2)
    proj = xstar * (xstar.T * xstar).inv() * xstar.T
    resid = [sp.simplify((sp.eye(g8) - proj) * m * xs[q]) for q in range(3)]
    child_ok = resid[0].is_zero_matrix and resid[1].is_zero_matrix
    # invariant when a = 0, or with equal orbit variances and equal parent spreads
    parent_equal_d = sp.simplify(resid[2].subs({d2s: d1s, sb: sa})).is_zero_matrix
    parent_equal_d &= sp.simplify(resid[2].subs(a, 0)).is_zero_matrix
    parent_free = not sp.simplify(resid[2]).is_zero_matrix
    # G = 80 numeric, design of V55 (orbit variances log-spaced on [1, 10]).
    worst = {}
    for rho in (0.99, 0.90):
        des = v55._numpy_design(80, rho)
        bm = np.array(v55.B.evalf(), dtype=float)
        rinv = 1 / np.sqrt(des["d"])
        x_s = rinv[:, None] * (des["mu"] @ bm)
        hh1, hh2 = [np.array(t, dtype=float) for t in v55._involutions(8)]  # shape check only
        del hh1, hh2
        g = 80
        H1 = np.zeros((g, g)); H2 = np.zeros((g, g))
        H1[np.arange(g // 2), g // 2 + np.arange(g // 2)] = 1
        H1[g // 2 + np.arange(g // 2), np.arange(g // 2)] = 1
        for i in range(0, g, 2):
            H2[i, i + 1] = H2[i + 1, i] = 1
        pr = x_s @ np.linalg.solve(x_s.T @ x_s, x_s.T)
        for p in v55.COMPOSITIONS[1:]:
            mm = np.eye(g) + 0.85 * ((p[0] - p[1]) * H1 + (p[2] - p[3]) * H2)
            r = (np.eye(g) - pr) @ mm @ x_s
            rel = np.linalg.norm(r, axis=0) / np.linalg.norm(mm @ x_s, axis=0)
            for q, k in enumerate(("b1", "b2", "b3")):
                worst[k] = max(worst.get(k, 0.0), rel[q])
    ok_b = child_ok and parent_equal_d and parent_free and worst["b1"] < 1e-12 and worst["b2"] < 1e-12 \
        and worst["b3"] > 1e-3
    out.append(_rec(
        "V62b",
        r"After whitening by $\mathbf D^{-1/2}$ the error covariance is $\kappa(\mathbf I+\delta(a\mathbf H_1+b\mathbf H_2))$; the child design columns span an invariant subspace (Zyskind-Kruskal), so WLS and GLS agree exactly on $p_1-p_2$ and $p_3-p_4$ for interior solutions, while the parent column leaves its span unless $a=0$ or the orbit variances and the two parent spreads are equal",
        "exact", ok_b,
        f"$G=8$ symbolic residuals; $G=80$ relative residual of the parent column up to {worst['b3']:.3f}, children below 1e-12",
    ))

    # V62c / V62d at G = 80, n = 1000.
    rows = []
    ok_d = True
    for rho in (0.99, 0.90):
        des = v55._numpy_design(80, rho)
        for name, p in zip(("C1", "C2", "C3", "C4"), v55.COMPOSITIONS):
            v = _variances(des, p)
            for k, s in v.items():
                ratio = math.sqrt(s["wls"] / s["gls"])
                naive = math.sqrt(s["naive"] / s["wls"])
                ok_d &= s["gls"] <= s["wls"] * (1 + 1e-12)
                rows.append((rho, name, k, ratio, naive))
    ok_c = all(abs(r[3] - 1) < 1e-10 for r in rows if r[2] != "parents") and \
        all(abs(r[3] - 1) < 1e-10 for r in rows if r[1] == "C1")
    mism = []
    for rho, name, k, ratio, _ in rows:
        obs = OBSERVED.get((rho, name, k))
        if obs is not None and abs(obs - ratio) > 0.02:
            mism.append(f"{rho}/{name}/{k}: {ratio:.3f} vs {obs:.3f}")
    ok_c &= not mism and len(OBSERVED) > 0
    par = [r for r in rows if r[2] == "parents"]
    out.append(_rec(
        "V62c",
        r"Interior oracle estimators, $G=80$, $n=1000$: $\mathrm{SD}_{\mathrm{WLS}}/\mathrm{SD}_{\mathrm{GLS}}=1$ on both child contrasts at every composition, and above one only on the parent contrast off $\boldsymbol p_0$; the benchmark RMSE ratios on interior bulks agree to 0.02 (Monte Carlo error and interior selection)",
        "numeric", ok_c,
        "predicted (observed) parents: " + ", ".join(
            f"{r[1]} rho {r[0]}: {r[3]:.3f} ({OBSERVED[(r[0], r[1], 'parents')]:.3f})" for r in par)
        + ("; mismatches " + "; ".join(mism) if mism else ""),
    ))
    # Unbiasedness for any weight: (X'WX)^-1 X'W X beta = beta.
    xx = sp.Matrix(4, 2, sp.symbols("x0:8"))
    ww = sp.diag(*sp.symbols("w0:4", positive=True))
    beta = sp.Matrix(sp.symbols("beta0:2"))
    ok_d &= sp.simplify((xx.T * ww * xx).inv() * xx.T * ww * xx * beta - beta).is_zero_matrix
    naive_child = [r[4] for r in rows if r[2] != "parents"]
    naive_par = [r[4] for r in par]
    ok_d &= all(x >= 1 - 1e-12 for x in naive_child) and max(naive_child) > 1.05
    out.append(_rec(
        "V62d",
        r"WLS and GLS are both unbiased (exact, any weight) and GLS is never more variable (Aitken). The SD a WLS routine reports, $\{(\mathbf X^\top\mathbf W\mathbf X)^{-1}/n\}^{1/2}$ with independent genes, overstates the true WLS SD on both child contrasts off $\boldsymbol p_0$ (conservative), whereas the GLS SD is the true one: ignoring the gene-gene covariance widens the WLS interval, it does not narrow the GLS one",
        "exact", ok_d,
        "reported/true WLS SD, children: " + ", ".join(sorted({f"{r[1]}: {r[4]:.3f}" for r in rows if r[2] == "p1-p2"}))
        + "; parents: " + ", ".join(sorted({f"{r[1]}: {r[4]:.3f}" for r in par})),
    ))

    # V62e
    n, nn0, f0, c, mm_ = sp.symbols("n n_0 f_0 C M", positive=True)
    f_n = c / (n * mm_ + c)
    m_sol = sp.solve(sp.Eq(c / (nn0 * mm_ + c), f0), mm_)[0]
    ok_e = sp.simplify(f_n.subs(mm_, m_sol) - f0 / (f0 + (n / nn0) * (1 - f0))) == 0
    val = (f0 / (f0 + (n / nn0) * (1 - f0))).subs({f0: sp.Rational(65, 100), n: 4000, nn0: 1000})
    gain = 1 / sp.sqrt(1 - val)
    red = 1 - sp.sqrt(1 - val)
    ok_e &= abs(float(val) - 0.317) < 5e-4 and abs(float(gain) - 1.21) < 5e-3 and abs(float(red) - 0.174) < 5e-4
    out.append(_rec(
        "V62e",
        r"Along a decoupled contrast $I_T(n)=nM+C$, so $f(n)=C/(nM+C)=f_0/\{f_0+(n/n_0)(1-f_0)\}$; $f_0=0.65$ at $n_0=1000$ gives $f=0.317$ at $n=4000$, SD gain $1/\sqrt{1-f}=1.21$ and SD reduction $17.4\%$",
        "exact", ok_e, f"$f={float(val):.4f}$, gain ${float(gain):.4f}$, reduction ${float(red):.4f}$",
    ))
    # V62f
    t, n_ = sp.symbols("t n", positive=True)
    p1, b1_, b2_ = sp.symbols("p1 b1 b2", real=True)
    mt = sp.Matrix(2, 2, sp.symbols("m11 m12 m21 m22", real=True))
    sig = []
    for j in (1, 2):
        a_, c_, d_ = sp.symbols(f"s{j}a s{j}c s{j}d", real=True)
        sig.append(sp.Matrix([[a_, c_], [c_, d_]]))
    pv = sp.Matrix([p1, 1 - p1])
    bv = sp.Matrix([b1_, b2_])
    pt = pv + t * bv
    mean_t = n_ * mt * pt
    cov_t = n_ * (pt[0] * sig[0] + pt[1] * sig[1])
    e = sp.Matrix(sp.symbols("e1 e2", real=True))
    y = n_ * mt * pv + e  # the bulk drawn at t = 0
    resid = y - mean_t
    loglik = -sp.Rational(1, 2) * sp.log(cov_t.det()) - sp.Rational(1, 2) * (resid.T * cov_t.inv() * resid)[0]
    second = sp.diff(loglik, t, 2).subs(t, 0)
    s0 = cov_t.subs(t, 0)
    poly = sp.Poly(sp.expand(sp.together(-second).as_numer_denom()[0]), e[0], e[1])
    den = sp.together(-second).as_numer_denom()[1]
    moments = {(0, 0): 1, (1, 0): 0, (0, 1): 0, (2, 0): s0[0, 0], (0, 2): s0[1, 1], (1, 1): s0[0, 1]}
    expected = sum(coef * moments[mon] for mon, coef in poly.terms()) / den
    sw = lambda v: v[0] * sig[0] + v[1] * sig[1]
    swp = sw(pv)
    claimed = (n_ * (mt * bv).T * swp.inv() * (mt * bv))[0] + sp.Rational(1, 2) * ((swp.inv() * sw(bv)) ** 2).trace()
    ok_f1 = sp.simplify(sp.together(expected - claimed)) == 0
    gg = 4
    dh = sp.MatrixSymbol("D", gg, gg)
    h1 = sp.MatrixSymbol("H1", gg, gg)
    h2 = sp.MatrixSymbol("H2", gg, gg)
    kap, dl = sp.symbols("kappa delta", positive=True)
    ident = sp.Identity(gg)
    sig_design = [kap * dh * (ident + dl * h1) * dh, kap * dh * (ident - dl * h1) * dh,
                  kap * dh * (ident + dl * h2) * dh, kap * dh * (ident - dl * h2) * dh]
    b3 = [sp.Rational(1, 2), sp.Rational(1, 2), -sp.Rational(1, 2), -sp.Rational(1, 2)]
    sw_b3 = sp.MatAdd(*[c * m for c, m in zip(b3, sig_design)]).doit()
    ok_f2 = sp.expand(sw_b3.as_explicit()) == sp.zeros(gg, gg)
    out.append(_rec(
        "V62f",
        r"Fisher information along $\boldsymbol b$, $\boldsymbol y\sim\mathcal N(n\tilde{\boldsymbol\mu}\boldsymbol p,\,n\boldsymbol S_W(\boldsymbol p))$, known scales: $I(\boldsymbol b)=n(\tilde{\boldsymbol\mu}\boldsymbol b)^\top\boldsymbol S_W(\boldsymbol p)^{-1}\tilde{\boldsymbol\mu}\boldsymbol b+\tfrac12\operatorname{tr}[\{\boldsymbol S_W(\boldsymbol p)^{-1}\boldsymbol S_W(\boldsymbol b)\}^2]$; on the design $\boldsymbol S_W(\boldsymbol b_3)=\mathbf 0$, so the trace term vanishes on the parent contrast",
        "exact", ok_f1 and ok_f2,
        f"E[-d2 log f/dt2] = claim (G = J = 2, generic moments): {ok_f1}; S_W(b3) = 0 (G = 4, symbolic D, H1, H2): {ok_f2}",
    ))
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
