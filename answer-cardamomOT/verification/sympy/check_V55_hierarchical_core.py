# /// script
# requires-python = ">=3.10"
# dependencies = ["sympy==1.14.0", "numpy==2.5.4"]
# ///
"""V55: the hierarchical four-type design of the matched core (fig07,
vignettes R2-matched-core and 04-3; R/01_07 hierarchical_eev_design()).

Derivation routes (nothing is copied from the vignettes or the framework
note better-expanded-simulation-framework.md):
* V55a: the balances b1, b2, b3 of the partition {12|34}, {1|2}, {3|4}.
* V55b: G = 8 symbolic: H1 (block swap) and H2 (pair swap) are symmetric
  involutions that commute with tr(H1 H2) = 0; an orbit-constant D commutes
  with both; the four EEV covariances have the same characteristic
  polynomial.
* V55c: S_W(p0) = kappa D; the single-cell covariance information
  1/2 tr(S^-1 dS S^-1 dS) along the balances is diag(G delta^2, G delta^2, 0)
  at p0, symbolic delta, kappa and orbit variances; matched EEE gives zero.
* V55d: the mean calibration d_q = sqrt(I_q kappa / n0) D^1/2 v_q gives
  n0 d_q' S_W(p0)^-1 d_q = I_q, zero cross terms, and the share f_q when
  I_q = G delta^2 (1 - f_q) / f_q.
* V55e: closed form of the 3 x 3 tangent information at any composition
  from the joint eigenbasis of H1, H2 (eigenvalues 1 + delta(a e1 + b e2),
  a = p1 - p2, b = p3 - p4), checked exactly against the symbolic G = 8
  matrices, then numerically against brute-force G x G matrices at every
  design cell (4 compositions x G in {40, 80, 160} x n in {250, 1000,
  4000} x rho in {0.99, 0.90} x EEV/EEE); Cramer-Rao widths of the
  contrasts and the four marginals; reproduction of the framework tables.
* V55f: the oracle GLS estimator in tangent coordinates is unbiased with
  covariance I_mean^-1, so its SD gain over the full likelihood is
  sqrt([I_mean^-1]_qq / [I_T^-1]_qq).
* V55g: the Pearson correlation of the child profiles is invariant to a
  common shift; rho = (s^2/4 - v/2) / (s^2/4 + v/2); with D = I and one
  spread, 1 - rho = 4 I_1 / I_3 + O((I_1/I_3)^2).
* V55h: cond S_W(p) = (d_max/d_min)(1 + delta(|a|+|b|))/(1 - delta(|a|+|b|)).
* V55i: the raw bulk with scales (n, n) and the per-cell bulk y/n with
  (1, 1/n) have log-likelihoods that differ by G log n.
"""

from __future__ import annotations

import itertools
import json
import math

import numpy as np
import sympy as sp


def _rec(i, claim, kind, ok, detail, status=None):
    return {
        "id": i,
        "claim": claim,
        "kind": kind,
        "status": status or ("pass" if ok else "fail"),
        "detail": detail,
        "tex_line": "",
    }


B = sp.Matrix([
    [1 / sp.sqrt(2), 0, sp.Rational(1, 2)],
    [-1 / sp.sqrt(2), 0, sp.Rational(1, 2)],
    [0, 1 / sp.sqrt(2), -sp.Rational(1, 2)],
    [0, -1 / sp.sqrt(2), -sp.Rational(1, 2)],
])
COMPOSITIONS = [
    (0.25, 0.25, 0.25, 0.25),
    (0.35, 0.15, 0.30, 0.20),
    (0.45, 0.10, 0.35, 0.10),
    (0.55, 0.05, 0.30, 0.10),
]
Z = 1.959963984540054


def _involutions(g):
    h = g // 2
    h1 = sp.zeros(g, g)
    h2 = sp.zeros(g, g)
    for i in range(h):
        h1[i, h + i] = h1[h + i, i] = 1
    for i in range(0, g, 2):
        h2[i, i + 1] = h2[i + 1, i] = 1
    return h1, h2


def _orbit_diag(g, values):
    # Orbit m = {2m, 2m+1, 2m+h, 2m+1+h} (0-based).
    h = g // 2
    out = [None] * g
    for m in range(g // 4):
        for k in (2 * m, 2 * m + 1, 2 * m + h, 2 * m + 1 + h):
            out[k] = values[m]
    return out


def _alternate(g, half):
    h = g // 2
    v = [0] * g
    for i in range(h):
        v[i + half * h] = (-1) ** i
    return v


def closed_form(a, b, delta, g, n, n0, i1, i2, parent):
    """Tangent information (b1, b2, b3) from the joint eigenbasis.

    parent = (alpha, s_A, s_B, kappa): alpha = sum of 1/d over one half.
    Works with sympy or float inputs."""
    lam = {(e1, e2): 1 + delta * (a * e1 + b * e2) for e1 in (1, -1) for e2 in (1, -1)}
    q = sp.Rational(1, 4) * g if isinstance(g, sp.Basic) else g / 4
    cov11 = delta**2 * q * sum(1 / lam[e] ** 2 for e in lam)
    cov12 = delta**2 * q * sum(e[0] * e[1] / lam[e] ** 2 for e in lam)
    plus, minus = 1 / lam[(1, -1)], 1 / lam[(-1, -1)]
    half = sp.Rational(1, 2) if isinstance(delta, sp.Basic) else 0.5
    m11 = n * i1 / n0 * half * (plus + minus)
    m22 = n * i2 / n0 * half * (plus + minus)
    root = sp.sqrt(i1 * i2) if isinstance(i1, sp.Basic) else math.sqrt(i1 * i2)
    m12 = n * root / n0 * half * (plus - minus)
    alpha, s_a, s_b, kappa = parent
    m33 = n * alpha / kappa * half * (
        (s_a - s_b) ** 2 / lam[(1, 1)] + (s_a + s_b) ** 2 / lam[(-1, 1)]
    )
    mean = [[m11, m12, 0], [m12, m22, 0], [0, 0, m33]]
    cov = [[cov11, cov12, 0], [cov12, cov11, 0], [0, 0, 0]]
    return mean, cov


def _numpy_design(g, rho, n0=1000, delta=0.85, kappa=1.0, f=(0.65, 0.15)):
    h = g // 2
    m = g // 4
    levels = np.exp(np.linspace(0.0, math.log(10.0), m))
    d = np.array(_orbit_diag(g, list(levels)), dtype=float)
    h1 = np.zeros((g, g))
    h2 = np.zeros((g, g))
    h1[np.arange(h), h + np.arange(h)] = 1
    h1[h + np.arange(h), np.arange(h)] = 1
    for i in range(0, g, 2):
        h2[i, i + 1] = h2[i + 1, i] = 1
    r = np.sqrt(d)
    sig = []
    for sign, hq in ((1, h1), (-1, h1), (1, h2), (-1, h2)):
        sig.append(kappa * (r[:, None] * (np.eye(g) + sign * delta * hq) * r[None, :]))
    icov = g * delta**2
    imean = [icov * (1 - fq) / fq for fq in f]
    v1 = np.array(_alternate(g, 0), dtype=float) / math.sqrt(h)
    v2 = np.array(_alternate(g, 1), dtype=float) / math.sqrt(h)
    d1 = math.sqrt(imean[0] * kappa / n0) * r * v1
    d2 = math.sqrt(imean[1] * kappa / n0) * r * v2
    spreads = [2 * math.sqrt(np.var(dq) / 2 * (1 + rho) / (1 - rho)) for dq in (d1, d2)]
    ma = np.r_[np.full(h, spreads[0]), np.zeros(h)]
    mb = np.r_[np.zeros(h), np.full(h, spreads[1])]
    mu = np.c_[ma + d1 / math.sqrt(2), ma - d1 / math.sqrt(2),
               mb + d2 / math.sqrt(2), mb - d2 / math.sqrt(2)] + 17.0
    return dict(mu=mu, sigma=sig, d=d, imean=imean, spreads=spreads,
                alpha=float(np.sum(1 / d[:h])), kappa=kappa)


def _brute_information(des, p, n, family):
    bmat = np.array(B.evalf(), dtype=float)
    sig = des["sigma"]
    s = sum(pj * sj for pj, sj in zip(p, sig))
    if family == "EEE":
        sig = [s] * 4
    sinv = np.linalg.inv(s)
    dmu = des["mu"] @ bmat
    mean = n * dmu.T @ sinv @ dmu
    ds = [sum(bmat[j, q] * sig[j] for j in range(4)) for q in range(3)]
    cov = np.array([[0.5 * np.trace(sinv @ ds[q] @ sinv @ ds[r]) for r in range(3)]
                    for q in range(3)])
    return mean, cov


def _widths(total, gls):
    bmat = np.array(B.evalf(), dtype=float)
    vt = np.linalg.inv(total)
    vg = np.linalg.inv(gls)
    contrast = {"p1-p2": 2 * vt[0, 0], "p3-p4": 2 * vt[1, 1], "parents": 4 * vt[2, 2]}
    out = {k: 2 * Z * math.sqrt(v) for k, v in contrast.items()}
    for j in range(4):
        out[f"p{j + 1}"] = 2 * Z * math.sqrt(bmat[j] @ vt @ bmat[j])
    out["gain_b1"] = math.sqrt(vg[0, 0] / vt[0, 0])
    out["gain_b2"] = math.sqrt(vg[1, 1] / vt[1, 1])
    return out


def run():
    out = []
    delta, kappa, d1s, d2s = sp.symbols("delta kappa d_1 d_2", positive=True)
    a, b = sp.symbols("a b", real=True)
    g8 = 8

    # V55a
    ok_a = sp.simplify(B.T * B - sp.eye(3)).is_zero_matrix
    ok_a &= all(sp.simplify(sum(B[:, q])) == 0 for q in range(3))
    out.append(_rec(
        "V55a",
        r"The balances $\boldsymbol b_1=(1,-1,0,0)/\sqrt2$, $\boldsymbol b_2=(0,0,1,-1)/\sqrt2$, $\boldsymbol b_3=(1,1,-1,-1)/2$ are orthonormal with zero sums",
        "exact", ok_a, r"$\mathbf B^\top\mathbf B=\mathbf I_3$, $\mathbf 1^\top\mathbf B=\mathbf 0$",
    ))

    # V55b
    h1, h2 = _involutions(g8)
    dd = sp.diag(*_orbit_diag(g8, [d1s, d2s]))
    droot = sp.diag(*[sp.sqrt(x) for x in _orbit_diag(g8, [d1s, d2s])])
    ok_b = (h1 == h1.T) and (h2 == h2.T)
    ok_b &= (h1 * h1 == sp.eye(g8)) and (h2 * h2 == sp.eye(g8))
    ok_b &= (h1 * h2 == h2 * h1) and (h1 * h2).trace() == 0
    ok_b &= (dd * h1 == h1 * dd) and (dd * h2 == h2 * dd)
    sig = [kappa * droot * (sp.eye(g8) + s * delta * hq) * droot
           for s, hq in ((1, h1), (-1, h1), (1, h2), (-1, h2))]
    x = sp.symbols("x")
    polys = [sp.Poly(sp.factor((sj - x * sp.eye(g8)).det()), x) for sj in sig]
    ok_b &= all(sp.expand(polys[0].as_expr() - pj.as_expr()) == 0 for pj in polys[1:])
    out.append(_rec(
        "V55b",
        r"$\mathbf H_1$ (swap of the two halves) and $\mathbf H_2$ (swap within pairs) are symmetric involutions that commute with $\mathrm{tr}(\mathbf H_1\mathbf H_2)=0$; a variance constant on the orbits $\{2m-1,2m,2m-1+G/2,2m+G/2\}$ commutes with both, and the four covariances $\kappa\mathbf D^{1/2}(\mathbf I\pm\delta\mathbf H_q)\mathbf D^{1/2}$ share one spectrum",
        "exact", ok_b, r"$G=8$, $\delta,\kappa,d_1,d_2$ symbolic; characteristic polynomials equal",
    ))

    # V55c
    p0 = [sp.Rational(1, 4)] * 4
    sw0 = sp.simplify(sum((pj * sj for pj, sj in zip(p0, sig)), sp.zeros(g8, g8)))
    ok_c = sp.simplify(sw0 - kappa * dd).is_zero_matrix
    sw0inv = sw0.inv()
    ds = [sum((B[j, q] * sig[j] for j in range(4)), sp.zeros(g8, g8)) for q in range(3)]
    icov0 = sp.Matrix(3, 3, lambda q, r: sp.simplify(
        (sw0inv * ds[q] * sw0inv * ds[r]).trace() / 2))
    ok_c &= sp.simplify(icov0 - sp.diag(g8 * delta**2, g8 * delta**2, 0)).is_zero_matrix
    # Matched EEE: every type shares S_W(p*), so dS = 0.
    eee = [sw0] * 4
    ok_c &= all(sum((B[j, q] * eee[j] for j in range(4)), sp.zeros(g8, g8)).is_zero_matrix
                for q in range(3))
    out.append(_rec(
        "V55c",
        r"$\boldsymbol S_W(\boldsymbol p_0)=\kappa\mathbf D$ and the single-cell covariance information along $(\boldsymbol b_1,\boldsymbol b_2,\boldsymbol b_3)$ is $\mathrm{diag}(G\delta^2,G\delta^2,0)$ at $\boldsymbol p_0$; the matched EEE family carries none",
        "exact", ok_c, r"$G=8$, $\tfrac12\mathrm{tr}(\boldsymbol S^{-1}\partial_q\boldsymbol S\,\boldsymbol S^{-1}\partial_r\boldsymbol S)$ from the matrices",
    ))

    # V55d
    n0, i1, i2, f = sp.symbols("n_0 I_1 I_2 f", positive=True)
    h = g8 // 2
    v1 = sp.Matrix(_alternate(g8, 0)) / sp.sqrt(h)
    v2 = sp.Matrix(_alternate(g8, 1)) / sp.sqrt(h)
    dq1 = sp.sqrt(i1 * kappa / n0) * droot * v1
    dq2 = sp.sqrt(i2 * kappa / n0) * droot * v2
    sa, sb = sp.symbols("s_A s_B", positive=True)
    par = sp.Matrix([sa] * h + [-sb] * h)  # m_A - m_B
    cols = [dq1, dq2, par]
    imean0 = sp.Matrix(3, 3, lambda q, r: sp.simplify(n0 * (cols[q].T * sw0inv * cols[r])[0]))
    ok_d = sp.simplify(imean0[0, 0] - i1) == 0 and sp.simplify(imean0[1, 1] - i2) == 0
    ok_d &= all(sp.simplify(imean0[q, r]) == 0 for q, r in ((0, 1), (0, 2), (1, 2)))
    icov = g8 * delta**2
    ok_d &= sp.simplify(icov / (icov + icov * (1 - f) / f) - f) == 0
    out.append(_rec(
        "V55d",
        r"With $\boldsymbol d_q=\sqrt{I_q\kappa/n_0}\,\mathbf D^{1/2}\boldsymbol v_q$ ($\boldsymbol v_q$ alternating within the pairs of one half), $n_0\boldsymbol d_q^\top\boldsymbol S_W(\boldsymbol p_0)^{-1}\boldsymbol d_q=I_q$, the mean cross terms vanish at $\boldsymbol p_0$, and $I_q=G\delta^2(1-f_q)/f_q$ gives the covariance share $f_q$",
        "exact", ok_d, r"$G=8$, parent spreads $s_A,s_B$ symbolic",
    ))

    # V55e (i): closed form against the symbolic G = 8 matrices at any (a, b).
    pa = [sp.Rational(1, 4) + a / 2, sp.Rational(1, 4) - a / 2,
          sp.Rational(1, 4) + b / 2, sp.Rational(1, 4) - b / 2]
    swp = sum((pj * sj for pj, sj in zip(pa, sig)), sp.zeros(g8, g8))
    rng = np.random.default_rng(20261208)
    ok_e = True
    n = sp.symbols("n", positive=True)
    # Exact in a, b, delta at rational orbit variances (symbolic inverse of
    # the 8 x 8 matrix with free d's is slow and D cancels by construction).
    subs_d = {d1s: sp.Rational(3, 2), d2s: sp.Rational(7, 3), kappa: sp.Rational(5, 4)}
    swp_r = swp.subs(subs_d)
    swinv = swp_r.inv()
    ds_r = [m.subs(subs_d) for m in ds]
    cols_r = [c.subs(subs_d) for c in cols]
    mean_m = sp.Matrix(3, 3, lambda q, r: n * (cols_r[q].T * swinv * cols_r[r])[0])
    cov_m = sp.Matrix(3, 3, lambda q, r: (swinv * ds_r[q] * swinv * ds_r[r]).trace() / 2)
    alpha = 2 / subs_d[d1s] + 2 / subs_d[d2s]
    mc, cc = closed_form(a, b, delta, sp.Integer(g8), n, n0, i1, i2,
                         (alpha, sa, sb, subs_d[kappa]))
    diff = (mean_m - sp.Matrix(mc)).applyfunc(lambda e: sp.cancel(sp.together(e)))
    diff2 = (cov_m - sp.Matrix(cc)).applyfunc(lambda e: sp.cancel(sp.together(e)))
    ok_exact = diff.is_zero_matrix and diff2.is_zero_matrix

    # V55e (ii): every design cell, closed form against brute-force G x G.
    worst = 0.0
    table = []
    for g, rho in itertools.product((40, 80, 160), (0.99, 0.90)):
        des = _numpy_design(g, rho)
        for p, nn, fam in itertools.product(COMPOSITIONS, (250, 1000, 4000), ("EEV", "EEE")):
            mb_, cb_ = _brute_information(des, p, nn, fam)
            aa, bb = p[0] - p[1], p[2] - p[3]
            m_cf, c_cf = closed_form(aa, bb, 0.85, g, nn, 1000, des["imean"][0],
                                     des["imean"][1],
                                     (des["alpha"], des["spreads"][0], des["spreads"][1], 1.0))
            m_cf = np.array(m_cf, dtype=float)
            c_cf = np.zeros((3, 3)) if fam == "EEE" else np.array(c_cf, dtype=float)
            # Brute EEE mean part uses S_W(p*) of EEV, as the closed form.
            rel = max(np.max(np.abs(mb_ - m_cf)) / np.max(np.abs(m_cf)),
                      np.max(np.abs(cb_ - c_cf)) / max(np.max(np.abs(c_cf)), 1.0))
            worst = max(worst, rel)
            w = _widths(m_cf + c_cf, m_cf)
            table.append((g, rho, p, nn, fam, w))
    ok_num = worst < 1e-10

    # V55e (iii): framework tables (isotropic D, I_mean(b1) = 30 n/1000,
    # I_mean(b2) = 120 n/1000 at G = 80; parents neglected).
    def fw(p, g, nn, i1f, i2f):
        aa, bb = p[0] - p[1], p[2] - p[3]
        m_cf, c_cf = closed_form(aa, bb, 0.85, g, nn, 1000, i1f, i2f, (1.0, 1e6, 1e6, 1.0))
        tot = np.array(m_cf, dtype=float) + np.array(c_cf, dtype=float)
        m_arr = np.array(m_cf, dtype=float)
        vt = np.linalg.inv(tot)
        bm = np.array(B.evalf(), dtype=float)
        f1 = c_cf[0][0] / tot[0, 0]
        f2 = c_cf[1][1] / tot[1, 1]
        return dict(
            f1=f1, f2=f2,
            sd1=1 / math.sqrt(tot[0, 0]), sd2=1 / math.sqrt(tot[1, 1]),
            w12=2 * Z * math.sqrt(2 * vt[0, 0]), w34=2 * Z * math.sqrt(2 * vt[1, 1]),
            g1=math.sqrt(tot[0, 0] / m_arr[0, 0]), g2=math.sqrt(tot[1, 1] / m_arr[1, 1]),
            p1=2 * Z * math.sqrt(bm[0] @ vt @ bm[0]), p3=2 * Z * math.sqrt(bm[2] @ vt @ bm[2]),
        )
    p0f = COMPOSITIONS[0]
    rows = {
        250: (0.885, 0.124, 0.686, 2.95, 0.658, 0.107, 0.592, 1.71),
        1000: (0.658, 0.107, 0.592, 1.71, 0.325, 0.075, 0.416, 1.22),
        4000: (0.325, 0.075, 0.416, 1.22, 0.107, 0.043, 0.239, 1.06),
    }
    marg = {250: (0.343, 0.296), 1000: (0.296, 0.208), 4000: (0.208, 0.120)}
    mism = []
    for nn, ref in rows.items():
        r = fw(p0f, 80, nn, 30.0, 120.0)
        got = (r["f1"], r["sd1"], r["w12"], r["g1"], r["f2"], r["sd2"], r["w34"], r["g2"])
        for k, (u, v) in enumerate(zip(got, ref)):
            tol = 0.0051 if k in (3, 7) else 0.00051
            if abs(u - v) > tol:
                mism.append(f"n={nn} col{k}: {u:.4f} vs {v}")
        if abs(r["p1"] - marg[nn][0]) > 0.00051 or abs(r["p3"] - marg[nn][1]) > 0.00051:
            mism.append(f"n={nn} marginals {r['p1']:.4f},{r['p3']:.4f} vs {marg[nn]}")
    for g, wref in ((20, 0.592), (40, 0.418), (80, 0.296), (160, 0.209)):
        r = fw(p0f, g, 1000, 30.0 * g / 80, 120.0 * g / 80)
        if abs(r["p1"] - wref) > 0.00051 or abs(r["f1"] - 0.658) > 0.00051:
            mism.append(f"G={g}: p1 {r['p1']:.4f} vs {wref}")
    r = fw(COMPOSITIONS[1], 80, 1000, 30.0, 120.0)
    off = (r["f1"], r["f2"], r["p1"], r["p3"])
    for u, v, nm in zip(off, (0.656, 0.323, 0.279, 0.196), ("f1", "f2", "p1", "p3")):
        if abs(u - v) > 0.0011:
            mism.append(f"p=(.35,.15,.30,.20) {nm}: {u:.4f} vs {v}")

    # Our design, G = 80, n0: the predicted values quoted in the plan.
    ours = {(t[0], t[1], t[2], t[3], t[4]): t[5] for t in table}
    w80 = ours[(80, 0.99, p0f, 1000, "EEV")]
    w160 = ours[(160, 0.99, p0f, 1000, "EEV")]
    ok_ours = (abs(w80["gain_b1"] - 1.690) < 5e-4 and abs(w80["p1"] - 0.294) < 1e-3
               and abs(w80["gain_b2"] - 1.085) < 5e-4 and abs(w80["p3"] - 0.141) < 1e-3
               and abs(w160["p1"] - 0.208) < 1e-3)
    # rho changes the contrast widths by nothing (b3 decouples at every p).
    ok_rho = all(
        abs(ours[(g, 0.99, p, nn, fam)][k] - ours[(g, 0.90, p, nn, fam)][k]) < 1e-12
        for g in (40, 80, 160) for p in COMPOSITIONS for nn in (250, 1000, 4000)
        for fam in ("EEV", "EEE") for k in ("p1-p2", "p3-p4", "gain_b1", "gain_b2")
    )
    ok_e = ok_exact and ok_num and ok_ours and ok_rho
    ranges = {k: (min(t[5][k] for t in table), max(t[5][k] for t in table))
              for k in ("p1-p2", "p3-p4", "p1", "p3", "gain_b1")}
    status = "fail" if not ok_e else ("flag" if mism else "pass")
    out.append(_rec(
        "V55e",
        r"Tangent information at any composition: covariance part $\delta^2(G/4)\sum_{\epsilon}\epsilon_q\epsilon_r/\lambda_\epsilon^2$, mean part $(n/n_0)\sqrt{I_qI_r}\,\tfrac12(1/\lambda_{+-}\pm1/\lambda_{--})$ with $\lambda_{\epsilon}=1+\delta(a\epsilon_1+b\epsilon_2)$, $a=p_1-p_2$, $b=p_3-p_4$; the parent balance decouples, so $\rho_{12}$ leaves the contrast widths unchanged; Cram\'er--Rao widths at all 144 design cells; framework tables reproduced",
        "numeric", ok_e,
        (f"exact at G=8 (a, b, delta symbolic): {ok_exact}; brute force G x G, 144 cells, "
         f"max rel. error {worst:.1e}; G=80, n0: gain b1 {w80['gain_b1']:.3f}, width p1 "
         f"{w80['p1']:.3f}, gain b2 {w80['gain_b2']:.3f}, width p3 {w80['p3']:.3f}; G=160 width p1 "
         f"{w160['p1']:.3f}; ranges over cells: "
         + "; ".join(f"{k} [{u:.3f}, {v:.3f}]" for k, (u, v) in ranges.items())
         + ("; framework deviations: " + " | ".join(mism) if mism else "; framework tables to 3 decimals")),
        status=status,
    ))

    # V55f: oracle GLS in tangent coordinates.
    xm = sp.Matrix(3, 2, sp.symbols("x0:6"))
    wv = sp.symbols("w0:3", positive=True)
    W = sp.diag(*wv)  # precision n S^-1 in an eigenbasis
    A = (xm.T * W * xm).inv() * xm.T * W
    ok_f = sp.simplify(A * xm - sp.eye(2)).is_zero_matrix  # unbiased
    ok_f &= sp.simplify(A * W.inv() * A.T - (xm.T * W * xm).inv()).is_zero_matrix
    out.append(_rec(
        "V55f",
        r"The oracle GLS estimator (covariance frozen at $\boldsymbol p^\star$) is unbiased in tangent coordinates with covariance $\mathbf I_{\rm mean}^{-1}$; its SD ratio to the full likelihood is $\sqrt{[\mathbf I_{\rm mean}^{-1}]_{qq}/[\mathbf I_T^{-1}]_{qq}}$, $\sqrt{I_T/I_{\rm mean}}$ at $\boldsymbol p_0$",
        "exact", ok_f, r"$3\times2$ symbolic design, diagonal precision",
    ))

    # V55g: Pearson correlation.
    gsym = 8
    s = sp.Symbol("s", positive=True)
    e0, e2 = sp.symbols("e0 e2", positive=True)
    m = sp.Matrix([s] * (gsym // 2) + [0] * (gsym // 2))
    # d alternates within pairs: sum zero and orthogonal to m.
    dv = sp.Matrix([e0, -e0, e2, -e2] + [0] * (gsym // 2))
    c = sp.Symbol("c", real=True)

    def pearson(xv, yv):
        xc = xv - sp.ones(gsym, 1) * sum(xv) / gsym
        yc = yv - sp.ones(gsym, 1) * sum(yv) / gsym
        return (xc.T * yc)[0] / sp.sqrt((xc.T * xc)[0] * (yc.T * yc)[0])

    x1 = m + dv / sp.sqrt(2)
    x2 = m - dv / sp.sqrt(2)
    rho0 = pearson(x1, x2)
    ok_g = sp.simplify(pearson(x1 + c * sp.ones(gsym, 1), x2 + c * sp.ones(gsym, 1)) - rho0) == 0
    vd = sum(dv.applyfunc(lambda e: e**2)) / gsym  # mean zero
    ok_g &= sp.simplify(rho0 - (s**2 / 4 - vd / 2) / (s**2 / 4 + vd / 2)) == 0
    # D = I, one spread: I_1 = n0 |d|^2 / kappa, I_3 = n0 G s^2 / kappa.
    eps, i1s, i3s = sp.symbols("epsilon I_1 I_3", positive=True)
    vd_i = i1s / gsym
    s2 = i3s / gsym
    one_minus = 1 - (s2 / 4 - vd_i / 2) / (s2 / 4 + vd_i / 2)
    ser = sp.series(one_minus.subs(i1s, eps * i1s), eps, 0, 2).removeO()
    ok_g &= sp.simplify(ser - 4 * eps * i1s / i3s) == 0
    out.append(_rec(
        "V55g",
        r"The Pearson correlation of the child profiles $\boldsymbol m\pm\boldsymbol d/\sqrt2$ is unchanged by a common shift and equals $(s^2/4-v_d/2)/(s^2/4+v_d/2)$ ($v_d$ the variance of $\boldsymbol d$ over genes, $s$ the parent spread); with $\mathbf D=\mathbf I$ and one spread, $1-\rho=4I_1/I_3+O((I_1/I_3)^2)$",
        "series", ok_g, r"$G=8$ symbolic; the last relation holds only for $\mathbf D=\mathbf I$, one spread",
    ))

    # V55h: condition number of S_W(p).
    ok_h = True
    lam = [1 + delta * (a * e1 + b * e2) for e1 in (1, -1) for e2 in (1, -1)]
    swp_eigs = swp.subs({kappa: 1, d1s: 1, d2s: 1}).eigenvals()
    ok_h &= set(sp.expand(e) for e in swp_eigs) == set(sp.expand(e) for e in lam)
    got = []
    for p in COMPOSITIONS:
        aa, bb = abs(p[0] - p[1]), abs(p[2] - p[3])
        got.append((1 + 0.85 * (aa + bb)) / (1 - 0.85 * (aa + bb)))
    ok_h &= all(abs(u - v) < 0.006 for u, v in zip(got, (1.0, 1.685, 3.082, 3.938)))
    out.append(_rec(
        "V55h",
        r"$\mathrm{cond}\,\boldsymbol S_W(\boldsymbol p)=(d_{\max}/d_{\min})\,(1+\delta(|a|+|b|))/(1-\delta(|a|+|b|))$; in the $\mathbf D$-metric $1$, $1.68$, $3.08$, $3.94$ at the four compositions, and $\mathrm{cond}\,\boldsymbol\Sigma_{W,j}=(1+\delta)/(1-\delta)=12.3$",
        "exact", ok_h, "D-metric values " + ", ".join(f"{u:.3f}" for u in got),
    ))

    # V55i: scale equivariance of the Gaussian log-likelihood.
    gg = 3
    y = sp.Matrix(sp.symbols("y0:3"))
    mv = sp.Matrix(sp.symbols("m0:3"))
    L = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"l{i}{j}") if j <= i else 0)
    S = L * L.T

    def loglik(yv, mean, cov):
        r = yv - mean
        return -sp.Rational(1, 2) * (gg * sp.log(2 * sp.pi) + sp.log(cov.det())
                                     + (r.T * cov.inv() * r)[0])

    raw = loglik(y, n * mv, n * S)
    per_cell = loglik(y / n, mv, S / n)
    ok_i = sp.simplify(sp.expand_log(raw - per_cell, force=True) + gg * sp.log(n)) == 0
    out.append(_rec(
        "V55i",
        r"The raw bulk $\boldsymbol y\sim\mathcal N(n\tilde{\boldsymbol\mu}\boldsymbol p,n\boldsymbol S_W)$ and the per-cell bulk $\boldsymbol y/n\sim\mathcal N(\tilde{\boldsymbol\mu}\boldsymbol p,\boldsymbol S_W/n)$ have log-likelihoods that differ by $-G\log n$, free of $\boldsymbol p$: same MLE and likelihood-ratio intervals",
        "exact", ok_i, r"$G=3$, Cholesky factor symbolic",
    ))
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
