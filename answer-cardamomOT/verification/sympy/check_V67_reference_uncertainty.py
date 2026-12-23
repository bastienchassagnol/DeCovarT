# /// script
# requires-python = ">=3.10"
# dependencies = ["sympy==1.14.0", "mpmath"]
# ///
"""V67: derivatives of the two bulk likelihoods and uncertainty of the
estimated reference (article/decovart-appendix.tex, Appendices A.4, A.8 and
B.2).

V67a: score and Hessian of the single-cell log-likelihood in (p, c, phi),
S_W linear in p, against exact differentiation at a rational point.
V67b: score and Hessian of the population log-likelihood, S = sum p_j^2 S_j
(second derivative of S not zero), against exact differentiation.
V67c: noisy reference means, spherical noise sigma^2, C_1 and C_2 cells, no
bulk noise, known scale: the ratio of expectations of the least-squares
estimate of p is (p D + N_2)/(D + N_1 + N_2), N_j = G sigma^2 / C_j,
D = |mu_1 - mu_2|^2: the estimate is pulled towards C_1/(C_1 + C_2), and
redrawing the reference once more moves it further the same way.
V67d: maximising the joint Gaussian likelihood of the reference means and of
the bulk over the latent means (FIML) leaves r' (phi S_W + c^2 sum p_j^2
Sigma_j / C_j)^{-1} r; the expected criterion is minimised at the truth
in the setting of V67c, whereas the plug-in criterion is not; with n free,
-G/2 log(phi) is unbounded as phi -> 0. Integrating the means under a flat
prior adds the log-determinant of the same covariance: the criterion is then
stationary at the truth only when p1 = C_1/(C_1 + C_2).
V67e: with A = I_pp, B = I_p,theta, D = I_theta,theta of the bulk and R the
information of the reference, V_plug = A^-1 <= V_FIML <= V_MT =
A^-1 + A^-1 B R^-1 B' A^-1 (Loewner order), and
V_FIML = A^-1 + A^-1 B (R + D - B' A^-1 B)^-1 B' A^-1.
V67f: Sigma ~ IW((nu0-G-1) Delta, nu0) with C - 1 degrees of freedom of
scatter: the posterior mean is (1-l) S + l Delta,
l = (nu0-G-1)/(nu0-G-1+C-1).
V67g: a latent total T ~ N(m mu, m Sigma) enters the reference update as m
more cells: posterior mean (C xbar + T)/(C + m), precision (C + m).
V67h: Gaussian cells with covariance Sigma_bio + T: the Fisher information is
singular along (E, -E). One donor: E[S] = Sigma_W is free of Sigma_B, while
Var(xbar) = Sigma_B + Sigma_W/C = (Sigma_B + Sigma_W)/C_eff with
C_eff = C/{1 + (C-1) ICC}.
V67i: one within-type covariance Sigma, V = phi Sigma + c^2 sum p_j^2/C_j Sigma:
E[r' Sigma^-1 r]/G at the true composition is phi (1 + n sum p_j^2/C_j), with
n = c^2/phi; the shift of the refits of V67c is D/(D + 2N_1 + 2N_2) of the bias.
V67j: at fixed scale factors and a zero residual, the curvature of the
single-cell log-likelihood along a contrast d is I^cov - I^Mah, positive when
the covariance-derivative term is the larger; example with S_1 = I, S_2 = 4 I
(168/125), whose log-likelihood is finite at both vertices of the simplex.
"""

from __future__ import annotations

import sympy as sp

R = sp.Rational


def _rec(id_, claim, kind, status, detail, tex_line=""):
    return {"id": id_, "claim": claim, "kind": kind, "status": status,
            "detail": detail, "detail_full": detail, "tex_line": tex_line}


def _zero(e) -> bool:
    if isinstance(e, sp.MatrixBase):
        return all(_zero(x) for x in e)
    return sp.simplify(sp.cancel(sp.together(e))) == 0


def _psd(M) -> bool:
    n = M.rows
    minors = [M.extract(list(ix), list(ix)).det() for k in range(1, n + 1)
              for ix in sp.utilities.iterables.combinations(range(n), k)]
    return all(sp.nsimplify(m) >= 0 for m in minors)


MU = sp.Matrix([[3, 1, 2], [1, 2, 5]])
SIG = [sp.Matrix([[2, 1], [1, 3]]), sp.Matrix([[1, 0], [0, 2]]),
       sp.Matrix([[3, -1], [-1, 1]])]
Y = sp.Matrix([7, 4])
P0 = [R(1, 5), R(3, 10), R(1, 2)]


def _exact(ell, syms, at):
    g = sp.Matrix([sp.diff(ell, s) for s in syms]).subs(at)
    H = sp.hessian(ell, syms).subs(at)
    return g.applyfunc(sp.nsimplify), H.applyfunc(sp.nsimplify)


def run():
    out = []
    p = sp.symbols("p1:4", positive=True)
    c, phi = sp.symbols("c phi", positive=True)
    pv = sp.Matrix(p)
    G, J = 2, 3
    tr = lambda M: M.trace()
    q = lambda a, M, b: (a.T * M * b)[0]

    # V67a: single-cell law ------------------------------------------------
    S = sum((p[j] * SIG[j] for j in range(J)), sp.zeros(2, 2))
    r = Y - c * MU * pv
    ell = -R(G, 2) * sp.log(phi) - R(1, 2) * sp.log(S.det()) \
        - q(r, S.inv(), r) / (2 * phi)
    at = {**dict(zip(p, P0)), c: 2, phi: 3}
    g, H = _exact(ell, [*p, c, phi], at)
    W, rv = S.subs(at).inv(), r.subs(at)
    w, m = W * rv, MU * sp.Matrix(P0)
    mu = [MU[:, j] for j in range(J)]
    cv, fv = sp.Integer(2), sp.Integer(3)
    gf = sp.Matrix(
        [(cv * q(mu[j], W, rv) + q(w, SIG[j], w) / 2) / fv
         - tr(W * SIG[j]) / 2 for j in range(J)]
        + [(m.T * w)[0] / fv, -R(G, 2) / fv + q(rv, W, rv) / (2 * fv**2)])
    Hf = sp.zeros(5, 5)
    for j in range(J):
        for k in range(J):
            Hf[j, k] = tr(W * SIG[j] * W * SIG[k]) / 2 - (
                cv**2 * q(mu[j], W, mu[k])
                + cv * (q(mu[j], W * SIG[k], w) + q(mu[k], W * SIG[j], w))
                + q(w, SIG[j] * W * SIG[k], w)) / fv
        Hf[j, 3] = Hf[3, j] = ((mu[j].T * w)[0] - cv * q(mu[j], W, m)
                               - q(m, W * SIG[j], w)) / fv
        Hf[j, 4] = Hf[4, j] = -(cv * (mu[j].T * w)[0]
                                + q(w, SIG[j], w) / 2) / fv**2
    Hf[3, 3] = -q(m, W, m) / fv
    Hf[3, 4] = Hf[4, 3] = -(m.T * w)[0] / fv**2
    Hf[4, 4] = R(G, 2) / fv**2 - q(rv, W, rv) / fv**3
    ok = _zero(g - gf) and _zero(H - Hf)
    out.append(_rec("V67a", "Score and Hessian of the single-cell "
                    "log-likelihood in $(p,c,\\phi)$", "exact",
                    "pass" if ok else "fail",
                    f"score {_zero(g - gf)}, $5\\times5$ Hessian {_zero(H - Hf)}"))

    # V67b: population law ---------------------------------------------------
    Sp = sum((p[j]**2 * SIG[j] for j in range(J)), sp.zeros(2, 2))
    rp = Y - MU * pv
    ellp = -R(1, 2) * sp.log(Sp.det()) - q(rp, Sp.inv(), rp) / 2
    at = dict(zip(p, P0))
    g, H = _exact(ellp, list(p), at)
    O, rv = Sp.subs(at).inv(), rp.subs(at)
    w = O * rv
    gf = sp.Matrix([-P0[j] * tr(O * SIG[j]) + (mu[j].T * w)[0]
                    + P0[j] * q(w, SIG[j], w) for j in range(J)])
    Hf = sp.zeros(J, J)
    for j in range(J):
        for k in range(J):
            Hf[j, k] = (2 * P0[j] * P0[k] * tr(O * SIG[j] * O * SIG[k])
                        - q(mu[j], O, mu[k])
                        - 2 * P0[k] * q(mu[j], O * SIG[k], w)
                        - 2 * P0[j] * q(mu[k], O * SIG[j], w)
                        - 4 * P0[j] * P0[k] * q(w, SIG[j] * O * SIG[k], w))
            if j == k:
                Hf[j, k] += q(w, SIG[j], w) - tr(O * SIG[j])
    ok = _zero(g - gf) and _zero(H - Hf)
    out.append(_rec("V67b", "Score and Hessian of the population "
                    "log-likelihood in $p$", "exact", "pass" if ok else "fail",
                    f"score {_zero(g - gf)}, $3\\times3$ Hessian {_zero(H - Hf)}"))

    # V67c: attenuation ------------------------------------------------------
    p1, D, N1, N2, C1, C2, s2, Gs = sp.symbols(
        "p1 D N1 N2 C1 C2 sigma2 G", positive=True)
    # one gene: d_hat = d + v1 - v2, y - mu2_hat = p d - v2 (sum over G genes)
    d, v1, v2 = sp.symbols("d v1 v2", real=True)
    ev = lambda e: sum(  # E over independent centred v1, v2
        co * {(0, 0): 1, (2, 0): s2 / C1, (0, 2): s2 / C2}.get(mon, 0)
        for mon, co in sp.Poly(sp.expand(e), v1, v2).terms()
        if mon in {(0, 0), (2, 0), (0, 2)})
    num, den = ev((d + v1 - v2) * (p1 * d - v2)), ev((d + v1 - v2)**2)
    lim = (p1 * D + N2) / (D + N1 + N2)
    sub = {D: Gs * d**2, N1: Gs * s2 / C1, N2: Gs * s2 / C2}
    ok1 = _zero(num / den - lim.subs(sub))
    fixed = sp.solve(sp.Eq(lim, p1), p1)[0]
    ok2 = _zero(fixed.subs(sub) - C1 / (C1 + C2))
    twice = lim.subs({N1: 2 * N1, N2: 2 * N2}, simultaneous=True)
    ok3 = _zero((twice - fixed) / (lim - fixed)
                - (D + N1 + N2) / (D + 2 * N1 + 2 * N2))
    out.append(_rec("V67c", "Noisy reference means pull the least-squares "
                    "composition towards $C_1/(C_1+C_2)$; a second draw of the "
                    "reference pulls it further", "exact",
                    "pass" if ok1 and ok2 and ok3 else "fail",
                    f"limit {ok1}; fixed point {ok2}; second draw {ok3}"))

    # V67d: FIML ---------------------------------------------------------------
    S1, S2 = SIG[0], SIG[1]
    pp, Cs = [R(1, 3), R(2, 3)], [4, 7]
    M1, M2 = sp.Matrix(sp.symbols("a1:3")), sp.Matrix(sp.symbols("b1:3"))
    x1, x2, y = sp.Matrix([3, 1]), sp.Matrix([1, 2]), sp.Matrix([5, 4])
    SW = pp[0] * S1 + pp[1] * S2
    Qj = (Cs[0] * q(x1 - M1, S1.inv(), x1 - M1)
          + Cs[1] * q(x2 - M2, S2.inv(), x2 - M2))
    rr = y - cv * (pp[0] * M1 + pp[1] * M2)
    Qt = Qj + q(rr, (fv * SW).inv(), rr)
    un = [*M1, *M2]
    sol = sp.solve([sp.diff(Qt, u) for u in un], un)
    r0 = y - cv * (pp[0] * x1 + pp[1] * x2)
    V = fv * SW + cv**2 * (pp[0]**2 * S1 / Cs[0] + pp[1]**2 * S2 / Cs[1])
    ok1 = _zero(Qt.subs(sol) - q(r0, V.inv(), r0))
    pt = sp.symbols("p0", positive=True)
    noise = s2 * (p1**2 / C1 + (1 - p1)**2 / C2)
    crit_plug = d**2 * (p1 - pt)**2 + noise      # per gene, expected
    crit_fiml = crit_plug / noise
    ok2 = _zero(sp.diff(crit_fiml, p1).subs(p1, pt))
    ok3 = not _zero(sp.diff(crit_plug, p1).subs(p1, pt))
    lim0 = sp.limit(-R(5) * sp.log(phi) - R(7) / (2 * (phi + 2)), phi, 0, "+")
    ok4 = lim0 == sp.oo
    # flat prior on the means: integrating them adds log det of the same matrix
    crit_flat = crit_fiml + sp.log(noise)
    slope = sp.diff(crit_flat, p1).subs(p1, pt)
    ok5 = not _zero(slope) and _zero(slope.subs(pt, C1 / (C1 + C2)))
    out.append(_rec("V67d", "FIML over the latent means leaves the quadratic "
                    "form in $\\phi S_W+c^2\\sum_j p_j^2\\Sigma_j/C_j$; its "
                    "expected criterion is stationary at the truth; unbounded "
                    "when $n$ is free", "exact",
                    "pass" if ok1 and ok2 and ok3 and ok4 and ok5 else "fail",
                    f"flat-prior marginal not stationary at the truth {ok5}; "
                    f"elimination {ok1}; stationary at truth {ok2}, plug-in "
                    f"not {ok3}; limit $\\phi\\to0$ infinite {ok4}"))

    # V67e: ordering -------------------------------------------------------------
    K = sp.Matrix([[3, 1, 0, 1], [0, 2, 1, 1], [1, 0, 2, 0], [0, 1, 1, 3],
                   [2, 0, 1, 1]])
    I_ = K.T * K
    A, B, Db = I_[:2, :2], I_[:2, 2:], I_[2:, 2:]
    Rf = sp.Matrix([[4, 1], [1, 6]])
    Ai = A.inv()
    Vf = (A - B * (Db + Rf).inv() * B.T).inv()
    Vw = Ai + Ai * B * (Rf + Db - B.T * Ai * B).inv() * B.T * Ai
    Vm = Ai + Ai * B * Rf.inv() * B.T * Ai
    a_, b_, d_, r_ = sp.symbols("a b d r", positive=True)
    ok0 = _zero(1 / (a_ - b_**2 / (d_ + r_))
                - (1 / a_ + (b_ / a_)**2 / (r_ + d_ - b_**2 / a_)))
    ok = ok0 and _zero(Vf - Vw) and _psd(Vf - Ai) and _psd(Vm - Vf)
    out.append(_rec("V67e", "$V_{\\mathrm{plug}}\\preceq V_{\\mathrm{FIML}}"
                    "\\preceq V_{\\mathrm{MT}}$", "exact",
                    "pass" if ok else "fail",
                    f"Woodbury (symbolic scalar, rational blocks) and both "
                    f"differences positive semi-definite: {ok}"))

    # V67f, V67g -------------------------------------------------------------------
    nu0, C, s, dl, lam = sp.symbols("nu0 C s delta lambda", positive=True)
    k = nu0 - Gs - 1
    post = (k * dl + (C - 1) * s) / (nu0 + (C - 1) - Gs - 1)
    l_ = k / (k + C - 1)
    ok = _zero(post - ((1 - l_) * s + l_ * dl))
    out.append(_rec("V67f", "Shrinkage towards the diagonal is the "
                    "inverse-Wishart posterior mean, "
                    "$\\lambda=(\\nu_0-G-1)/(\\nu_0-G-1+C-1)$", "exact",
                    "pass" if ok else "fail", f"{ok}"))
    xb, T, mm, M, s2_ = sp.symbols("xbar T m M s2", positive=True)
    Q2 = (C * (xb - M)**2 + (T - mm * M)**2 / mm) / s2_
    mean = (C * xb + T) / (C + mm)
    ok = _zero(Q2 - ((C + mm) * (M - mean)**2
                     + C * mm / (C + mm) * (xb - T / mm)**2) / s2_)
    out.append(_rec("V67g", "A latent per-type total updates the reference "
                    "as $m$ more cells", "exact", "pass" if ok else "fail",
                    f"completed square: {ok}"))

    # V67h ---------------------------------------------------------------------------
    b, t = sp.symbols("b t", positive=True)
    ll = -R(1, 2) * sp.log(b + t) - s / (2 * (b + t))
    I2 = -sp.hessian(ll, [b, t]).subs(s, b + t)
    ok1 = _zero(I2 * sp.Matrix([1, -1])) and _zero(I2.det())
    SB, SWs = sp.symbols("S_B S_W", positive=True)
    n = 3
    cov = SB * sp.ones(n, n) + SWs * sp.eye(n)
    H_ = sp.eye(n) - sp.ones(n, n) / n
    ok2 = _zero((H_ * cov).trace() / (n - 1) - SWs)
    varm = SB + SWs / C
    icc = SB / (SB + SWs)
    ok3 = _zero((sp.ones(1, n) * cov * sp.ones(n, 1))[0] / n**2
                - varm.subs(C, n)) \
        and _zero(varm - (SB + SWs) * (1 + (C - 1) * icc) / C)
    out.append(_rec("V67h", "Only $\\Sigma_{\\mathrm{bio}}+T$ is identified; "
                    "with one donor the sample covariance is free of "
                    "$\\Sigma_B$, and $C_{\\mathrm{eff}}=C/\\{1+(C-1)"
                    "\\mathrm{ICC}\\}$", "exact",
                    "pass" if ok1 and ok2 and ok3 else "fail",
                    f"singular along $(E,-E)$ {ok1}; $E[S]=\\Sigma_W$ {ok2}; "
                    f"design effect {ok3}"))
    # V67i ---------------------------------------------------------------------------
    k1, S_ = sp.symbols("k1", positive=True), SIG[0]
    V = phi * S_ + c**2 * k1 * S_
    ok1 = _zero((S_.inv() * V).trace() / 2
                - (phi * (1 + nu0 * k1)).subs(nu0, c**2 / phi))
    bias, shift = lim - p1, twice - lim
    ok2 = _zero(shift / bias - D / (D + 2 * N1 + 2 * N2))
    out.append(_rec("V67i", "Reference noise inflates $\\hat\\phi$ by "
                    "$1+n\\sum_jp_j^2/C_j$; the refits shift by "
                    "$D/(D+2N_1+2N_2)$ of the bias", "exact",
                    "pass" if ok1 and ok2 else "fail",
                    f"inflation {ok1}; shift {ok2}"))

    # V67j ---------------------------------------------------------------------------
    d1, d2, t = sp.symbols("d1 d2 t", real=True)
    d = sp.Matrix([d1, d2, -d1 - d2])
    S0 = sum((p[j] * SIG[j] for j in range(J)), sp.zeros(2, 2))
    r0 = cv * MU * sp.Matrix(P0) - c * MU * pv
    ell0 = -R(2, 2) * sp.log(phi) - R(1, 2) * sp.log(S0.det()) \
        - q(r0, S0.inv(), r0) / (2 * phi)
    at0 = {**dict(zip(p, P0)), c: cv, phi: fv}
    H0 = sp.hessian(ell0, [*p]).subs(at0)  # rational: no nsimplify
    W0 = S0.subs(at0).inv()
    Sd = sum((d[j] * SIG[j] for j in range(J)), sp.zeros(2, 2))
    ok1 = _zero(q(d, H0, d) - tr(W0 * Sd * W0 * Sd) / 2
                + cv**2 / fv * q(MU * d, W0, MU * d))
    dm = sp.Matrix([2, 1, 1]) - sp.Matrix([1, 2, R(6, 5)])
    s2 = t + 4 * (1 - t)
    l1 = -R(3, 2) * sp.log(s2) - (dm.T * dm)[0] * (R(1, 2) - t)**2 / (2 * s2)
    curv = sp.diff(l1, t, 2).subs(t, R(1, 2))
    ok2 = _zero(curv - R(168, 125)) and _zero(curv - (R(54, 25) - R(102, 125)))
    ok3 = all(l1.subs(t, v).is_finite for v in (0, 1))
    out.append(_rec("V67j", "At a zero residual the curvature along a contrast "
                    "is $I^{\\mathrm{cov}}-I^{\\mathrm{Mah}}$: the single-cell "
                    "log-likelihood is not concave in general", "exact",
                    "pass" if ok1 and ok2 and ok3 else "fail",
                    f"identity {ok1}; example $168/125$ {ok2}; finite at the "
                    f"vertices {ok3}"))
    return out


if __name__ == "__main__":
    import json

    print(json.dumps(run(), indent=2, default=str))
