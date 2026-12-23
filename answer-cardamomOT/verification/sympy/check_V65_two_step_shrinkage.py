# /// script
# requires-python = ">=3.10"
# dependencies = ["sympy==1.14.0", "mpmath"]
# ///
"""V65: two-step inference, shrinkage and the profile likelihood
(article/decovart.tex, Discussion; article/decovart-appendix.tex,
Appendices A and F).

V65a: Murphy and Topel (1985, JBES 3(4), reprint pp. 92-94), eqs. 15 and 24,
on a scalar toy: first step w = theta + e (ML: theta_hat = mean w), second
step y = gamma theta + u regressed on theta_hat, Cov(e, u) = omega in the
same sample. Their covariance equals the delta-method variance.
V65b: the correction of eq. 24, (gamma^2 s^2 - 2 gamma omega)/theta^2, is
negative when omega > gamma s^2 / 2 (same sample); with omega = 0
(independent samples, Theorem 1) it is non-negative.
V65c: Section 5.1, eq. 34 with R4 = 0 (both steps by ML, different samples),
rescaled to sample sizes n1 != n2, equals the delta-method variance. On a
deconvolution toy (two types, one gene, known scale, reference means from
C1 and C2 cells, bulk of n cells), the reference term is
(p^2/C1 + (1-p)^2/C2) sigma^2/d^2 against sigma^2/(n d^2) for the bulk.
V65d: the expected score of the methods note (p. 3),
E[s_r] = m_r' W b + 1/2 tr[W C_r W (C0 + b b' - C)], is minus the derivative
of Q = 1/2 [log|C| + tr(W C0) + b' W b], b = m0 - m.
V65e: phi* = tr(S^-1 C0)/G minimises Q over phi when b = 0, and
C_r_perp = C_r - tr(W C_r)/G C is orthogonal to C in the Fisher metric; the
projected information equals the Schur complement for log phi.
V65f: the three-versus-three example of the methods note (p. 5): widths and
exact coverages of the nominal 95% interval that ignores a shared reference
error.
V65g: Schaefer and Strimmer (2005), Tables 1-2 and pp. 12-13: target A on the
correlation scale equals target D, Delta^(1/2){(1-l)R + l I}Delta^(1/2)
= (1-l)S + l diag(S); its eigenvalues are >= l min(diag S); R, hence lambda*
of eq. 10, is invariant to any positive per-gene rescaling; lambda* of
target A is not invariant to a common rescaling, that of target B is.
V65h: envelope theorem on the DeCovarT profile (G = 2 genes, J = 2 types,
exact rational instance): d l_p/dp equals the partial score at (c_hat,
phi_hat), and d2 l_p/dp2 equals the Schur complement
H_pp - H_peta H_etaeta^-1 H_etap of the observed Hessian.
V65i: for positive semi-definite A_j and p_j > 0, the range of sum p_j A_j is
the sum of the ranges: rank(sum p_j A_j) = rank[A_1 | ... | A_J]; the sum of
three singular covariances can be invertible.
V65j: Poisson capture: Y | X ~ Poisson(a X) gives
Var Y = a E[X] + a^2 Var[X] (Gamma X, from the moment generating function):
the technical part scales with a, the biological part with a^2.
V65k: bias of the composition against the shrinkage intensity lambda
(methods note, p. 4, Example 1: two genes, correlation 0.8 in type 1 and 0 in
type 2, true scales 1). Expected negative log-likelihood profiled over c and
phi, minimised over p by golden section (mpmath, 25 digits). The bias is 0 at
lambda = 0 (correct covariance) and at lambda = 1 (target D: the working
covariance at the truth is the diagonal of the true one, and the score of a
pure off-diagonal error vanishes), positive in between, with one interior
maximum whose location depends on the mean signatures.
V65l: information along a contrast (Appendix C): for any basis B of the
tangent space {t : 1't = 0}, B (B' I B)^-1 B' does not depend on the choice of
B (B -> B A, A invertible), so the Cramer-Rao variance d' B (B' I B)^-1 B' d of
d'p_hat is basis-free; trace ratios of B' I B are not, unless A is orthogonal
up to scale.
"""

from __future__ import annotations

import mpmath as mp
import sympy as sp


def _rec(id_, claim, kind, status, detail, tex_line, detail_full=None):
    """detail: short text for the ledger table, with $...$ LaTeX;
    detail_full: the full engine output, kept in ledger.json."""
    return {
        "id": id_,
        "claim": claim,
        "kind": kind,
        "status": status,
        "detail": detail,
        "detail_full": detail if detail_full is None else detail_full,
        "tex_line": tex_line,
    }


def _zero(expr) -> bool:
    if isinstance(expr, sp.MatrixBase):
        return all(_zero(e) for e in expr)
    e = sp.simplify(expr)
    if e == 0:
        return True
    return sp.cancel(sp.together(sp.expand(expr))) == 0


def _Phi(x):
    return (1 + mp.erf(x / mp.sqrt(2))) / 2


# V65k helpers ----------------------------------------------------------------
def _qp(p, lam, M, S1, S2, t):
    G = M.rows
    D1 = mp.diag([S1[i, i] for i in range(G)])
    D2 = mp.diag([S2[i, i] for i in range(G)])
    S1l = (1 - lam) * S1 + lam * D1
    S2l = (1 - lam) * S2 + lam * D2
    C0 = t * S1 + (1 - t) * S2
    m0 = M * mp.matrix([t, 1 - t])
    S = p * S1l + (1 - p) * S2l
    W = S**-1
    mv = M * mp.matrix([p, 1 - p])
    c = (mv.T * W * m0)[0] / (mv.T * W * mv)[0]
    b = m0 - c * mv
    tr = sum((W * C0)[i, i] for i in range(G))
    phi = (tr + (b.T * W * b)[0]) / G
    return (G * mp.log(phi) + mp.log(mp.det(S)) + G) / 2


def _golden(f, lo, hi, tol):
    gr = (mp.sqrt(5) - 1) / 2
    a, b = lo, hi
    c, d = b - gr * (b - a), a + gr * (b - a)
    fc, fd = f(c), f(d)
    while b - a > tol:
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - gr * (b - a)
            fc = f(c)
        else:
            a, c, fc = c, d, fd
            d = a + gr * (b - a)
            fd = f(d)
    return (a + b) / 2


def run() -> list[dict]:
    out: list[dict] = []

    # V65a, V65b -----------------------------------------------------------
    th, ga, s, sg = sp.symbols("theta gamma s sigma", positive=True)
    om = sp.Symbol("omega", real=True)
    # delta method on gamma_hat = ybar / wbar; Cov((ybar, wbar)) = Sigma / n
    grad = sp.Matrix([1 / th, -ga * th / th**2])
    cov_yw = sp.Matrix([[sg**2, om], [om, s**2]])
    delta = sp.simplify((grad.T * cov_yw * grad)[0])
    q0, q1 = th**2, th * ga  # E z'z ; E z'F*, F* = gamma df/dtheta
    r1 = 1 / s**2  # Fisher information of theta per observation
    q2 = th * om / s**2  # E[z u l'(theta)], l' = e / s^2
    mt24 = sg**2 / q0 + (q1 * q1 / r1 - 2 * q1 * q2 / r1) / q0**2
    mt15 = sg**2 / q0 + q1 * s**2 * q1 / q0**2  # Theorem 1, V(theta) = s^2
    ok_a = _zero(mt24 - delta) and _zero(mt15 - delta.subs(om, 0))
    out.append(_rec(
        "V65a",
        "Murphy-Topel eqs. 15 and 24 equal the delta-method variance of a "
        "two-step estimator (scalar toy, same-sample covariance $\\omega$)",
        "exact", "pass" if ok_a else "fail",
        "$\\mathrm{Var}=\\{\\sigma^2-2\\gamma\\omega+\\gamma^2s^2\\}/\\theta^2$ "
        "from both routes; eq. 15 is the case $\\omega=0$",
        "",
        detail_full=f"delta={delta}; eq24={sp.simplify(mt24)}; ok={ok_a}",
    ))
    corr = sp.simplify(mt24 - sg**2 / q0)
    vals = {ga: 1, s: 1, sg: 1, th: 1, om: sp.Rational(9, 10)}
    neg = corr.subs(vals)
    valid = (sp.Matrix([[1, sp.Rational(9, 10)], [sp.Rational(9, 10), 1]])
             .is_positive_definite)
    thresh = sp.solve(sp.Eq(corr, 0), om)
    nonneg0 = sp.simplify(corr.subs(om, 0)) == ga**2 * s**2 / th**2
    ok_b = neg < 0 and valid and thresh == [ga * s**2 / 2] and nonneg0
    out.append(_rec(
        "V65b",
        "The same-sample correction of eq. 24 can be negative; with "
        "independent samples it is non-negative",
        "exact", "pass" if ok_b else "fail",
        f"correction $={sp.latex(corr)}$, zero at "
        f"$\\omega=\\gamma s^2/2$; value ${sp.latex(neg)}$ at "
        "$\\gamma=s=\\sigma=\\theta=1$, $\\omega=0.9$ (valid covariance); "
        "$\\gamma^2s^2/\\theta^2$ at $\\omega=0$",
        "",
    ))

    # V65c -----------------------------------------------------------------
    t1, t2, n1, n2 = sp.symbols("theta1 theta2 n1 n2", positive=True)
    R1, R2, R3 = 1 / s**2, t1**2 / sg**2, t1 * t2 / sg**2
    mt34 = 1 / (n2 * R2) + (n2 * R3) ** 2 / (n1 * R1) / (n2 * R2) ** 2
    grad2 = sp.Matrix([1 / t1, -t2 / t1])  # theta2_hat = ybar / theta1_hat
    delta2 = (grad2.T * sp.diag(sg**2 / n2, s**2 / n1) * grad2)[0]
    ok_c1 = _zero(mt34 - delta2)
    pp, d, C1, C2, n = sp.symbols("p d C1 C2 n", positive=True)
    # deconvolution toy: y ~ N(n(mu2 + p d), n sigma^2), mu_j from C_j cells
    bulk = 1 / (n * d**2 / sg**2)
    R3d = sp.Matrix([n * pp * d / sg**2, n * (1 - pp) * d / sg**2])
    V1 = sp.diag(sg**2 / C1, sg**2 / C2)
    ref = (R3d.T * V1 * R3d)[0] * bulk**2
    # direct delta method on p_hat = (y/n - mu2_hat)/(mu1_hat - mu2_hat)
    y_, m1, m2 = sp.symbols("y m1 m2", real=True)
    phat = (y_ / n - m2) / (m1 - m2)
    mu1, mu2 = sp.symbols("mu1 mu2", real=True)
    at = {y_: n * (mu2 + pp * (mu1 - mu2)), m1: mu1, m2: mu2}
    g = sp.Matrix([sp.diff(phat, v) for v in (y_, m1, m2)]).subs(at)
    dvar = (g.T * sp.diag(n * sg**2, sg**2 / C1, sg**2 / C2) * g)[0]
    dvar = dvar.subs(mu1, mu2 + d)
    target = sg**2 / (n * d**2) + (pp**2 / C1 + (1 - pp) ** 2 / C2) * sg**2 / d**2
    ok_c2 = _zero(bulk + ref - target) and _zero(dvar - target)
    out.append(_rec(
        "V65c",
        "Two-step ML with different samples (eq. 34, $R_4=0$), rescaled to "
        "$n_1\\neq n_2$, equals the delta method; deconvolution toy splits "
        "into a bulk and a reference term",
        "exact", "pass" if (ok_c1 and ok_c2) else "fail",
        "$\\mathrm{Var}(\\hat p)=\\frac{\\sigma^2}{nd^2}+\\Bigl(\\frac{p^2}{C_1}"
        "+\\frac{(1-p)^2}{C_2}\\Bigr)\\frac{\\sigma^2}{d^2}$; the reference term "
        "dominates once $n(p^2/C_1+(1-p)^2/C_2)>1$",
        "",
        detail_full=f"eq34 vs delta {ok_c1}; deconvolution toy {ok_c2}",
    ))

    # V65d -----------------------------------------------------------------
    r = sp.Symbol("r", real=True)
    a = sp.symbols("a1:4", real=True)
    bb = sp.symbols("b1:4", real=True)
    c0 = sp.symbols("c1:4", real=True)
    A = sp.Matrix([[a[0], a[1]], [a[1], a[2]]])
    B = sp.Matrix([[bb[0], bb[1]], [bb[1], bb[2]]])
    C0m = sp.Matrix([[c0[0], c0[1]], [c0[1], c0[2]]])
    u0 = sp.Matrix(sp.symbols("u1:3", real=True))
    u1 = sp.Matrix(sp.symbols("v1:3", real=True))
    m0v = sp.Matrix(sp.symbols("w1:3", real=True))
    Cr = A + r * B
    mr = u0 + r * u1
    Wr = Cr.inv()
    bvec = m0v - mr
    Q = (sp.log(Cr.det()) + (Wr * C0m).trace() + (bvec.T * Wr * bvec)[0]) / 2
    lhs = (-sp.diff(Q, r)).subs(r, 0)
    W0 = A.inv()
    b0 = m0v - u0
    rhs = (u1.T * W0 * b0)[0] + (W0 * B * W0 * (C0m + b0 * b0.T - A)).trace() / 2
    ok_d = _zero(lhs - rhs)
    out.append(_rec(
        "V65d",
        "Expected score of the working Gaussian likelihood: "
        "$E[s_r]=m_r^{\\top}Wb+\\tfrac12\\mathrm{tr}[WC_rW(C_0+bb^{\\top}-C)]$",
        "exact", "pass" if ok_d else "fail",
        "minus $\\partial_r Q$, $Q=\\tfrac12[\\log|C|+\\mathrm{tr}(WC_0)"
        "+b^{\\top}Wb]$, on symbolic $2\\times2$ matrices",
        "",
    ))

    # V65e -----------------------------------------------------------------
    phi, T, Gs = sp.symbols("phi T G", positive=True)
    Qphi = (Gs * sp.log(phi) + T / phi) / 2
    sol = sp.solve(sp.diff(Qphi, phi), phi)
    ok_e1 = sol == [T / Gs] and sp.diff(Qphi, phi, 2).subs(phi, T / Gs).is_positive
    Wm = A.inv()
    t_r = (Wm * B).trace()
    Bperp = B - t_r / 2 * A  # G = 2
    orth = _zero((Wm * Bperp * Wm * A).trace())
    B2 = sp.Matrix([[bb[1], bb[0]], [bb[0], bb[2]]])
    t_s = (Wm * B2).trace()
    B2perp = B2 - t_s / 2 * A
    proj = (Wm * Bperp * Wm * B2perp).trace() / 2
    schur = (Wm * B * Wm * B2).trace() / 2 - (t_r / 2) * (t_s / 2) / sp.Rational(1)
    # log-phi block: I_rphi = tr(W C_r)/2, I_phiphi = G/2 = 1
    ok_e2 = _zero(proj - schur)
    out.append(_rec(
        "V65e",
        "$\\phi^*=\\mathrm{tr}(S^{-1}C_0)/G$; $C_r^{\\perp}=C_r-\\mathrm{tr}(WC_r)C/G$ "
        "is Fisher-orthogonal to $C$ and gives the Schur complement for "
        "$\\log\\phi$",
        "exact", "pass" if (ok_e1 and orth and ok_e2) else "fail",
        f"minimiser {ok_e1}; $\\mathrm{{tr}}(WC_r^{{\\perp}}WC)=0$: {orth}; "
        f"projected information equals Schur complement: {ok_e2}",
        "",
    ))

    # V65f -----------------------------------------------------------------
    mp.mp.dps = 30
    z = mp.sqrt(2) * mp.erfinv(mp.mpf("0.95"))
    base = 2 * (mp.mpf("0.18") ** 2 + mp.mpf("0.12") ** 2) / 3
    stated = {1: (0.692, 95.0), 0.5: (0.796, 91.2), 0: (1.046, 80.6),
              -1: (1.714, 57.1)}
    got, ok_f = {}, True
    for aa, (w_s, c_s) in stated.items():
        var = base + (mp.mpf(aa) - 1) ** 2 * mp.mpf("0.2") ** 2
        width = 2 * z * mp.sqrt(var)
        cover = 100 * (2 * _Phi(z * mp.sqrt(base / var)) - 1)
        got[aa] = (round(float(width), 3), round(float(cover), 1))
        ok_f &= got[aa] == (w_s, c_s)
    nominal = round(float(2 * z * mp.sqrt(base)), 3)
    out.append(_rec(
        "V65f",
        "Three-versus-three example: a shared reference error of SD 0.20 "
        "with case loading $a$ lowers the coverage of the nominal 95\\% "
        "interval",
        "numeric", "pass" if (ok_f and nominal == 0.692) else "fail",
        "widths 0.692, 0.796, 1.046, 1.714 and coverages 95.0, 91.2, 80.6, "
        "57.1\\% for $a=1,0.5,0,-1$ (30 digits)",
        "",
        detail_full=f"computed {got}; nominal width {nominal}",
    ))

    # V65g -----------------------------------------------------------------
    lam = sp.Symbol("lambda", positive=True)
    s11, s22, s33 = sp.symbols("s11 s22 s33", positive=True)
    s12, s13, s23 = sp.symbols("s12 s13 s23", real=True)
    S = sp.Matrix([[s11, s12, s13], [s12, s22, s23], [s13, s23, s33]])
    Dh = sp.diag(sp.sqrt(s11), sp.sqrt(s22), sp.sqrt(s33))
    R = Dh.inv() * S * Dh.inv()
    lhs_g = Dh * ((1 - lam) * R + lam * sp.eye(3)) * Dh
    rhs_g = (1 - lam) * S + lam * sp.diag(s11, s22, s33)
    ok_g1 = _zero(lhs_g - rhs_g)
    k1, k2, k3 = sp.symbols("k1 k2 k3", positive=True)
    K = sp.diag(k1, k2, k3)
    SK = K * S * K
    DK = sp.diag(*[sp.sqrt(SK[i, i]) for i in range(3)])
    ok_g2 = _zero(DK.inv() * SK * DK.inv() - R)
    # rank-1 sample covariance (two cells, three genes; vignette 03-2)
    S1n = sp.Matrix([[2, -4, -4], [-4, 8, 8], [-4, 8, 8]])
    l0 = sp.Rational(1, 10)
    Sh = (1 - l0) * S1n + l0 * sp.diag(2, 8, 8)
    eig_min = min(sp.re(sp.N(ev, 30)) for ev in sp.Matrix(Sh).eigenvals())
    ok_g3 = sp.N(eig_min) >= sp.N(l0 * 2) - 1e-12 and S1n.rank() == 1
    # target A / B shrinkage intensity under a common rescaling k of S
    k = sp.Symbol("k", positive=True)
    v12, v11, v22 = sp.symbols("v12 v11 v22", positive=True)  # Var(s_ij)
    sv = {s11: 2, s22: 3, s12: 1}
    num = 2 * v12 + v11 + v22
    lam_a = num / (2 * s12**2 + (s11 - 1) ** 2 + (s22 - 1) ** 2)
    vbar = (s11 + s22) / 2
    lam_b = num / (2 * s12**2 + (s11 - vbar) ** 2 + (s22 - vbar) ** 2)
    scale = {s11: k * s11, s22: k * s22, s12: k * s12,
             v12: k**2 * v12, v11: k**2 * v11, v22: k**2 * v22}
    ok_gb = _zero(lam_b.subs(scale, simultaneous=True) - lam_b)
    diff_a = (lam_a.subs(scale, simultaneous=True) - lam_a).subs(sv)
    ok_ga = not _zero(diff_a.subs({k: 2, v12: 1, v11: 1, v22: 1}))
    ok_g = ok_g1 and ok_g2 and ok_g3 and ok_ga and ok_gb
    out.append(_rec(
        "V65g",
        "Target A on the correlation scale equals target D; positive definite "
        "for $\\lambda>0$; correlations invariant to per-gene scaling; "
        "$\\lambda^*$ of target A not invariant to a common scale, target B "
        "invariant",
        "exact", "pass" if ok_g else "fail",
        f"identity {ok_g1}; per-gene invariance {ok_g2}; rank-1 $S$ shrunk at "
        f"$\\lambda=0.1$ has smallest eigenvalue ${sp.N(eig_min, 4)}\\geq0.2$: "
        f"{ok_g3}; target A changes under $k=2$: {ok_ga}; target B invariant: "
        f"{ok_gb}",
        "",
    ))

    # V65h -----------------------------------------------------------------
    p = sp.Symbol("p", positive=True)
    c, ph_ = sp.symbols("c phi", positive=True)
    mu = sp.Matrix([[3, 1], [1, 2]])
    Sw1 = sp.Matrix([[2, 1], [1, 3]])
    Sw2 = sp.Matrix([[1, 0], [0, 2]])
    yv = sp.Matrix([5, 4])
    Sp = p * Sw1 + (1 - p) * Sw2
    m = mu * sp.Matrix([p, 1 - p])
    Wp = Sp.inv()
    ell = -(2 * sp.log(ph_) + sp.log(Sp.det())
            + ((yv - c * m).T * Wp * (yv - c * m))[0] / ph_) / 2
    chat = (m.T * Wp * yv)[0] / (m.T * Wp * m)[0]
    res = yv - chat * m
    phihat = (res.T * Wp * res)[0] / 2
    prof = -(2 * sp.log(phihat) + sp.log(Sp.det())) / 2 - 1
    ok_h = True
    for p0 in (sp.Rational(1, 5), sp.Rational(1, 2), sp.Rational(7, 10)):
        at0 = {c: chat.subs(p, p0), ph_: phihat.subs(p, p0), p: p0}
        score_c = sp.diff(ell, c).subs(at0)
        score_phi = sp.diff(ell, ph_).subs(at0)
        d_prof = sp.diff(prof, p).subs(p, p0)
        d_part = sp.diff(ell, p).subs(at0)
        H = sp.hessian(ell, (p, c, ph_)).subs(at0)
        schur = H[0, 0] - (H[0, 1:] * H[1:, 1:].inv() * H[1:, 0])[0]
        d2_prof = sp.diff(prof, p, 2).subs(p, p0)
        ok_h &= (_zero(score_c) and _zero(score_phi)
                 and _zero(d_prof - d_part) and _zero(d2_prof - schur))
    out.append(_rec(
        "V65h",
        "Envelope theorem on the DeCovarT profile: $\\ell_p'=\\partial_p\\ell$ "
        "at $(\\hat c,\\hat\\phi)$, and $\\ell_p''$ is the Schur complement of "
        "the observed Hessian",
        "exact", "pass" if ok_h else "fail",
        "$G=J=2$, rational instance, $p\\in\\{1/5,1/2,7/10\\}$: closed-form "
        f"scales are stationary; score and curvature identities hold: {ok_h}",
        "",
    ))

    # V65i -----------------------------------------------------------------
    e = [sp.Matrix(v) for v in ([1, 0, 0, 0], [0, 1, 0, 0], [1, 1, 1, 0],
                                [0, 0, 1, 1], [1, 0, 1, 0])]
    A1 = e[0] * e[0].T + e[1] * e[1].T
    A2 = e[2] * e[2].T
    A3 = e[3] * e[3].T
    A4 = e[4] * e[4].T
    pw = [sp.Rational(1, 5), sp.Rational(1, 2), sp.Rational(3, 10)]
    tot = pw[0] * A1 + pw[1] * A2 + pw[2] * A3
    full = tot.rank() == sp.Matrix.hstack(A1, A2, A3).rank() == 4
    sing = all(Aj.rank() < 4 for Aj in (A1, A2, A3))
    tot2 = pw[0] * A1 + pw[1] * A4 + pw[2] * A2
    overlap = tot2.rank() == sp.Matrix.hstack(A1, A4, A2).rank() == 3
    ok_i = full and sing and overlap and tot.det() != 0
    out.append(_rec(
        "V65i",
        "Range of $\\sum_jp_jA_j$ is the sum of the ranges of positive "
        "semi-definite $A_j$; singular type covariances can sum to an "
        "invertible bulk covariance",
        "exact", "pass" if ok_i else "fail",
        "ranks 2, 1, 1 in $G=4$ give rank 4 (invertible); overlapping ranges "
        f"give rank 3 = rank of the stacked matrix: {ok_i}",
        "",
    ))

    # V65j -----------------------------------------------------------------
    a_, kk, th_ = sp.symbols("a k theta", positive=True)
    tt = sp.Symbol("t", real=True)
    mgf = (1 - th_ * a_ * (sp.exp(tt) - 1)) ** (-kk)  # E exp(a X (e^t - 1))
    m1_ = sp.diff(mgf, tt).subs(tt, 0)
    m2_ = sp.diff(mgf, tt, 2).subs(tt, 0)
    var_y = sp.simplify(m2_ - m1_**2)
    ex, vx = kk * th_, kk * th_**2
    ok_j = _zero(var_y - (a_ * ex + a_**2 * vx)) and _zero(m1_ - a_ * ex)
    out.append(_rec(
        "V65j",
        "Poisson capture of a Gamma RNA content: $\\mathrm{Var}\\,Y=aE[X]"
        "+a^2\\mathrm{Var}[X]$",
        "exact", "pass" if ok_j else "fail",
        f"from the moment generating function: ${sp.latex(var_y)}$",
        "",
    ))

    # V65k -----------------------------------------------------------------
    mp.mp.dps = 25
    S1k = mp.matrix([[1, mp.mpf("0.8")], [mp.mpf("0.8"), 1]])
    configs = {
        "M=I": (mp.eye(2), mp.eye(2)),
        "M=0.5I": (mp.matrix([[0.5, 0], [0, 0.5]]), mp.eye(2)),
        "M close": (mp.matrix([[1, 0.8], [0.8, 1]]), mp.eye(2)),
        "M asym": (mp.matrix([[1, 0.3], [0.2, 1]]), mp.eye(2)),
        "unequal var": (mp.eye(2), mp.matrix([[2, 0], [0, 0.5]])),
    }
    lo, hi, tol = mp.mpf("1e-9"), 1 - mp.mpf("1e-9"), mp.mpf("1e-12")
    ok_k, summary = True, []
    for name, (Mk, S2k) in configs.items():
        for tk in (mp.mpf("0.25"), mp.mpf("0.5")):
            bias = []
            for step in range(21):
                lk = mp.mpf(step) / 20
                ph = _golden(lambda q: _qp(q, lk, Mk, S1k, S2k, tk), lo, hi, tol)
                bias.append(ph - tk)
            ends = abs(bias[0]) < 1e-8 and abs(bias[-1]) < 1e-8
            inner = all(b > 1e-6 for b in bias[1:-1])
            peak = max(range(21), key=lambda i: bias[i])
            unimodal = all(bias[i] <= bias[i + 1] + 1e-12 for i in range(peak)) and \
                all(bias[i] >= bias[i + 1] - 1e-12 for i in range(peak, 20))
            ok_k &= ends and inner and unimodal
            summary.append(f"{name}, t={float(tk)}: peak at lambda={peak / 20:.2f}, "
                           f"bias {float(bias[peak]):.3f}")
    peaks = sorted({s_.split("lambda=")[1].split(",")[0] for s_ in summary})
    out.append(_rec(
        "V65k",
        "Bias of the fitted composition against $\\lambda$: zero at "
        "$\\lambda=0$ and $\\lambda=1$, positive in between, one interior "
        "maximum whose location depends on the means",
        "numeric", "pass" if ok_k else "fail",
        f"5 configurations $\\times$ $t\\in\\{{0.25,0.5\\}}$, $\\lambda$ step 0.05, "
        f"25 digits: peaks at $\\lambda\\in\\{{{', '.join(peaks)}\\}}$",
        "",
        detail_full="; ".join(summary),
    ))

    # V65l -----------------------------------------------------------------
    i_s = sp.symbols("i11 i12 i13 i22 i23 i33", real=True)
    Imat = sp.Matrix([[i_s[0], i_s[1], i_s[2]], [i_s[1], i_s[3], i_s[4]],
                      [i_s[2], i_s[4], i_s[5]]])
    Bh = sp.Matrix([[1, 1], [-1, 1], [0, -2]])
    A_ = sp.Matrix(2, 2, sp.symbols("a11 a12 a21 a22", real=True))
    P1 = Bh * (Bh.T * Imat * Bh).inv() * Bh.T
    Ba = Bh * A_
    P2 = Ba * (Ba.T * Imat * Ba).inv() * Ba.T
    ok_l1 = _zero(P1 - P2)
    Inum = sp.Matrix([[3, 1, 0], [1, 2, 1], [0, 1, 4]])
    Aobl = sp.Matrix([[1, 1], [0, 1]])
    ratio = lambda B_: ((B_.T * sp.diag(1, 0, 0) * B_).trace()
                        / (B_.T * Inum * B_).trace())
    Bo = Bh * sp.diag(1 / sp.sqrt(2), 1 / sp.sqrt(6))
    ok_l2 = (_zero(ratio(Bo * 3) - ratio(Bo))
             and not _zero(ratio(Bo * Aobl) - ratio(Bo)))
    out.append(_rec(
        "V65l",
        "Variance along a contrast, $d^{\\top}B(B^{\\top}IB)^{-1}B^{\\top}d$, "
        "does not depend on the tangent basis $B$; trace ratios do only "
        "under orthogonal changes up to scale",
        "exact", "pass" if (ok_l1 and ok_l2) else "fail",
        f"$B\\to BA$ leaves $B(B^{{\\top}}IB)^{{-1}}B^{{\\top}}$ unchanged: {ok_l1}; "
        f"trace ratio invariant under scaling, not under an oblique $A$: {ok_l2}",
        "",
    ))
    return out


if __name__ == "__main__":
    import json

    print(json.dumps(run(), indent=2, default=str))
