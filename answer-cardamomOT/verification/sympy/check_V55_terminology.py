# /// script
# requires-python = ">=3.10"
# dependencies = ["sympy==1.14.0"]
# ///
"""V55: statistical class of the two DeCovarT laws, random labels and random
compositions, scale invariance, the quadratic-law information blocks, the
curvature of both laws, MEAD's composition regression in a two-arm design,
the ReDeconv parametrisation, and Markov graphs versus dependency graphs
(vignettes 02-3, 01-1, 01-2, 02-2, 03-1, 04-3, 05-1).

Derivation routes (nothing is copied from the vignettes):
* V55a: one cell of a mixture (label j with probability p_j, then mean
  mu_j and covariance Sigma_j): Cov from E[XX'] - E[X]E[X]'; n such cells
  against the law of total covariance over multinomial counts, with
  Cov(m) = n(diag p - p p'); the gene-wise form of RNA-Sieve equation 7.
* V55b: the law (c mu p, phi S(p)) under p -> t p for the linear and the
  quadratic covariance; equal means and proportional within-type
  covariances with a free phi.
* V55c: Gaussian information m_a' V^-1 m_b + tr(V^-1 V_a V^-1 V_b)/2 for
  the scaled quadratic law (c mu p, phi S_B(p)), p in ambient coordinates,
  rational Sigma_j and mu; covariance derivatives at p_j = 0.
* V55d: a one-parameter slice p = (u, 1 - u); the natural parameters
  (V^-1 m, -V^-1/2) as a curve in R^5; Efron's curvature vanishes at u iff
  the velocity and acceleration of that curve are linearly dependent
  (Efron 1975, p. 1194); rank 2 for both laws, rank 1 when V is constant;
  invariance of the span under u = g(s).
* V55e: MEAD's estimating equation (eq. 9) with identity link and a binary
  covariate, solved for (b, A); its sandwich with the empirical plug-in of
  D_i; the alr softmax link and its null.
* V55f: Cov of sum_j p_j Z_j from the stacked covariance; the law of total
  covariance over a two-point random composition, computed both ways.
* V55g: the coefficient of y y' in the log-density of both laws depends on
  p (an exponential dispersion model has a log-density linear in y).
* V55h: ReDeconv moments (sum f_t mu_t, c sum f_t sigma_t^2) against the
  diagonal single-cell law (C mu p, phi sum p_t sigma_t^2): an explicit
  bijection.
* V55i: Var(m_j) from the binomial generating function; the
  Dirichlet-multinomial variance from the law of total variance with Beta
  moments obtained from Beta-function ratios.
* V55j: a tridiagonal precision for G = 5 has an inverse with no zero
  entry.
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


def _sym_matrix(name, g):
    entries = {}
    m = sp.zeros(g, g)
    for a in range(g):
        for b in range(a, g):
            s = sp.Symbol(f"{name}_{a}{b}")
            m[a, b] = s
            m[b, a] = s
    return m


def _zero(expr):
    return sp.simplify(sp.expand(expr)) == 0


def _zero_mat(m):
    return all(_zero(e) for e in m)


def _fisher(mean, cov, params):
    w = cov.inv()
    out = sp.zeros(len(params), len(params))
    ma = [mean.diff(a) for a in params]
    va = [cov.diff(a) for a in params]
    for i in range(len(params)):
        for k in range(len(params)):
            out[i, k] = (ma[i].T * w * ma[k])[0, 0] + sp.Rational(1, 2) * (
                w * va[i] * w * va[k]
            ).trace()
    return out


def run():
    out = []

    # ---------------------------------------------------------------- V55a
    G, J = 2, 3
    p = sp.Matrix(sp.symbols("p1 p2 p3", positive=True))
    n = sp.Symbol("n", positive=True)
    mus = [sp.Matrix(sp.symbols(f"mu{j}_1:{G + 1}")) for j in range(J)]
    sig = [_sym_matrix(f"S{j}", G) for j in range(J)]
    mean_cell = sum((p[j] * mus[j] for j in range(J)), sp.zeros(G, 1))
    second = sum((p[j] * (sig[j] + mus[j] * mus[j].T) for j in range(J)), sp.zeros(G, G))
    cov_cell = second - mean_cell * mean_cell.T
    within = sum((p[j] * sig[j] for j in range(J)), sp.zeros(G, G))
    between = sum(
        (p[j] * (mus[j] - mean_cell) * (mus[j] - mean_cell).T for j in range(J)),
        sp.zeros(G, G),
    )
    on_simplex = {p[2]: 1 - p[0] - p[1]}
    ok_a = _zero_mat((cov_cell - within - between).subs(on_simplex))
    mu_mat = sp.Matrix.hstack(*mus)
    cov_m = n * (sp.diag(*p) - p * p.T)
    total = n * within + mu_mat * cov_m * mu_mat.T
    ok_a &= _zero_mat((total - n * cov_cell).subs(on_simplex))
    # RNA-Sieve eq. 7, one gene: sum_k a_k (s_k + m_k^2) - (M a)^2
    rs = sum(p[j] * (sig[j][0, 0] + mus[j][0] ** 2) for j in range(J)) - mean_cell[0] ** 2
    ok_a &= _zero((rs - cov_cell[0, 0]).subs(on_simplex))
    out.append(_rec(
        "V55a",
        r"One cell with label $j$ drawn with probability $p_j$ has covariance $\sum_jp_j\boldsymbol\Sigma_j+\sum_jp_j\boldsymbol\delta_j\boldsymbol\delta_j^\top$, $\boldsymbol\delta_j=\boldsymbol\mu_{\cdot j}-\boldsymbol\mu\boldsymbol p$; $n$ such cells have $n$ times it, equal to $\mathbb E\sum_jm_j\boldsymbol\Sigma_j+\boldsymbol\mu\operatorname{Cov}(\boldsymbol m)\boldsymbol\mu^\top$ with multinomial counts; its diagonal is RNA-Sieve's $\sum_k\alpha_k(s_{gk}+m_{gk}^2)-(M\alpha)_g^2$",
        "exact", ok_a, r"$G=2$, $J=3$, symbolic means, covariances, $\boldsymbol p$ and $n$",
    ))

    # ---------------------------------------------------------------- V55b
    t, c, phi = sp.symbols("t c phi", positive=True)
    q = sp.Matrix(sp.symbols("q1:3", positive=True))
    mu2 = sp.Matrix(2, 2, sp.symbols("m11 m12 m21 m22"))
    s_list = [_sym_matrix("A", 2), _sym_matrix("B", 2)]

    def s_lin(v):
        return v[0] * s_list[0] + v[1] * s_list[1]

    def s_quad(v):
        return v[0] ** 2 * s_list[0] + v[1] ** 2 * s_list[1]

    ok_b = _zero_mat((c / t) * mu2 * (t * q) - c * mu2 * q)
    ok_b &= _zero_mat((phi / t) * s_lin(t * q) - phi * s_lin(q))
    ok_b &= _zero_mat((phi / t ** 2) * s_quad(t * q) - phi * s_quad(q))
    # equal means, Sigma_W,j = kappa_j S0, free phi: law depends on p only
    # through kappa'p, which phi absorbs
    k1, k2 = sp.symbols("kappa1 kappa2", positive=True)
    s0 = _sym_matrix("Z", 2)
    m0 = sp.Matrix(sp.symbols("z1 z2"))
    u, v = sp.symbols("u v", positive=True)
    pa, pb = sp.Matrix([u, 1 - u]), sp.Matrix([v, 1 - v])

    def law(pp, ph):
        mean = c * (pp[0] * m0 + pp[1] * m0)
        cov = ph * (pp[0] * k1 * s0 + pp[1] * k2 * s0)
        return mean, cov

    phi_b = phi * (k1 * u + k2 * (1 - u)) / (k1 * v + k2 * (1 - v))
    ma, ca = law(pa, phi)
    mb, cb = law(pb, phi_b)
    ok_b &= _zero_mat(ma - mb) and _zero_mat(ca - cb)
    out.append(_rec(
        "V55b",
        r"Without the unit sum, $(t\boldsymbol p,c/t,\phi/t)$ leaves $(c\tilde{\boldsymbol\mu}\boldsymbol p,\phi\boldsymbol S_W(\boldsymbol p))$ unchanged and $(t\boldsymbol p,c/t,\phi/t^2)$ leaves $(c\boldsymbol\mu\boldsymbol p,\phi\boldsymbol S_B(\boldsymbol p))$ unchanged; with equal means and $\boldsymbol\Sigma_{W,j}=\kappa_j\boldsymbol\Sigma_0$, any two compositions give the same law after rescaling $\phi$",
        "exact", ok_b, r"$G=J=2$, symbolic $t$, $c$, $\phi$, means and covariances",
    ))

    # ---------------------------------------------------------------- V55c
    p1, p2 = sp.symbols("p1 p2", positive=True)
    mu_r = sp.Matrix([[3, 1], [1, 2], [2, 5]])
    sB = [
        sp.Matrix([[2, sp.Rational(1, 2), 0], [sp.Rational(1, 2), 1, sp.Rational(1, 3)], [0, sp.Rational(1, 3), 3]]),
        sp.Matrix([[1, 0, sp.Rational(1, 4)], [0, 2, 0], [sp.Rational(1, 4), 0, 1]]),
    ]
    S = p1 ** 2 * sB[0] + p2 ** 2 * sB[1]
    mean = c * mu_r * sp.Matrix([p1, p2])
    cov = phi * S
    params = [p1, p2, c, phi]
    info = _fisher(mean, cov, params)
    W = S.inv()
    m_vec = mu_r * sp.Matrix([p1, p2])
    Gn = 3
    ok_c = _zero(info[2, 3])
    ok_c &= _zero(info[3, 3] - sp.Rational(Gn, 2) / phi ** 2)
    ok_c &= _zero(info[2, 2] - (m_vec.T * W * m_vec)[0, 0] / phi)
    ok_c &= _zero(info[0, 3] - p1 * (W * sB[0]).trace() / phi)
    ok_c &= _zero(info[1, 3] - p2 * (W * sB[1]).trace() / phi)
    ok_c &= _zero(info[0, 2] - c * (mu_r[:, 0].T * W * m_vec)[0, 0] / phi)
    cov_part = 2 * p1 * p2 * (W * sB[0] * W * sB[1]).trace()
    mean_part = c ** 2 / phi * (mu_r[:, 0].T * W * mu_r[:, 1])[0, 0]
    ok_c &= _zero(info[0, 1] - mean_part - cov_part)
    # boundary derivatives
    ok_c &= _zero_mat(S.diff(p1).subs(p1, 0))
    s_w = p1 * sB[0] + p2 * sB[1]
    ok_c &= _zero_mat(s_w.diff(p1).subs(p1, 0) - sB[0])
    out.append(_rec(
        "V55c",
        r"Scaled quadratic law $(c\boldsymbol\mu\boldsymbol p,\phi\boldsymbol S_B(\boldsymbol p))$: $I_{c\phi}=0$, $I_{\phi\phi}=G/(2\phi^2)$, $I_{cc}=\boldsymbol m^\top\boldsymbol W\boldsymbol m/\phi$, $I_{p_jc}=c\boldsymbol\mu_{\cdot j}^\top\boldsymbol W\boldsymbol m/\phi$, $I_{p_j\phi}=p_j\operatorname{tr}(\boldsymbol W\boldsymbol\Sigma_{B,j})/\phi$, $I_{p_jp_k}=(c^2/\phi)\boldsymbol\mu_{\cdot j}^\top\boldsymbol W\boldsymbol\mu_{\cdot k}+2p_jp_k\operatorname{tr}(\boldsymbol W\boldsymbol\Sigma_{B,j}\boldsymbol W\boldsymbol\Sigma_{B,k})$, $\boldsymbol W=\boldsymbol S_B^{-1}$; at $p_j=0$, $\partial\boldsymbol S_B/\partial p_j=\boldsymbol 0$ while $\partial\boldsymbol S_W/\partial p_j=\boldsymbol\Sigma_{W,j}$",
        "exact", ok_c, r"$G=3$, $J=2$, rational $\boldsymbol\mu$ and $\boldsymbol\Sigma_{B,j}$, symbolic $p_1,p_2,c,\phi$ (ambient coordinates)",
    ))

    # ---------------------------------------------------------------- V55d
    uu = sp.Symbol("u", positive=True)
    mu_d = sp.Matrix([[4, 1], [1, 3]])
    sa = sp.Matrix([[2, 1], [1, 3]])
    sb = sp.Matrix([[3, -1], [-1, 1]])
    pp = sp.Matrix([uu, 1 - uu])

    def nat(mean, covm):
        w = covm.inv()
        eta1 = w * mean
        eta2 = -w / 2
        return sp.Matrix([eta1[0], eta1[1], eta2[0, 0], eta2[0, 1], eta2[1, 1]])

    def rank_at(curve, point):
        d1 = curve.diff(uu).subs(uu, point)
        d2 = curve.diff(uu, 2).subs(uu, point)
        return sp.Matrix.hstack(d1, d2).rank()

    lin_curve = nat(mu_d * pp, uu * sa + (1 - uu) * sb)
    quad_curve = nat(mu_d * pp, uu ** 2 * sa + (1 - uu) ** 2 * sb)
    flat_curve = nat(mu_d * pp, sa)
    pt = sp.Rational(1, 3)
    ok_d = rank_at(lin_curve, pt) == 2 and rank_at(quad_curve, pt) == 2
    flat_dd = flat_curve.diff(uu, 2)
    ok_d &= all(_zero(e) for e in flat_dd)
    # reparametrisation u = g(s) keeps span{eta', eta''}
    s_ = sp.Symbol("s", positive=True)
    gfun = s_ ** 2 / (1 + s_ ** 2)
    rep = lin_curve.subs(uu, gfun)
    s0_ = sp.Rational(1, 2)
    d1s = rep.diff(s_).subs(s_, s0_)
    d2s = rep.diff(s_, 2).subs(s_, s0_)
    u0 = gfun.subs(s_, s0_)
    d1u = lin_curve.diff(uu).subs(uu, u0)
    d2u = lin_curve.diff(uu, 2).subs(uu, u0)
    span_u = sp.Matrix.hstack(d1u, d2u)
    ok_d &= sp.Matrix.hstack(span_u, d1s, d2s).rank() == 2
    out.append(_rec(
        "V55d",
        r"Along $\boldsymbol p=(u,1-u)$ the natural parameters $(\boldsymbol V^{-1}\boldsymbol m,-\tfrac12\boldsymbol V^{-1})$ of the linear and of the quadratic law trace a curve whose velocity and acceleration are linearly independent (Efron curvature $\ne0$); with $\boldsymbol V$ constant the acceleration vanishes (flat); the span is unchanged by a smooth reparametrisation $u=g(s)$",
        "exact", ok_d, r"$G=2$, $J=2$, rational moments, rank at $u=1/3$; reparametrisation $u=s^2/(1+s^2)$ at $s=1/2$",
    ))

    # ---------------------------------------------------------------- V55e
    x = sp.symbols("x1:4")  # arm 0
    y = sp.symbols("y1:4")  # arm 1
    data = [(xi, 0) for xi in x] + [(yi, 1) for yi in y]
    bb, aa = sp.symbols("b a")
    ee = [
        sum((pi - bb - aa * fi) for pi, fi in data),
        sum((pi - bb - aa * fi) * fi for pi, fi in data),
    ]
    sol = sp.solve(ee, [bb, aa], dict=True)[0]
    mean0, mean1 = sum(x) / 3, sum(y) / 3
    ok_e = _zero(sol[aa] - (mean1 - mean0)) and _zero(sol[bb] - mean0)
    N = 6
    L = sp.zeros(2, 2)
    D = sp.zeros(2, 2)
    for pi, fi in data:
        ft = sp.Matrix([1, fi])
        r_i = pi - sol[bb] - sol[aa] * fi
        L += ft * ft.T / N
        D += ft * ft.T * r_i ** 2 / N
    sand = (L.inv() * D * L.inv() / N)[1, 1]
    var0 = sum((xi - mean0) ** 2 for xi in x) / 3
    var1 = sum((yi - mean1) ** 2 for yi in y) / 3
    ok_e &= _zero(sand - (var0 / 3 + var1 / 3))
    welch = (var0 * 3 / 2) / 3 + (var1 * 3 / 2) / 3
    ok_e &= _zero(sand - sp.Rational(2, 3) * welch)
    # alr softmax link, K = 3: softmax(b + A) = pi1, softmax(b) = pi0
    b1, b2, a1, a2 = sp.symbols("b1 b2 a1 a2", real=True)

    def softmax(z1, z2):
        den = 1 + sp.exp(z1) + sp.exp(z2)
        return sp.Matrix([sp.exp(z1) / den, sp.exp(z2) / den, 1 / den])

    pi0 = softmax(b1, b2)
    pi1 = softmax(b1 + a1, b2 + a2)
    alr = lambda v: sp.Matrix([sp.log(v[0] / v[2]), sp.log(v[1] / v[2])])
    ok_e &= _zero_mat((alr(pi1) - alr(pi0)).applyfunc(sp.expand_log) - sp.Matrix([a1, a2]))
    out.append(_rec(
        "V55e",
        r"MEAD's estimating equation with identity link and a binary covariate gives $\hat A=\bar p_1-\bar p_0$; its sandwich with the empirical plug-in of $\boldsymbol D_i$ is $\hat\sigma_1^2/N_1+\hat\sigma_0^2/N_0$ with divisor $N_d$, $(N_d-1)/N_d$ times the Welch variance; with the softmax (alr) link, $\boldsymbol A$ is the alr difference of the arm-mean compositions, zero iff $\boldsymbol\pi_1=\boldsymbol\pi_0$",
        "exact", ok_e, r"$N_0=N_1=3$, symbolic data; $K=3$ for the link",
    ))

    # ---------------------------------------------------------------- V55f
    G2 = 2
    sj = [_sym_matrix("P", G2), _sym_matrix("Q", G2)]
    C12 = sp.Matrix(2, 2, sp.symbols("c11 c12 c21 c22"))
    big = sp.BlockMatrix([[sj[0], C12], [C12.T, sj[1]]]).as_explicit()
    w1, w2 = sp.symbols("w1 w2", positive=True)
    Amap = sp.Matrix.hstack(w1 * sp.eye(G2), w2 * sp.eye(G2))
    lhs = Amap * big * Amap.T
    rhs = w1 ** 2 * sj[0] + w2 ** 2 * sj[1] + w1 * w2 * (C12 + C12.T)
    ok_f = _zero_mat(lhs - rhs)
    # random composition: two-point law for p
    pr, ua, ub = sp.symbols("pr ua ub", positive=True)
    mu_f = sp.Matrix(2, 2, sp.symbols("n11 n12 n21 n22"))
    comps = [(pr, sp.Matrix([ua, 1 - ua])), (1 - pr, sp.Matrix([ub, 1 - ub]))]

    def s_cond(v):
        return v[0] ** 2 * sj[0] + v[1] ** 2 * sj[1]

    e_y = sum((w * mu_f * v for w, v in comps), sp.zeros(2, 1))
    e_yy = sum((w * (s_cond(v) + mu_f * v * v.T * mu_f.T) for w, v in comps), sp.zeros(2, 2))
    direct = e_yy - e_y * e_y.T
    e_p = sum((w * v for w, v in comps), sp.zeros(2, 1))
    cov_p = sum((w * v * v.T for w, v in comps), sp.zeros(2, 2)) - e_p * e_p.T
    e_s = sum((w * s_cond(v) for w, v in comps), sp.zeros(2, 2))
    ok_f &= _zero_mat(direct - (e_s + mu_f * cov_p * mu_f.T))
    out.append(_rec(
        "V55f",
        r"With cross-type covariances $\boldsymbol C_{jk}$, $\operatorname{Cov}(\sum_jp_j\boldsymbol Z_j)=\sum_jp_j^2\boldsymbol\Sigma_j+\sum_{j\ne k}p_jp_k\boldsymbol C_{jk}$; with a random composition, $\operatorname{Cov}(\boldsymbol y)=\mathbb E\,\boldsymbol S_B(\boldsymbol p)+\boldsymbol\mu\operatorname{Cov}(\boldsymbol p)\boldsymbol\mu^\top$",
        "exact", ok_f, r"$G=J=2$, symbolic blocks; two-point law of $\boldsymbol p$ for the total covariance",
    ))

    # ---------------------------------------------------------------- V55g
    ok_g = True
    for covfun in (lambda z: z * sa + (1 - z) * sb, lambda z: z ** 2 * sa + (1 - z) ** 2 * sb):
        prec = covfun(uu).inv()
        ok_g &= not _zero_mat(prec.diff(uu).subs(uu, pt))
    out.append(_rec(
        "V55g",
        r"For both laws the coefficient $-\tfrac12\boldsymbol V(\boldsymbol p)^{-1}$ of $\boldsymbol y\boldsymbol y^\top$ in the log-density varies with $\boldsymbol p$, so the canonical statistic contains $\boldsymbol y\boldsymbol y^\top$; an exponential dispersion model has a log-density linear in $\boldsymbol y$ at fixed dispersion",
        "exact", ok_g, r"$G=2$, $J=2$, rational covariances, derivative at $u=1/3$",
    ))

    # ---------------------------------------------------------------- V55h
    f1, f2, f3, cr = sp.symbols("f1 f2 f3 c_r", positive=True)
    mt = sp.symbols("mt1:4")
    s2 = sp.symbols("s1:4", positive=True)
    f = [f1, f2, f3]
    red_mean = sum(fi * mi for fi, mi in zip(f, mt))
    red_var = cr * sum(fi * si for fi, si in zip(f, s2))
    Ctot = sum(f)
    pv = [fi / Ctot for fi in f]
    phi_h = cr * Ctot
    dec_mean = Ctot * sum(pi * mi for pi, mi in zip(pv, mt))
    dec_var = phi_h * sum(pi * si for pi, si in zip(pv, s2))
    ok_h = _zero(red_mean - dec_mean) and _zero(red_var - dec_var)
    # inverse map
    C_, ph_ = sp.symbols("C phi_s", positive=True)
    q1, q2 = sp.symbols("q1 q2", positive=True)
    qv = [q1, q2, 1 - q1 - q2]
    f_back = [C_ * qi for qi in qv]
    c_back = ph_ / C_
    ok_h &= _zero(sum(f_back) - C_) and _zero(c_back * sum(f_back) - ph_)
    out.append(_rec(
        "V55h",
        r"ReDeconv's gene-wise law $\mathcal N(\sum_tf_t\tilde\mu_{gt},\,c\sum_tf_t\sigma^2_{gt})$ with free $(\boldsymbol f,c)$ is the diagonal single-cell law $\mathcal N(C(\tilde{\boldsymbol\mu}\boldsymbol p)_g,\,\phi\sum_tp_t\sigma^2_{gt})$ under the bijection $C=\sum_tf_t$, $\boldsymbol p=\boldsymbol f/C$, $\phi=cC$ (inverse $\boldsymbol f=C\boldsymbol p$, $c=\phi/C$)",
        "exact", ok_h, r"$J=3$, symbolic moments",
    ))

    # ---------------------------------------------------------------- V55i
    pj, nn, tt = sp.symbols("p_j n tt", positive=True)
    mgf = (1 - pj + pj * sp.exp(tt)) ** nn
    m1 = sp.diff(mgf, tt).subs(tt, 0)
    m2 = sp.diff(mgf, tt, 2).subs(tt, 0)
    var_m = sp.simplify(m2 - m1 ** 2)
    ok_i = _zero(var_m - nn * pj * (1 - pj))
    al, a0 = sp.symbols("alpha_j alpha_0", positive=True)
    bta = lambda a, b: sp.gamma(a) * sp.gamma(b) / sp.gamma(a + b)
    e1 = sp.gammasimp(bta(al + 1, a0 - al) / bta(al, a0 - al))
    e2 = sp.gammasimp(bta(al + 2, a0 - al) / bta(al, a0 - al))
    pibar = al / a0
    ok_i &= _zero(e1 - pibar)
    var_p = sp.simplify(e2 - e1 ** 2)
    ok_i &= _zero(var_p - pibar * (1 - pibar) / (a0 + 1))
    dm = nn * (e1 - e2) + nn ** 2 * var_p
    ok_i &= _zero(dm - nn * pibar * (1 - pibar) * (nn + a0) / (1 + a0))
    out.append(_rec(
        "V55i",
        r"Multinomial counts: $\operatorname{Var}(m_j/n)=p_j(1-p_j)/n$; Dirichlet-multinomial: $\operatorname{Var}(m_j)=n\bar p_j(1-\bar p_j)(n+\alpha_0)/(1+\alpha_0)$, $\bar p_j=\alpha_j/\alpha_0$",
        "exact", ok_i, r"binomial generating function; Beta moments as Beta-function ratios",
    ))

    # ---------------------------------------------------------------- V55j
    Gj = 5
    om = sp.zeros(Gj, Gj)
    for a in range(Gj):
        om[a, a] = 2
        if a + 1 < Gj:
            om[a, a + 1] = om[a + 1, a] = sp.Rational(-1, 2)
    sig_j = om.inv()
    ok_j = all(e != 0 for e in sig_j)
    nz_om = sum(1 for e in om if e != 0)
    out.append(_rec(
        "V55j",
        r"A tridiagonal precision $\boldsymbol\Omega$ (a chain Markov graph) for $G=5$ has an inverse $\boldsymbol\Sigma$ with all 25 entries non-zero: a sparse Markov graph is not a sparse dependency graph",
        "exact", ok_j, rf"$\Omega_{{gg}}=2$, $\Omega_{{g,g+1}}=-1/2$; {nz_om} non-zero entries in $\boldsymbol\Omega$",
    ))
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
