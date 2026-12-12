# /// script
# requires-python = ">=3.10"
# dependencies = ["sympy==1.14.0"]
# ///
"""V57: claims of review-decovart-bastien-elias-marielle-anais/
complement_fig_2_and_3.md, checked for the report retour_figure_2.qmd
(formerly retour_figure_2_and_3.qmd).

Derivation routes (nothing is copied from the note):
* V57a: (c, phi) -> (a, n) with c = a n, phi = a^2 n is a bijection of
  (0, inf)^2 with inverse a = phi / c, n = c^2 / phi.
* V57b: for y ~ N(c m, phi S), the stationary point of the log-likelihood in
  (c, phi) is c = m'Wy / m'Wm, phi = Q / G (Q = r'Wr), and the profile is
  -G/2 log Q - 1/2 log|S| + const (G = 2, symbolic y, m, W).
* V57c: envelope theorem: the derivative of the profile log-likelihood in
  p_j equals (G/Q)[c mu_j'W r + 1/2 r'W Sigma_j W r] - 1/2 tr(W Sigma_j)
  (G = 3, J = 2, exact derivative of the profile at rational points).
* V57d: closure p = w / 1'w: dl/dw = (I - 1 p') dl/dp / 1'w (J = 3, exact).
* V57e: Fisher information under p = softmax(V rho) (Helmert V), computed
  from d m / d rho and d S / d rho directly, equals J'I_p J separately for
  the mean and covariance parts, J = (diag p - p p')V (G = 2, J = 3,
  mpmath 40 digits).
* V57f: a trace ratio is not invariant under a non-orthogonal change of
  coordinates (ALR Jacobian) but is under an orthogonal one; a directional
  ratio transported with the coordinates is invariant (exact counterexample).
* V57g: the generalised eigenvalues of (I_cov, I_mean + I_cov) lie in [0, 1]
  (Rayleigh quotients; 25 rational PSD pairs, J - 1 = 2).
* V57h: with nuisances (c, phi) in the scaled single-cell law, I_c,phi = 0,
  I_p,c has only a mean part and I_p,phi only a covariance part, so the
  efficient information splits exactly into a mean and a covariance Schur
  complement (G = 3, J = 2, full 4 x 4 information at rational points).
* V57i: at the flat-EEV barycentre (S = kappa I, tr Sigma_j = G kappa) the
  covariance part loses nothing to phi along the tangent space (G = 4).
* V57j: factor generator x = mu + tau u t + U L^(1/2) z + eps with independent
  unit-variance t, z and variance sigma^2 eps has covariance
  tau^2 u u' + U L U' + sigma^2 I (G = 3, d = 2, symbolic).
* V57k: scaling every Sigma_W,j by kappa divides the mean information by kappa
  and leaves the covariance information unchanged (G = 2, J = 2, symbolic).
* V57l: numbers of the note: 4f/(1+3f) at f = 0.025, 0.05, 0.10; f/(f+(1-f)n/n0)
  at f = 0.1, n = 100, 1000, 10000; t_max = sqrt(30); condition 17/3 at
  0.7 t_max; d = 1, 2, 4 is 5, 10, 20 % of G = 20.
* V57m: at the barycentre the softmax-Helmert Jacobian is V / J, so the
  trace ratio in rho equals the tangent trace ratio (J = 3, exact).
"""

from __future__ import annotations

import json
import random

import mpmath as mp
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


def _zero(m):
    return all(sp.simplify(x) == 0 for x in sp.Matrix(m))


def _rand_spd(rng, g, lo=1, hi=5):
    a = sp.Matrix(g, g, lambda i, j: sp.Rational(rng.randint(-3, 3), rng.randint(1, 3)))
    return a * a.T + sp.Rational(rng.randint(lo, hi)) * sp.eye(g)


def _fisher(dm, dv, vinv):
    """Expected information of N(m(theta), V(theta)) from derivative lists."""
    k = len(dm)
    mean = sp.Matrix(k, k, lambda a, b: (dm[a].T * vinv * dm[b])[0])
    cov = sp.Matrix(k, k, lambda a, b: sp.Rational(1, 2) * (vinv * dv[a] * vinv * dv[b]).trace())
    return mean, cov


def run():
    out = []
    rng = random.Random(20261204)

    # V57a ------------------------------------------------------------------
    a, n, c, phi = sp.symbols("a n c phi", positive=True)
    ok = sp.simplify((phi / c).subs({c: a * n, phi: a**2 * n}) - a) == 0
    ok &= sp.simplify((c**2 / phi).subs({c: a * n, phi: a**2 * n}) - n) == 0
    ok &= sp.simplify((a * n).subs({a: phi / c, n: c**2 / phi}) - c) == 0
    ok &= sp.simplify((a**2 * n).subs({a: phi / c, n: c**2 / phi}) - phi) == 0
    out.append(_rec(
        "V57a",
        r"$c_i=a_in_i$, $\phi_i=a_i^2n_i$ is a bijection of $(0,\infty)^2$: $a_i=\phi_i/c_i$, $n_i=c_i^2/\phi_i$",
        "exact", ok, "both compositions reduce to the identity",
    ))

    # V57b ------------------------------------------------------------------
    G = 2
    y = sp.Matrix(sp.symbols("y1:3"))
    m = sp.Matrix(sp.symbols("m1:3"))
    w11, w12, w22 = sp.symbols("w11 w12 w22")
    W = sp.Matrix([[w11, w12], [w12, w22]])
    logdetS = sp.Symbol("L")  # log|S|, constant in (c, phi)
    r = y - c * m
    ell = -sp.Rational(G, 2) * sp.log(phi) - logdetS / 2 - (r.T * W * r)[0] / (2 * phi)
    c_hat = (m.T * W * y)[0] / (m.T * W * m)[0]
    rh = y - c_hat * m
    Q = sp.simplify((rh.T * W * rh)[0])
    sub = {c: c_hat, phi: Q / G}
    ok = sp.simplify(sp.diff(ell, c).subs(sub)) == 0
    ok &= sp.simplify(sp.diff(ell, phi).subs(sub)) == 0
    prof = sp.simplify(ell.subs(sub) + sp.Rational(G, 2) * sp.log(Q) + logdetS / 2)
    ok &= sp.simplify(sp.expand_log(prof - (-sp.Rational(G, 2) + sp.Rational(G, 2) * sp.log(G)), force=True)) == 0
    out.append(_rec(
        "V57b",
        r"Profile of $(c,\phi)$: $\hat c=\bm m^\top\bm W\bm y/\bm m^\top\bm W\bm m$, $\hat\phi=Q/G$, $\ell^\star=-\tfrac G2\log Q-\tfrac12\log|\bm S|+$const",
        "exact", ok, r"both partial derivatives vanish at $(\hat c,\hat\phi)$; constant $-\tfrac G2+\tfrac G2\log G$ ($G=2$, symbolic $\bm y,\bm m,\bm W$)",
    ))

    # V57c ------------------------------------------------------------------
    G, J = 3, 2
    p1, p2 = sp.symbols("p1 p2", positive=True)
    ok = True
    for _ in range(3):
        sig = [_rand_spd(rng, G) for _ in range(J)]
        mu = sp.Matrix(G, J, lambda i, j: sp.Rational(rng.randint(1, 9)))
        yy = sp.Matrix(G, 1, lambda i, j: sp.Rational(rng.randint(5, 30)))
        pv = sp.Matrix([p1, p2])
        S = p1 * sig[0] + p2 * sig[1]
        Wm = S.inv()
        mm = mu * pv
        ch = (mm.T * Wm * yy)[0] / (mm.T * Wm * mm)[0]
        rr = yy - ch * mm
        QQ = (rr.T * Wm * rr)[0]
        prof = -sp.Rational(G, 2) * sp.log(QQ) - sp.log(S.det()) / 2
        pt = {p1: sp.Rational(rng.randint(1, 9), 10), p2: sp.Rational(rng.randint(1, 9), 10)}
        lhs = sp.diff(prof, p1).subs(pt)
        Wn, rn, cn, Qn = Wm.subs(pt), rr.subs(pt), ch.subs(pt), QQ.subs(pt)
        rhs = sp.Rational(G) / Qn * (cn * (mu[:, 0].T * Wn * rn)[0]
                                     + sp.Rational(1, 2) * (rn.T * Wn * sig[0] * Wn * rn)[0]) \
            - sp.Rational(1, 2) * (Wn * sig[0]).trace()
        ok &= sp.simplify(lhs - rhs) == 0
    out.append(_rec(
        "V57c",
        r"Envelope theorem: $\partial\ell^\star/\partial p_j=\tfrac GQ[\hat c\tilde{\bm\mu}_{\cdot j}^\top\bm W\hat{\bm r}+\tfrac12\hat{\bm r}^\top\bm W\bm\Sigma_{W,j}\bm W\hat{\bm r}]-\tfrac12\mathrm{tr}(\bm W\bm\Sigma_{W,j})$",
        "rational-sampling", ok, r"exact derivative of the profile against the formula at 3 rational $(\bm p,\bm y,\tilde{\bm\mu},\bm\Sigma_{W,j})$, $G=3$, $J=2$",
    ))

    # V57d ------------------------------------------------------------------
    wv = sp.Matrix(sp.symbols("w1:4", positive=True))
    s = sum(wv)
    pw = wv / s
    g = sp.Matrix(sp.symbols("g1:4"))  # dl/dp
    lhs = sp.Matrix([sum(sp.diff(pw[j], wv[k]) * g[j] for j in range(3)) for k in range(3)])
    P = pw
    rhs = (sp.eye(3) - P * sp.ones(1, 3)).T * g / s
    rhs = (sp.eye(3) - sp.ones(3, 1) * P.T) * g / s
    out.append(_rec(
        "V57d",
        r"Closure $\bm p=\bm w/\mathbf 1^\top\bm w$: $\partial\ell/\partial\bm w=(\mathbf I-\mathbf 1\bm p^\top)\,\partial\ell/\partial\bm p\,/\,\mathbf 1^\top\bm w$",
        "exact", _zero(lhs - rhs), r"chain rule with $\partial p_j/\partial w_k=(\delta_{jk}-p_j)/\mathbf 1^\top\bm w$, $J=3$",
    ))

    # V57e ------------------------------------------------------------------
    mp.mp.dps = 40
    Gd, Jd = 2, 3
    rho = sp.Matrix(sp.symbols("r1:3"))
    V = sp.Matrix([[1, 1], [-1, 1], [0, -2]])
    V = sp.Matrix.hstack(V[:, 0] / sp.sqrt(2), V[:, 1] / sp.sqrt(6))
    e = (V * rho).applyfunc(sp.exp)
    pr = e / sum(e)
    sig = [_rand_spd(rng, Gd) for _ in range(Jd)]
    mu = sp.Matrix(Gd, Jd, lambda i, j: sp.Rational(rng.randint(1, 9)))
    nn = 50
    mvec = mu * pr
    Smat = sum((pr[j] * sig[j] for j in range(Jd)), sp.zeros(Gd, Gd)) / nn
    pt = {rho[0]: sp.Rational(3, 10), rho[1]: -sp.Rational(1, 5)}
    vinv = Smat.subs(pt).inv()
    dm_r = [sp.diff(mvec, rho[k]).subs(pt) for k in range(2)]
    dv_r = [sp.diff(Smat, rho[k]).subs(pt) for k in range(2)]
    Im_r, Ic_r = _fisher(dm_r, dv_r, vinv)
    dm_p = [mu[:, j] for j in range(Jd)]
    dv_p = [sig[j] / nn for j in range(Jd)]
    Im_p, Ic_p = _fisher(dm_p, dv_p, vinv)
    pn = pr.subs(pt)
    Jac = (sp.diag(*pn) - pn * pn.T) * V
    errs = [(Im_r - Jac.T * Im_p * Jac), (Ic_r - Jac.T * Ic_p * Jac)]
    err = max(abs(mp.mpf(sp.N(x, 45))) for M_ in errs for x in M_)
    out.append(_rec(
        "V57e",
        r"Under $\bm p=\mathrm{softmax}(\mathbf V\bm\rho)$: $\mathbf I_\rho^{\mathrm{mean}}=\mathbf J^\top\mathbf I_p^{\mathrm{mean}}\mathbf J$ and $\mathbf I_\rho^{\mathrm{cov}}=\mathbf J^\top\mathbf I_p^{\mathrm{cov}}\mathbf J$, $\mathbf J=(\mathrm{diag}\,\bm p-\bm p\bm p^\top)\mathbf V$",
        "numeric", err < mp.mpf("1e-30"), f"information from the rho-derivatives against the congruence, max abs error {mp.nstr(err, 3)} (40 digits, G = 2, J = 3, n = 50)",
    ))

    # V57f ------------------------------------------------------------------
    Im = sp.Matrix([[4, 1], [1, 1]])
    Ic = sp.Matrix([[1, 0], [0, 3]])
    f = lambda A, B: (B.trace() / (A + B).trace())
    Jalr = sp.Matrix([[2, 1], [1, 3]])  # a non-orthogonal Jacobian
    th = sp.pi / 5
    Rot = sp.Matrix([[sp.cos(th), -sp.sin(th)], [sp.sin(th), sp.cos(th)]])
    f0 = f(Im, Ic)
    f1 = sp.nsimplify(f(Jalr.T * Im * Jalr, Jalr.T * Ic * Jalr))
    f2 = sp.simplify(f(Rot.T * Im * Rot, Rot.T * Ic * Rot))
    d = sp.Matrix([1, -2])
    dr = Jalr.inv() * d  # the same direction in the new coordinates
    fd0 = (d.T * Ic * d)[0] / (d.T * (Im + Ic) * d)[0]
    fd1 = sp.simplify((dr.T * Jalr.T * Ic * Jalr * dr)[0] / (dr.T * Jalr.T * (Im + Ic) * Jalr * dr)[0])
    ok = f1 != f0 and sp.simplify(f2 - f0) == 0 and sp.simplify(fd1 - fd0) == 0
    out.append(_rec(
        "V57f",
        r"$\mathrm{tr}\,\mathbf I^{\mathrm{cov}}/\mathrm{tr}\,\mathbf I$ changes under a non-orthogonal Jacobian, not under a rotation; $\bm d^\top\mathbf I^{\mathrm{cov}}\bm d/\bm d^\top\mathbf I\bm d$ with $\bm d$ transported is invariant",
        "exact", ok, rf"trace ratio ${sp.latex(f0)}$, after the Jacobian ${sp.latex(f1)}$, after a rotation ${sp.latex(f2)}$; directional ${sp.latex(fd0)}$ in both",
    ))

    # V57g ------------------------------------------------------------------
    ok = True
    gam = sp.Symbol("gamma")
    for _ in range(25):
        A = sp.Matrix(2, 2, lambda i, j: sp.Rational(rng.randint(-4, 4)))
        B = sp.Matrix(2, 2, lambda i, j: sp.Rational(rng.randint(-4, 4)))
        Imn, Icv = A * A.T + sp.eye(2) / 10, B * B.T
        roots = sp.solve(sp.det(Icv - gam * (Imn + Icv)), gam)
        ok &= all(-1e-12 <= float(sp.re(rt)) <= 1 + 1e-12 and abs(float(sp.im(rt))) < 1e-12 for rt in roots)
    out.append(_rec(
        "V57g",
        r"Generalised eigenvalues $\mathbf I_T^{\mathrm{cov}}\bm v=\gamma\mathbf I_T\bm v$ lie in $[0,1]$",
        "rational-sampling", ok, r"$\gamma=\bm v^\top\mathbf I^{\mathrm{cov}}\bm v/\bm v^\top(\mathbf I^{\mathrm{mean}}+\mathbf I^{\mathrm{cov}})\bm v$; 25 rational pairs, $J-1=2$",
    ))

    # V57h ------------------------------------------------------------------
    G, J = 3, 2
    ok = True
    for _ in range(3):
        sig = [_rand_spd(rng, G) for _ in range(J)]
        mu = sp.Matrix(G, J, lambda i, j: sp.Rational(rng.randint(1, 9)))
        pv = sp.Matrix([sp.Rational(rng.randint(1, 9), 10) for _ in range(J)])
        cv, ph = sp.Rational(rng.randint(5, 20)), sp.Rational(rng.randint(1, 9), 3)
        S = sum((pv[j] * sig[j] for j in range(J)), sp.zeros(G, G))
        vinv = (ph * S).inv()
        dm = [cv * mu[:, j] for j in range(J)] + [mu * pv, sp.zeros(G, 1)]
        dv = [ph * sig[j] for j in range(J)] + [sp.zeros(G, G), S]
        Imean, Icov = _fisher(dm, dv, vinv)
        Itot = Imean + Icov
        Ipp, Ipe, Iee = Itot[:J, :J], Itot[:J, J:], Itot[J:, J:]
        eff = Ipp - Ipe * Iee.inv() * Ipe.T
        ok &= Itot[J, J + 1] == 0
        ok &= _zero(Icov[:J, J]) and _zero(Imean[:J, J + 1])
        eff_mean = Imean[:J, :J] - Imean[:J, J] * Imean[:J, J].T / Imean[J, J]
        eff_cov = Icov[:J, :J] - Icov[:J, J + 1] * Icov[:J, J + 1].T / Icov[J + 1, J + 1]
        ok &= _zero(eff - eff_mean - eff_cov)
        ok &= Icov[J + 1, J + 1] == sp.Rational(G, 2) / ph**2
        ok &= _zero(Icov[:J, J + 1] - sp.Matrix([(S.inv() * sig[j]).trace() / (2 * ph) for j in range(J)]))
    out.append(_rec(
        "V57h",
        r"Scaled single-cell law: $I_{c\phi}=0$, $\mathbf I_{pc}$ is pure mean, $\mathbf I_{p\phi}=\mathrm{tr}(\bm S^{-1}\bm\Sigma_{W,j})/2\phi$ pure covariance, so $\mathbf I_{p\mid\eta}=[\mathbf I^{\mathrm{mean}}_{pp}-\mathbf I_{pc}I_{cc}^{-1}\mathbf I_{cp}]+[\mathbf I^{\mathrm{cov}}_{pp}-\mathbf I_{p\phi}I_{\phi\phi}^{-1}\mathbf I_{\phi p}]$",
        "rational-sampling", ok, r"full $4\times4$ information of $(p_1,p_2,c,\phi)$ at 3 rational points, $G=3$, $J=2$; $I_{\phi\phi}=G/2\phi^2$",
    ))

    # V57i ------------------------------------------------------------------
    Gv = 4
    h = Gv // 2
    eye, zero = sp.eye(h), sp.zeros(h, h)
    H1 = sp.BlockMatrix([[eye, zero], [zero, -eye]]).as_explicit() / sp.sqrt(Gv)
    H2 = sp.BlockMatrix([[zero, eye], [eye, zero]]).as_explicit() / sp.sqrt(Gv)
    kap, t = sp.symbols("kappa t", positive=True)
    A3 = sp.Matrix([[1, 1], [-1, 1], [0, -2]])
    A3 = sp.Matrix.hstack(A3[:, 0] / sp.sqrt(3), A3[:, 1] / 3)  # rows sum to zero over j
    sig = [kap * (sp.eye(Gv) + t * (A3[j, 0] * H1 + A3[j, 1] * H2)) for j in range(3)]
    S0 = sum(sig, sp.zeros(Gv, Gv)) / 3
    trs = [sp.simplify((S0.inv() * sg).trace()) for sg in sig]
    ok = _zero(S0 - kap * sp.eye(Gv)) and all(sp.simplify(x - Gv) == 0 for x in trs)
    out.append(_rec(
        "V57i",
        r"Flat EEV at $\bm p_0$: $\mathrm{tr}(\bm S^{-1}\bm\Sigma_{W,j})=G$ for every $j$, so $\bm d^\top\mathbf I_{p\phi}=0$ on $\mathbf 1^\top\bm d=0$: estimating $\phi$ costs no covariance information",
        "exact", ok, r"$\bm S_W(\bm p_0)=\kappa\mathbf I$ and traceless modes ($G=4$, symbolic $\kappa,t$)",
    ))

    # V57j ------------------------------------------------------------------
    tau, sg2 = sp.symbols("tau sigma2", positive=True)
    u = sp.Matrix(sp.symbols("u1:4"))
    U = sp.Matrix(3, 2, sp.symbols("U1:7"))
    l1, l2 = sp.symbols("l1 l2", positive=True)
    Lh = sp.diag(sp.sqrt(l1), sp.sqrt(l2))
    Amat = sp.Matrix.hstack(tau * u, U * Lh, sp.sqrt(sg2) * sp.eye(3))  # x - mu = A (t, z, eps/sigma)
    cov = Amat * Amat.T
    target = tau**2 * u * u.T + U * sp.diag(l1, l2) * U.T + sg2 * sp.eye(3)
    out.append(_rec(
        "V57j",
        r"Factor generator: $\mathrm{Cov}(\tau\bm u_jt_c+\mathbf U_j\bm\Lambda^{1/2}\bm z_c+\bm\varepsilon_c)=\tau^2\bm u_j\bm u_j^\top+\mathbf U_j\bm\Lambda\mathbf U_j^\top+\sigma^2\mathbf I$",
        "exact", _zero(cov - target), r"independent unit-variance $t_c,\bm z_c$; $G=3$, $d_{\mathrm{lat}}=2$",
    ))

    # V57k ------------------------------------------------------------------
    G, J = 2, 2
    s1 = sp.Matrix(2, 2, sp.symbols("a11 a12 a12 a22"))
    s2 = sp.Matrix(2, 2, sp.symbols("b11 b12 b12 b22"))
    mu = sp.Matrix(2, 2, sp.symbols("m11 m12 m21 m22"))
    q1, q2 = sp.Rational(1, 3), sp.Rational(2, 3)
    k = sp.Symbol("k", positive=True)

    def parts(scale):
        S = scale * (q1 * s1 + q2 * s2)
        vinv = S.inv()
        return _fisher([mu[:, 0], mu[:, 1]], [scale * s1, scale * s2], vinv)

    Im1, Ic1 = parts(1)
    Imk, Ick = parts(k)
    ok = _zero(Imk - Im1 / k) and _zero(Ick - Ic1)
    out.append(_rec(
        "V57k",
        r"$\bm\Sigma_{W,j}\to\kappa\bm\Sigma_{W,j}$: $\mathbf I^{\mathrm{mean}}\to\mathbf I^{\mathrm{mean}}/\kappa$, $\mathbf I^{\mathrm{cov}}$ unchanged, so $f_{\mathrm{cov}}$ rises by destroying mean information",
        "exact", ok, r"symbolic $2\times2$ covariances and means, $\bm p=(1/3,2/3)$",
    ))

    # V57l ------------------------------------------------------------------
    fpop = [sp.N(4 * f_ / (1 + 3 * f_), 3) for f_ in (sp.Rational(1, 40), sp.Rational(1, 20), sp.Rational(1, 10))]
    fsc = [sp.N(sp.Rational(1, 10) / (sp.Rational(1, 10) + sp.Rational(9, 10) * sp.Rational(nv, 1000)), 3) for nv in (100, 1000, 10000)]
    tmax = sp.sqrt(sp.Rational(3 * 20, 2))
    cond = (1 + sp.Rational(7, 10)) / (1 - sp.Rational(7, 10))
    shares = [sp.Rational(dl, 20) for dl in (1, 2, 4)]
    ok = [round(float(x), 3) for x in fpop] == [0.093, 0.174, 0.308]
    ok &= [round(float(x), 3) for x in fsc] == [0.526, 0.100, 0.011]
    ok &= tmax == sp.sqrt(30) and abs(float(tmax) - 5.48) < 0.005 and cond == sp.Rational(17, 3)
    ok &= shares == [sp.Rational(1, 20), sp.Rational(1, 10), sp.Rational(1, 5)]
    out.append(_rec(
        "V57l",
        r"Numbers of the note: $f_{\mathrm{pop}}=0.093,0.174,0.308$; $f_{\mathrm{sc}}(n)=0.526,0.100,0.011$; $t_{\max}=\sqrt{30}\approx5.48$; condition $17/3\approx5.67$; $d_{\mathrm{lat}}=1,2,4$ is $5,10,20\%$ of $G=20$",
        "exact", ok, rf"$4f/(1+3f)$: {fpop}; $f/(f+(1-f)n/n_0)$: {fsc}",
    ))

    # V57m ------------------------------------------------------------------
    p0 = sp.Matrix([sp.Rational(1, 3)] * 3)
    J0 = (sp.diag(*p0) - p0 * p0.T) * V
    Im3 = sp.Matrix(3, 3, lambda i, j: sp.Rational(rng.randint(1, 5)) * (i == j) + sp.Rational(1, 2))
    Ic3 = sp.Matrix(3, 3, lambda i, j: sp.Rational(rng.randint(1, 5)) * (i == j))
    ft = lambda A, B: sp.simplify((B.trace()) / (A + B).trace())
    ok = _zero(J0 - V / 3)
    ok &= sp.simplify(ft(J0.T * Im3 * J0, J0.T * Ic3 * J0) - ft(V.T * Im3 * V, V.T * Ic3 * V)) == 0
    out.append(_rec(
        "V57m",
        r"At the barycentre the ILR Jacobian is $\mathbf V/J$, a scaled isometry: the trace ratio in $\bm\rho$ equals the tangent trace ratio there, and only there in general",
        "exact", ok, r"$(\mathrm{diag}\,\bm p_0-\bm p_0\bm p_0^\top)\mathbf V=\mathbf V/3$ since $\mathbf 1^\top\mathbf V=\mathbf 0$; trace ratios equal for a rational pair, $J=3$",
    ))
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
