# /// script
# requires-python = ">=3.10"
# dependencies = ["sympy==1.14.0"]
# ///
"""V60: claims behind the reorganised Fig. 4 (article/scripts/fig04_suppinger.*),
its supplementary correlation figure, the reference-misspecification metrics
(DeCovarT_reproducibility/scripts/04_07_stats_reference_misspecification.R),
the gene-information appendix (docs/02-feature-selection.qmd) and the
"why lambda I restores positive definiteness" subsection of
vignettes/03-2-covariance-network-estimation.qmd.

Derivation routes (nothing is copied from a note):
* V60a: Pearson r and Kendall tau of two mean profiles across genes are
  unchanged by a positive scale per type (r recomputed from centred sums;
  tau from the sign of each pair product, G = 4, symbolic).
* V60b: shared gene abundance mu_jg = theta_g nu_jg, nu independent of theta,
  E nu = 1, Var nu = v: the correlation across genes of two type profiles is
  Var theta / (E theta^2 (1 + v) - (E theta)^2) > 0 (moments factorised).
* V60c: residual profiles centred per gene, r = (I - 1 w') x with x of
  covariance sigma^2 I across types: equal weights give the correlation
  -1/(J - 1) between two types (J = 3..6, exact matrices).
* V60d: shrinkage (1 - lambda) R + lambda I scales every off-diagonal entry by
  (1 - lambda), so the ratio of a size-induced to a biological off-diagonal
  part does not depend on lambda (G = 3, symbolic).
* V60e: capture X = s Y (V49h): two genes independent in Y get the correlation
  Var(s) mu_g mu_h / sqrt((E s^2 sigma_g^2 + Var(s) mu_g^2)(E s^2 sigma_h^2
  + Var(s) mu_h^2)) from the covariance of V49h.
* V60f: equicorrelation R = (1 - c) I + c 1 1': eigenvalues 1 + (G - 1) c and
  1 - c; after shrinkage the condition number is
  ((1 - lambda)(1 + (G - 1) c) + lambda) / ((1 - lambda)(1 - c) + lambda),
  with derivative in lambda of the sign of B - A < 0 (G = 4 eigenvalues
  from the characteristic polynomial; derivative symbolic).
* V60g: two cells in three genes, (3, 1, 4) and (1, 5, 8): the centred
  cross-product S = X_c' X_c has rank 1 (rank(S) <= N - 1) and eigenvalues
  18, 0, 0; S + eps I has the eigenvalues of S plus eps (characteristic
  polynomial shifted), hence rank 3 for eps > 0; E[(x + e)(x + e)'] = x x'
  + eps I for independent e of covariance eps I; and (1 - lambda) S +
  lambda I = (1 - lambda)(S + eps I) with eps = lambda / (1 - lambda).
* V60h: the eigenvectors of (1 - lambda) R + lambda I do not depend on lambda.
* V60i: a missing class of true mass a among C evaluated classes, estimate on
  the simplex of the other C - 1: RMSE^2 = a^2/(C - 1) + |d|^2 / C exactly,
  d = the error of the retained classes minus its mean a/(C - 1); so the
  lower bound is a / sqrt(C - 1) and the avoidable part sqrt(RMSE^2 - LB^2)
  = |d| / sqrt(C).
* V60j: mutual information I(X; C) under a uniform P(C) equals the
  generalised Jensen-Shannon divergence of the class-conditional laws
  (3 classes x 3 outcomes, symbolic probabilities).
* V60k: spillover coefficients A_kj = (q_j^(-k) - q_j) / q_k of a type k
  removed from the reference sum to 1 over the retained types j; the
  proportional closure A^0_kj = q_j / (1 - q_k) also sums to 1, so the excess
  E_kj = A_kj - A^0_kj sums to 0 (J = 4, symbolic).
"""
import itertools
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


def _pearson(x, y):
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    return sxy, sxx, syy


def run():
    out = []
    G = 4

    # V60a: scale invariance of Pearson r and Kendall tau of mean profiles
    a, b = sp.symbols("a b", positive=True)
    m1 = sp.symbols("m1_1:5", positive=True)
    m2 = sp.symbols("m2_1:5", positive=True)
    sxy, sxx, syy = _pearson(list(m1), list(m2))
    txy, txx, tyy = _pearson([a * v for v in m1], [b * v for v in m2])
    # r^2 and the sign of r: compare r^2 and the covariance up to a positive factor
    r2_ok = sp.simplify(txy**2 / (txx * tyy) - sxy**2 / (sxx * syy)) == 0
    sign_ok = sp.simplify(txy - a * b * sxy) == 0
    tau_ok = all(
        sp.factor((a * m1[g] - a * m1[h]) * (b * m2[g] - b * m2[h]))
        == sp.factor(a * b * (m1[g] - m1[h]) * (m2[g] - m2[h]))
        for g, h in itertools.combinations(range(G), 2)
    )
    out.append(_rec(
        "V60a",
        r"$\mathrm{cor}(a\boldsymbol\mu_1,b\boldsymbol\mu_2)=\mathrm{cor}(\boldsymbol\mu_1,\boldsymbol\mu_2)$ and Kendall $\tau$ unchanged for $a,b>0$: a size factor per type cannot create the correlation of mean profiles",
        "exact", r2_ok and sign_ok and tau_ok,
        r"$G=4$ symbolic profiles; $r^2$ equal, covariance scaled by $ab>0$; each pair product scaled by $ab$",
    ))

    # V60b: shared gene abundance gives a positive correlation across genes
    m, m2_, v = sp.symbols("m m2 v", positive=True)  # E theta, E theta^2, Var nu
    E_nu, E_nu2 = 1, 1 + v
    cov12 = m2_ * E_nu * E_nu - (m * E_nu) * (m * E_nu)  # E[th^2 nu1 nu2] - E[th nu1] E[th nu2]
    var1 = m2_ * E_nu2 - (m * E_nu) ** 2
    rho = cov12 / var1
    target = (m2_ - m**2) / (m2_ * (1 + v) - m**2)
    out.append(_rec(
        "V60b",
        r"$\mu_{jg}=\theta_g\nu_{jg}$, $\nu\perp\theta$, $\mathrm E\nu=1$, $\mathrm{Var}\,\nu=v$: $\mathrm{cor}_g(\mu_{1g},\mu_{2g})=\mathrm{Var}\,\theta/\{\mathrm E\theta^2(1+v)-(\mathrm E\theta)^2\}>0$",
        "exact", sp.simplify(rho - target) == 0,
        r"moments factorised under independence; positive whenever $\mathrm{Var}\,\theta>0$",
    ))

    # V60c: centring per gene gives -1/(J-1) with equal weights
    ok_c, vals = True, []
    for J in range(3, 7):
        P = sp.eye(J) - sp.ones(J, 1) * sp.ones(1, J) / J
        C = P * P.T  # covariance of (I - 1 w') x with Cov x = I
        r = C[0, 1] / sp.sqrt(C[0, 0] * C[1, 1])
        vals.append(r)
        ok_c &= sp.simplify(r + sp.Rational(1, J - 1)) == 0
    out.append(_rec(
        "V60c",
        r"Profiles centred per gene, $\bar{\boldsymbol r}_g=(\boldsymbol I-\boldsymbol 1\boldsymbol w^\top)\boldsymbol x_g$ with $\mathrm{Cov}\,\boldsymbol x_g=\sigma^2\boldsymbol I$, equal weights: $\mathrm{cor}=-1/(J-1)$",
        "exact", ok_c, r"$J=3,\ldots,6$: " + ", ".join(sp.latex(x) for x in vals),
    ))

    # V60d: shrinkage scales size-induced and biological off-diagonals alike
    lam = sp.symbols("lambda", positive=True)
    S = sp.Matrix(3, 3, lambda i, j: 0 if i == j else sp.Symbol(f"s{min(i, j)}{max(i, j)}"))
    B = sp.Matrix(3, 3, lambda i, j: 0 if i == j else sp.Symbol(f"b{min(i, j)}{max(i, j)}"))
    R = sp.eye(3) + S + B
    Rl = (1 - lam) * R + lam * sp.eye(3)
    off_ok = all(sp.expand(Rl[i, j] - (1 - lam) * (S[i, j] + B[i, j])) == 0 for i in range(3) for j in range(3) if i != j)
    ratio = sp.simplify(((1 - lam) * S[0, 1]) / ((1 - lam) * B[0, 1]))
    out.append(_rec(
        "V60d",
        r"$(1-\lambda)\boldsymbol R+\lambda\boldsymbol I$ multiplies every off-diagonal entry by $1-\lambda$: the ratio of size-induced to biological correlation does not depend on $\lambda$ (hypothesis 1 lowers the size bias in absolute value only)",
        "exact", off_ok and sp.diff(ratio, lam) == 0, r"$G=3$, symbolic split $\boldsymbol R=\boldsymbol I+\boldsymbol S+\boldsymbol B$",
    ))

    # V60e: correlation induced by the capture factor between independent genes
    Es, Es2, mg, mh, sg, sh = sp.symbols("Es Es2 mu_g mu_h sigma_g sigma_h", positive=True)
    vs = Es2 - Es**2
    cov = lambda c_yy, a_, b_: Es2 * (c_yy + a_ * b_) - Es**2 * a_ * b_  # V49h route
    r_gh = cov(0, mg, mh) / sp.sqrt(cov(sg**2, mg, mg) * cov(sh**2, mh, mh))
    target = vs * mg * mh / sp.sqrt((Es2 * sg**2 + vs * mg**2) * (Es2 * sh**2 + vs * mh**2))
    out.append(_rec(
        "V60e",
        r"$\boldsymbol X=s\boldsymbol Y$, genes independent in $\boldsymbol Y$: $\mathrm{cor}(X_g,X_h)=\mathrm{Var}(s)\mu_g\mu_h/\sqrt{(\mathrm Es^2\sigma_g^2+\mathrm{Var}(s)\mu_g^2)(\mathrm Es^2\sigma_h^2+\mathrm{Var}(s)\mu_h^2)}$",
        "exact", sp.simplify(r_gh - target) == 0, r"from $E(X_gX_h)=\mathrm Es^2E(Y_gY_h)$, $E X_g=\mathrm Es\,\mu_g$ (route of V49h)",
    ))

    # V60f: condition number of the shrunk equicorrelation matrix
    c, t = sp.symbols("c t", positive=True)
    Req = (1 - c) * sp.eye(G) + c * sp.ones(G, G)
    roots = sp.roots(sp.factor((Req - t * sp.eye(G)).det()), t)
    eig_ok = roots == {1 + (G - 1) * c: 1, 1 - c: G - 1}
    A, Bm = 1 + (G - 1) * c, 1 - c
    kappa = ((1 - lam) * A + lam) / ((1 - lam) * Bm + lam)
    dk = sp.simplify(sp.diff(kappa, lam) * ((1 - lam) * Bm + lam) ** 2 - (Bm - A))
    out.append(_rec(
        "V60f",
        r"$\boldsymbol R=(1-c)\boldsymbol I+c\boldsymbol 1\boldsymbol 1^\top$: $\kappa(\lambda)=\{(1-\lambda)(1+(G-1)c)+\lambda\}/\{(1-\lambda)(1-c)+\lambda\}$, decreasing in $\lambda$ for $c>0$ (hypothesis 2: conditioning, no change of rank)",
        "exact", eig_ok and dk == 0,
        r"eigenvalues from the characteristic polynomial ($G=4$); $\partial_\lambda\kappa=-Gc/\{(1-\lambda)(1-c)+\lambda\}^2$",
    ))

    # V60g: two cells in three genes, rank and the eps I shift
    eps = sp.symbols("epsilon", positive=True)
    x1 = sp.Matrix([3, 1, 4])
    x2 = sp.Matrix([1, 5, 8])  # the example of the vignette figure
    xbar = (x1 + x2) / 2
    Xc = sp.Matrix.hstack(x1 - xbar, x2 - xbar)
    Sx = Xc * Xc.T
    cp = (Sx - t * sp.eye(3)).det()
    cp_eps = (Sx + eps * sp.eye(3) - t * sp.eye(3)).det()
    shift_ok = sp.expand(cp_eps - cp.subs(t, t - eps)) == 0
    rank_ok = Sx.rank() == 1 and sp.expand((Sx + eps * sp.eye(3)).det() - eps**2 * (eps + Sx.trace())) == 0
    ev = sp.symbols("e1:4")
    xs = sp.Matrix(sp.symbols("x1:4"))
    e = sp.Matrix(ev)
    outer = sp.expand((xs + e) * (xs + e).T)
    # expectation: E e = 0, E e e' = eps I (replace e_i e_j by eps delta_ij, e_i by 0)
    expect = outer.applyfunc(lambda z: sp.expand(z).subs({ev[i] * ev[j]: (eps if i == j else 0) for i in range(3) for j in range(3)}).subs({ev[i] ** 2: eps for i in range(3)}).subs({ev[i]: 0 for i in range(3)}))
    noise_ok = sp.simplify(expect - (xs * xs.T + eps * sp.eye(3))) == sp.zeros(3, 3)
    example_ok = Sx == sp.Matrix([[2, -4, -4], [-4, 8, 8], [-4, 8, 8]]) and sp.roots(sp.factor(cp), t) == {18: 1, 0: 2}
    # linear shrinkage is the eps I shift up to the factor 1 - lambda, eps = lambda / (1 - lambda)
    shrink_ok = sp.simplify((1 - lam) * (Sx + lam / (1 - lam) * sp.eye(3)) - ((1 - lam) * Sx + lam * sp.eye(3))) == sp.zeros(3, 3)
    out.append(_rec(
        "V60g",
        r"Two cells, three genes: $\boldsymbol S=\boldsymbol X_c\boldsymbol X_c^\top$ has rank $1\le N-1$; $\boldsymbol S+\varepsilon\boldsymbol I$ has eigenvalues $\mathrm{eig}(\boldsymbol S)+\varepsilon$, rank 3; $E[(\boldsymbol x+\boldsymbol e)(\boldsymbol x+\boldsymbol e)^\top]=\boldsymbol x\boldsymbol x^\top+\varepsilon\boldsymbol I$",
        "exact", shift_ok and rank_ok and noise_ok and example_ok and shrink_ok,
        r"cells $(3,1,4)$, $(1,5,8)$: $\boldsymbol S$ has eigenvalues $18,0,0$; $\det(\boldsymbol S+\varepsilon\boldsymbol I)=\varepsilon^2(\varepsilon+\mathrm{tr}\,\boldsymbol S)$; $(1-\lambda)\boldsymbol S+\lambda\boldsymbol I=(1-\lambda)\{\boldsymbol S+\tfrac{\lambda}{1-\lambda}\boldsymbol I\}$",
    ))

    # V60h: eigenvectors do not depend on lambda
    r12, r13, r23, rho_, = sp.symbols("r12 r13 r23 rho")
    Rg = sp.Matrix([[1, r12, r13], [r12, 1, r23], [r13, r23, 1]])
    vv = sp.Matrix(sp.symbols("v1:4"))
    lhs = ((1 - lam) * Rg + lam * sp.eye(3)) * vv
    rhs = ((1 - lam) * rho_ + lam) * vv
    # use R v = rho v to eliminate R v
    diff_ = sp.expand(lhs - rhs - (1 - lam) * (Rg * vv - rho_ * vv))
    out.append(_rec(
        "V60h",
        r"$\boldsymbol R\boldsymbol v=\rho\boldsymbol v\Rightarrow\{(1-\lambda)\boldsymbol R+\lambda\boldsymbol I\}\boldsymbol v=\{(1-\lambda)\rho+\lambda\}\boldsymbol v$: eigenvectors free of $\lambda$",
        "exact", diff_ == sp.zeros(3, 1), r"$G=3$ symbolic $\boldsymbol R$ and $\boldsymbol v$",
    ))

    # V60i: RMSE lower bound and Pythagorean split for a missing class
    ok_i, details = True, []
    aa = sp.symbols("a", positive=True)
    for C in (4, 6, 9):
        es = sp.symbols(f"e1:{C}")  # errors of the C - 1 retained classes
        cons = {es[-1]: aa - sum(es[:-1])}  # estimates on the simplex: errors sum to a
        rmse2 = (aa**2 + sum(x**2 for x in es)) / C
        d = [x - aa / (C - 1) for x in es]
        lb2 = aa**2 / (C - 1)
        split = sp.expand((rmse2 - lb2 - sum(x**2 for x in d) / C).subs(cons))
        dsum = sp.expand(sum(d).subs(cons))
        # minimum over the constraint (stationary point of the reduced quadratic)
        red = sp.expand(rmse2.subs(cons))
        sol = sp.solve([sp.diff(red, x) for x in es[:-1]], es[:-1], dict=True)[0]
        ok_i &= split == 0 and dsum == 0 and sp.simplify(red.subs(sol) - lb2) == 0
        details.append(rf"$C={C}$")
    out.append(_rec(
        "V60i",
        r"Missing class of mass $a$, $C$ classes scored: $\mathrm{RMSE}^2=a^2/(C-1)+\lVert\boldsymbol d\rVert^2/C$, so $\mathrm{LB}=a/\sqrt{C-1}$ and $\sqrt{\mathrm{RMSE}^2-\mathrm{LB}^2}=\lVert\boldsymbol d\rVert/\sqrt C$",
        "exact", ok_i, ", ".join(details) + r"; minimum of the constrained quadratic equals $\mathrm{LB}^2$; $\boldsymbol 1^\top\boldsymbol d=0$",
    ))

    # V60j: mutual information = generalised Jensen-Shannon divergence
    K, X = 3, 3
    Pm = sp.Matrix(K, X, lambda i, j: sp.Symbol(f"P{i}{j}", positive=True))
    pi = sp.Rational(1, K)
    marg = [sum(pi * Pm[i, j] for i in range(K)) for j in range(X)]
    mi = sum(pi * Pm[i, j] * (sp.log(Pm[i, j]) - sp.log(marg[j])) for i in range(K) for j in range(X))
    H = lambda p: -sum(q * sp.log(q) for q in p)
    jsd = H(marg) - sum(pi * H([Pm[i, j] for j in range(X)]) for i in range(K))
    out.append(_rec(
        "V60j",
        r"Uniform $P(C)$: $I(X;C)=H\bigl(\tfrac1K\sum_cP_c\bigr)-\tfrac1K\sum_cH(P_c)$, the generalised Jensen--Shannon divergence",
        "exact", sp.expand(mi - jsd) == 0, r"$K=3$ classes, 3 outcomes, symbolic $P_c(x)$",
    ))

    # V60k: spillover rows sum to 1, closure baseline, excess sums to 0
    J = 4
    q = sp.symbols("q1:5", positive=True)
    qk = sp.symbols("qr1:5", positive=True)  # estimates after removing type 1
    k = 0
    cons = {qk[-1]: 1 - sum(qk[1:-1])}  # simplex of the retained types (qk[0] unused)
    cons_q = {q[-1]: 1 - sum(q[:-1])}
    A_row = [((qk[j] - q[j]) / q[k]) for j in range(1, J)]
    A0 = [q[j] / (1 - q[k]) for j in range(1, J)]
    s_A = sp.simplify(sum(A_row).subs(cons).subs(cons_q))
    s_A0 = sp.simplify(sum(A0).subs(cons_q))
    s_E = sp.simplify(sum(x - y for x, y in zip(A_row, A0)).subs(cons).subs(cons_q))
    out.append(_rec(
        "V60k",
        r"Type $k$ removed: $A_{kj}=(\hat q^{(-k)}_j-\hat q_j)/\hat q_k$ and the closure $A^0_{kj}=\hat q_j/(1-\hat q_k)$ both sum to 1 over $j\ne k$; the excess $E_{kj}=A_{kj}-A^0_{kj}$ sums to 0",
        "exact", s_A == 1 and s_A0 == 1 and s_E == 0, r"$J=4$, symbolic estimates on the simplex before and after removal",
    ))
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
