# /// script
# requires-python = ">=3.10"
# dependencies = ["sympy==1.14.0"]
# ///
"""V52: the bridge between the population and single-cell laws
(vignette 02-3 #sec-fisher-bridge, 04-3 #sec-cs-fcov, 02-2
#sec-sc-estimated-reference).

Derivation routes (nothing is copied from the vignettes):
* V52a: with Sigma_W,j = n p0_j Sigma_B,j, V_sc(p0) = S_W(p0)/n equals
  V_pop(p0) = sum p0_j^2 Sigma_B,j; the derivatives at p0 are in the ratio
  1:2, so the covariance information (1/2) tr[(V^-1 V')^2] is in the ratio
  1:4. Generic symmetric 2 x 2 matrices, J = 2, exact.
* V52b: V_hier(p; n) = S_B(p) + S_W(p)/n tends to S_B(p) as n -> infinity,
  entrywise limit with generic symbols.
* V52c: for y ~ N(c mu p, phi S_W(p)) with c = a n and phi = a^2 n, minus
  the second derivative in p1 of the expected log-likelihood (built from
  the first two moments of y) at the truth equals
  n d' S_W^-1 d + (1/2) tr[(S_W^-1 (Sigma_1 - Sigma_2))^2], d = mu_1 - mu_2,
  for every a. Rational sampling, G = 2, J = 2.
* V52d: the efficient information of p1 (Schur complement removing c and
  phi, from the Gaussian information of (p1, c, phi)) does not depend on
  the capture ratio a. Rational sampling, G = 3, J = 2.
* V52f: the covariance share at n cells after calibration at n0 is
  f / (f + (1 - f) n / n0) (vignette R2-matched-core #eq-mc-share-n).
* V52e: diagonal-target shrinkage Sigma_hat_j = (1 - l) V_j + l diag(V_j):
  the off-diagonal entries of Sigma_hat_j - Sigma_hat_k are (1 - l) times
  those of V_j - V_k, the diagonal entries are those of V_j - V_k. Generic
  symmetric 3 x 3 matrices, exact.
"""

from __future__ import annotations

import json
import random

import sympy as sp


def _sym(prefix, g):
    m = sp.zeros(g, g)
    for i in range(g):
        for j in range(i, g):
            s = sp.Symbol(f"{prefix}{i}{j}", real=True)
            m[i, j] = s
            m[j, i] = s
    return m


def _rand_spd(rng, g):
    while True:
        a = sp.Matrix(g, g, lambda i, j: sp.Rational(rng.randint(-5, 5), 4))
        m = a * a.T + sp.eye(g) * sp.Rational(rng.randint(1, 4), 2)
        if m.det() > 0:
            return m


def _gauss_info(dm, dV, V):
    """Gaussian expected information from mean and covariance derivatives."""
    Vi = V.inv()
    k = len(dm)
    out = sp.zeros(k, k)
    for a in range(k):
        for b in range(k):
            out[a, b] = (dm[a].T * Vi * dm[b])[0, 0] + sp.Rational(1, 2) * (
                Vi * dV[a] * Vi * dV[b]
            ).trace()
    return out


def run():
    records = []

    # V52a: anchor identity and derivative ratio.
    B1, B2 = _sym("b", 2), _sym("c", 2)
    q, n = sp.symbols("q n", positive=True)
    p = sp.symbols("p", positive=True)
    W1, W2 = n * q * B1, n * (1 - q) * B2
    v_sc = (q * W1 + (1 - q) * W2) / n
    v_pop = q**2 * B1 + (1 - q) ** 2 * B2
    ok_value = sp.simplify(v_sc - v_pop) == sp.zeros(2, 2)
    d_sc = sp.diff((p * W1 + (1 - p) * W2) / n, p).subs(p, q)
    d_pop = sp.diff(p**2 * B1 + (1 - p) ** 2 * B2, p).subs(p, q)
    ok_ratio = sp.simplify(d_pop - 2 * d_sc) == sp.zeros(2, 2)
    Vi = v_pop.inv()
    info_sc = sp.Rational(1, 2) * ((Vi * d_sc) ** 2).trace()
    info_pop = sp.Rational(1, 2) * ((Vi * d_pop) ** 2).trace()
    ok_info = sp.simplify(info_pop - 4 * info_sc) == 0
    records.append(
        {
            "id": "V52a",
            "claim": r"Anchor $\boldsymbol\Sigma_{W,j}=np_{0j}\boldsymbol\Sigma_{B,j}$: $\boldsymbol S_W(\boldsymbol p_0)/n=\boldsymbol S_B(\boldsymbol p_0)$, derivatives at $\boldsymbol p_0$ in the ratio $1:2$, covariance information in the ratio $1:4$",
            "kind": "exact",
            "status": "pass" if (ok_value and ok_ratio and ok_info) else "fail",
            "detail": r"generic symmetric $2\times2$ $\boldsymbol\Sigma_{B,j}$, $J=2$; residuals $0$",
            "tex_line": "",
        }
    )

    # V52b: hierarchical limit.
    W1g, W2g = _sym("w", 2), _sym("v", 2)
    v_hier = p**2 * B1 + (1 - p) ** 2 * B2 + (p * W1g + (1 - p) * W2g) / n
    lim = v_hier.applyfunc(lambda e: sp.limit(e, n, sp.oo))
    ok_b = sp.simplify(lim - (p**2 * B1 + (1 - p) ** 2 * B2)) == sp.zeros(2, 2)
    records.append(
        {
            "id": "V52b",
            "claim": r"$\boldsymbol S_B(\boldsymbol p)+\boldsymbol S_W(\boldsymbol p)/n\to\boldsymbol S_B(\boldsymbol p)$ as $n\to\infty$, at every composition",
            "kind": "exact",
            "status": "pass" if ok_b else "fail",
            "detail": r"entrywise limit, generic symbols; residual $\boldsymbol 0$",
            "tex_line": "",
        }
    )

    # V52c: single-cell information with c^2 / phi = n, from moments.
    rng = random.Random(20261130)
    p1, a = sp.symbols("p1 a", positive=True)
    worst_c = 0
    for _ in range(12):
        g = 2
        S1, S2 = _rand_spd(rng, g), _rand_spd(rng, g)
        mu = sp.Matrix(g, 2, lambda i, j: rng.randint(5, 30))
        nn = rng.choice([10, 100, 1000])
        aa = sp.Rational(rng.randint(1, 9), rng.randint(1, 5))
        qq = sp.Rational(rng.randint(1, 9), 10)
        c, phi = aa * nn, aa**2 * nn

        def mom(x):
            return c * mu * sp.Matrix([x, 1 - x]), phi * (x * S1 + (1 - x) * S2)

        m_star, V_star = mom(qq)
        m, V = mom(p1)
        gap = m_star - m
        expected = -sp.Rational(1, 2) * (
            sp.log(V.det()) + (V.inv() * (V_star + gap * gap.T)).trace()
        )
        info = -sp.diff(expected, p1, 2).subs(p1, qq)
        S = qq * S1 + (1 - qq) * S2
        d = mu[:, 0] - mu[:, 1]
        formula = nn * (d.T * S.inv() * d)[0, 0] + sp.Rational(1, 2) * (
            (S.inv() * (S1 - S2)) ** 2
        ).trace()
        worst_c = max(worst_c, abs(sp.nsimplify(sp.simplify(info - formula))))
    records.append(
        {
            "id": "V52c",
            "claim": r"For $\boldsymbol y\sim\mathcal N(c\tilde{\boldsymbol\mu}\boldsymbol p,\phi\boldsymbol S_W(\boldsymbol p))$ with $c=an$, $\phi=a^2n$: $I_{p_1}=n\boldsymbol d^{\top}\boldsymbol S_W^{-1}\boldsymbol d+\tfrac12\mathrm{tr}[(\boldsymbol S_W^{-1}(\boldsymbol\Sigma_{W,1}-\boldsymbol\Sigma_{W,2}))^2]$ for every $a$",
            "kind": "rational-sampling",
            "status": "pass" if worst_c == 0 else "fail",
            "detail": rf"minus the second derivative of the expected log-likelihood built from moments; 12 random rational models, $G=J=2$; largest residual ${sp.latex(worst_c)}$",
            "tex_line": "",
        }
    )

    # V52d: efficient information does not depend on a.
    worst_d = 0
    for _ in range(8):
        g = 3
        S1, S2 = _rand_spd(rng, g), _rand_spd(rng, g)
        mu = sp.Matrix(g, 2, lambda i, j: rng.randint(5, 30))
        nn = rng.choice([10, 100])
        qq = sp.Rational(rng.randint(1, 9), 10)
        vals = []
        for aa in (sp.Integer(1), sp.Rational(rng.randint(2, 9), 3)):
            c, phi = aa * nn, aa**2 * nn
            pv = sp.Matrix([qq, 1 - qq])
            S = qq * S1 + (1 - qq) * S2
            dm = [c * (mu[:, 0] - mu[:, 1]), mu * pv, sp.zeros(g, 1)]
            dV = [phi * (S1 - S2), sp.zeros(g, g), S]
            info = _gauss_info(dm, dV, phi * S)
            eff = info[0, 0] - (info[0, 1:] * info[1:, 1:].inv() * info[1:, 0])[0, 0]
            vals.append(sp.simplify(eff))
        worst_d = max(worst_d, abs(vals[0] - vals[1]))
    records.append(
        {
            "id": "V52d",
            "claim": r"The efficient information of $p_1$ after estimating $c=an$ and $\phi=a^2n$ does not depend on the capture ratio $a$",
            "kind": "rational-sampling",
            "status": "pass" if worst_d == 0 else "fail",
            "detail": rf"Schur complement of the Gaussian information of $(p_1,c,\phi)$; 8 random rational models, $G=3$, $J=2$, two values of $a$ each; largest difference ${sp.latex(worst_d)}$",
            "tex_line": "",
        }
    )

    # V52e: diagonal-target shrinkage attenuates off-diagonal contrasts.
    l = sp.Symbol("lambda", positive=True)
    Vj, Vk = _sym("x", 3), _sym("y", 3)

    def shrink(M):
        return (1 - l) * M + l * sp.diag(*[M[i, i] for i in range(3)])

    diff_hat = shrink(Vj) - shrink(Vk)
    diff_raw = Vj - Vk
    ok_e = True
    for i in range(3):
        for j in range(3):
            target = diff_raw[i, j] if i == j else (1 - l) * diff_raw[i, j]
            ok_e = ok_e and sp.simplify(diff_hat[i, j] - target) == 0
    records.append(
        {
            "id": "V52e",
            "claim": r"With $\hat{\boldsymbol\Sigma}_{W,j}=(1-\lambda)\boldsymbol V_j+\lambda\,\mathrm{diag}(\boldsymbol V_j)$, the off-diagonal entries of $\hat{\boldsymbol\Sigma}_{W,j}-\hat{\boldsymbol\Sigma}_{W,k}$ are $(1-\lambda)$ times those of $\boldsymbol V_j-\boldsymbol V_k$; the diagonal entries are unchanged",
            "kind": "exact",
            "status": "pass" if ok_e else "fail",
            "detail": r"generic symmetric $3\times3$ matrices; residuals $0$",
            "tex_line": "",
        }
    )
    # V52f: share of the covariance information at n cells after a
    # calibration at n0, from the Gaussian information blocks.
    fs, nn, n0 = sp.symbols("f_star n n0", positive=True)
    worst_f = 0
    for _ in range(6):
        g = 2
        S = _rand_spd(rng, g)
        h = sp.Matrix(g, g, lambda i, j: sp.Rational(rng.randint(-5, 5), 3))
        h = (h + h.T) / 2
        h = h - sp.eye(g) * h.trace() / g
        E = S * h * S  # any symmetric mode; its trace against S^-1 is irrelevant here
        q = sp.Rational(rng.randint(1, 9), 10)
        load = sp.Matrix([1 - q, -q])  # p0' a = 0 with p0 = (q, 1 - q)
        d = sp.Matrix([rng.randint(-5, 5), rng.randint(1, 5)])
        t = sp.Symbol("t", positive=True)
        Sig1, Sig2 = S + t * load[0] * E, S + t * load[1] * E
        S_p0 = q * Sig1 + (1 - q) * Sig2
        Si = S_p0.inv()
        mean_info = lambda n_: n_ * (d.T * Si * d)[0, 0]
        cov_info = sp.Rational(1, 2) * ((Si * (Sig1 - Sig2)) ** 2).trace()
        share = lambda n_: cov_info / (mean_info(n_) + cov_info)
        t2 = sp.solve(sp.Eq(share(n0), fs), t)
        t_star = [r for r in t2 if r.is_positive is not False][0]
        got = sp.simplify(share(nn).subs(t, t_star))
        worst_f = max(worst_f, abs(sp.simplify(got - fs / (fs + (1 - fs) * nn / n0))))
    records.append(
        {
            "id": "V52f",
            "claim": r"After calibrating $t$ to a share $f^\star$ at $n_0$ cells and $\boldsymbol p_0$, the share at $n$ cells is $f^\star/\{f^\star+(1-f^\star)n/n_0\}$",
            "kind": "rational-sampling",
            "status": "pass" if worst_f == 0 else "fail",
            "detail": rf"Gaussian information blocks at $\boldsymbol p_0$, $t$ solved symbolically in $f^\star$ and $n_0$; 6 random rational models, $G=J=2$; largest residual ${sp.latex(worst_f)}$",
            "tex_line": "",
        }
    )
    return records


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
