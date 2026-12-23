# /// script
# requires-python = ">=3.10"
# dependencies = ["sympy==1.14.0", "mpmath"]
# ///
"""V68: the omnibus test of the cell-type effect used for gene selection
(article/decovart-appendix.tex, Appendix D.2).

V68a: one-way design, intercept and J - 1 indicators. The Wald statistic of
H0: all type effects are zero, with White's covariance built from the
unrestricted least-squares residuals (DiCiccio and Romano 2017, Equation 2),
equals sum_j v_j (rbar_j - rbar_v)^2, v_j = C_j / sigma_j^2 and
sigma_j^2 = (C_j - 1) s_j^2 / C_j. It is J - 1 times the numerator of Welch's
G once s_j^2 replaces sigma_j^2.
V68b: the denominator of G tends to 1 when every C_j grows in proportion.
V68c: G is unchanged by r -> a r + b (a != 0): dividing the residuals of a
gene by a common factor, such as the square root of its dispersion, leaves
the statistic, hence the permutation test, unchanged.
V68d: two types with the same mean, variances s1, s2 and C1, C2 cells. The
difference of means has variance s1/C1 + s2/C2; over all label permutations
it has variance {(C1 s1 + C2 s2)/C} C/{(C - 1)} (1/C1 + 1/C2) in the limit of
the empirical variance, that is s1/C2 + s2/C1 up to C/(C - 1). The ratio
exceeds 1 iff (C1 - C2)(s2 - s1) > 0: the rare type is the more variable.
V68e: J = 2: the denominator of G is 1 and G = (rbar_1 - rbar_2)^2 /
(s1^2/C1 + s2^2/C2), the squared Welch t.
V68f: score test. In the negative-binomial model with a log link and a known
dispersion, the score of the type effects at the fit of M0 is
U_j = sum_{c in j} (x_c - m_c) m_c / V(m_c), and the efficient information of
the effects given the intercept is diag(O) - O O' / sum(O),
O_j = sum_{c in j} m_c^2 / V(m_c). Rao's statistic is sum_j U_j^2 / O_j. With
equal size factors it equals the between-type sum of squares
sum_j C_j rbar_j^2 of the Pearson residuals; with unequal ones it does not.
"""

from __future__ import annotations

from itertools import permutations

import sympy as sp

R = sp.Rational


def _rec(id_, claim, kind, status, detail, tex_line=""):
    return {"id": id_, "claim": claim, "kind": kind, "status": status,
            "detail": detail, "detail_full": detail, "tex_line": tex_line}


def _mean_var(x):
    m = sum(x) / R(len(x))
    return m, sum((v - m) ** 2 for v in x) / R(len(x) - 1)


def _welch(groups):
    """Numerator (before division by J - 1) and denominator of Welch's G."""
    J = len(groups)
    C = [len(x) for x in groups]
    mv = [_mean_var(x) for x in groups]
    w = [R(c) / v for c, (_, v) in zip(C, mv)]
    W = sum(w)
    centre = sum(wj * m for wj, (m, _) in zip(w, mv)) / W
    num = sum(wj * (m - centre) ** 2 for wj, (m, _) in zip(w, mv))
    den = 1 + R(2 * (J - 2), J**2 - 1) * sum(
        (1 - wj / W) ** 2 / R(c - 1) for wj, c in zip(w, C))
    return num, den


DATA = [[R(1), R(4), R(2), R(7)], [R(3), R(3), R(8)],
        [R(0), R(5), R(9), R(1), R(2)]]


def run():
    out = []

    # V68a ----------------------------------------------------------------
    J = len(DATA)
    y = sp.Matrix([v for g in DATA for v in g])
    lab = [j for j, g in enumerate(DATA) for _ in g]
    X = sp.Matrix(len(lab), J, lambda i, k: 1 if k == 0 or lab[i] == k else 0)
    XtXi = (X.T * X).inv()
    beta = XtXi * X.T * y
    e = y - X * beta
    meat = X.T * sp.diag(*[v**2 for v in e]) * X
    V = XtXi * meat * XtXi
    b = beta[1:, 0]
    wald = (b.T * V[1:, 1:].inv() * b)[0]
    v, m = [], []
    for g in DATA:
        mj, s2 = _mean_var(g)
        m.append(mj)
        v.append(R(len(g)) / (s2 * R(len(g) - 1, len(g))))
    c0 = sum(a * b_ for a, b_ in zip(v, m)) / sum(v)
    direct = sum(a * (b_ - c0) ** 2 for a, b_ in zip(v, m))
    ok = sp.nsimplify(wald - direct) == 0
    out.append(_rec("V68a", "Heteroscedasticity-consistent Wald statistic of a "
                    "one-way design = weighted between-type sum of squares",
                    "exact", "pass" if ok else "fail",
                    f"rational data, J=3: difference {sp.nsimplify(wald-direct)}"))

    # V68b ----------------------------------------------------------------
    t = sp.symbols("t", positive=True)
    s = sp.symbols("s1:5", positive=True)
    a = sp.symbols("a1:5", positive=True)
    w = [t * ai / si for ai, si in zip(a, s)]
    W = sum(w)
    den = 1 + R(2 * 2, 15) * sum((1 - wj / W) ** 2 / (t * ai - 1)
                                 for wj, ai in zip(w, a))
    num = {**{x: R(k + 1, 2) for k, x in enumerate(s)},
           **{x: k + 1 for k, x in enumerate(a)}}
    lim = sp.limit(den.subs(num), t, sp.oo)
    # weights are free of t, so the sum is O(1/t) for any (a, s)
    free = all(sp.simplify(sp.diff(wj / W, t)) == 0 for wj in w)
    ok = lim == 1 and free
    out.append(_rec("V68b", "Denominator of Welch's G tends to 1 as all C_j "
                    "grow in proportion", "exact", "pass" if ok else "fail",
                    f"J=4: limit {lim}; weights free of the scale: {free}"))

    # V68c ----------------------------------------------------------------
    al, be = sp.symbols("alpha beta", real=True, nonzero=True)
    n0, d0 = _welch(DATA)
    n1, d1 = _welch([[al * x + be for x in g] for g in DATA])
    ok = (sp.simplify(n1 - n0) == 0) and (sp.simplify(d1 - d0) == 0)
    out.append(_rec("V68c", "Welch's G is invariant to r -> a r + b", "exact",
                    "pass" if ok else "fail", "symbolic a, b on rational data"))

    # V68d ----------------------------------------------------------------
    # (i) permutation variance of a mean difference, by full enumeration
    x = [R(1), R(4), R(2), R(7), R(0)]
    C1, C2, C = 3, 2, 5
    diffs = [sum(q[:C1]) / R(C1) - sum(q[C1:]) / R(C2) for q in permutations(x)]
    pv = sum(d**2 for d in diffs) / R(len(diffs))
    _, s2 = _mean_var(x)
    ok1 = sp.nsimplify(pv - s2 * (R(1, C1) + R(1, C2))) == 0
    # (ii) with equal means, S^2 -> (C1 s1 + C2 s2)/C
    c1, c2, v1, v2 = sp.symbols("C1 C2 v1 v2", positive=True)
    perm = (c1 * v1 + c2 * v2) / (c1 + c2) * (1 / c1 + 1 / c2)
    ok2 = sp.simplify(perm - (v1 / c2 + v2 / c1)) == 0
    samp = v1 / c1 + v2 / c2
    ok3 = sp.simplify((samp - perm) - (c1 - c2) * (v2 - v1) / (c1 * c2)) == 0
    ex = {c1: 2000, c2: 25, v1: 1, v2: 2}
    ratio = (samp / perm).subs(ex)
    z = sp.sqrt(2) * sp.erfinv(R(95, 100))
    size = sp.N(1 - sp.erf(z / sp.sqrt(ratio) / sp.sqrt(2)), 6)
    ok = ok1 and ok2 and ok3
    out.append(_rec("V68d", "Two types: sampling variance s1/C1 + s2/C2 against "
                    "permutation variance s1/C2 + s2/C1", "exact",
                    "pass" if ok else "fail",
                    f"enumeration {ok1}; limit {ok2}; sign {ok3}; C=(2000,25), "
                    f"variances (1,2): ratio {sp.N(ratio, 5)}, size of a 5% "
                    f"unstudentised test {size}"))

    # V68e ----------------------------------------------------------------
    g = DATA[:2]
    n2, d2 = _welch(g)
    (m1, s1), (m2, s22) = map(_mean_var, g)
    t2 = (m1 - m2) ** 2 / (s1 / len(g[0]) + s22 / len(g[1]))
    ok = d2 == 1 and sp.nsimplify(n2 - t2) == 0
    out.append(_rec("V68e", "J = 2: G is the squared Welch t", "exact",
                    "pass" if ok else "fail", f"denominator {d2}"))

    # V68f ----------------------------------------------------------------
    psi = sp.symbols("psi", positive=True)
    b0, b2, b3 = sp.symbols("b0 b2 b3", real=True)
    counts = [[2, 5, 1], [7, 4], [3, 0, 6, 1]]

    def rao(size):
        """Rao's statistic from the derivatives, and its closed form."""
        eff = [sp.Integer(0), b2, b3]
        ll, info = 0, sp.zeros(3, 3)
        z = [b0, b2, b3]
        for j, g_ in enumerate(counts):
            for x_, s_ in zip(g_, size[j]):
                m_ = s_ * sp.exp(b0 + eff[j])
                ll += x_ * sp.log(m_) - (x_ + psi) * sp.log(m_ + psi)
                d = sp.Matrix([sp.diff(sp.log(m_), k) for k in z])
                info += d * d.T * m_ / (1 + m_ / psi)
        # fit of M0: solve the intercept equation numerically at psi = 3
        at = {b2: 0, b3: 0, psi: 3}
        f = sp.diff(ll, b0).subs(at)
        root = sp.nsolve(f, b0, 0, prec=40)
        at[b0] = root
        sc = sp.Matrix([sp.diff(ll, k).subs(at) for k in z])
        im = info.subs(at)
        stat = (sc.T * im.inv() * sc)[0]
        res = [[(x_ - s_ * sp.exp(root))
                / sp.sqrt(s_ * sp.exp(root) * (1 + s_ * sp.exp(root) / 3))
                for x_, s_ in zip(g_, size[j])]
               for j, g_ in enumerate(counts)]
        between = sum(sum(r_) ** 2 / len(r_) for r_ in res)
        num_, den_ = [], []
        for j, g_ in enumerate(counts):
            ms = [s_ * sp.exp(root) for s_ in size[j]]
            num_.append(sum((x_ - m_) / (1 + m_ / 3)
                            for x_, m_ in zip(g_, ms)))
            den_.append(sum(m_ / (1 + m_ / 3) for m_ in ms))
        closed = sum(u**2 / o for u, o in zip(num_, den_))
        return [sp.N(q, 25) for q in (stat, closed, between)]

    same = rao([[1] * 3, [1] * 2, [1] * 4])
    diff = rao([[1, 2, R(1, 2)], [3, 1], [1, R(1, 3), 2, 1]])
    ok = (abs(same[0] - same[1]) < 1e-15 and abs(same[0] - same[2]) < 1e-15
          and abs(diff[0] - diff[1]) < 1e-15 and abs(diff[0] - diff[2]) > 1e-3)
    out.append(_rec("V68f", "Rao's score statistic of the type effect equals "
                    "the between-type sum of squares of the Pearson residuals "
                    "when the size factors are equal", "numeric",
                    "pass" if ok else "fail",
                    f"equal depth: score {sp.N(same[0], 8)}, closed form "
                    f"{sp.N(same[1], 8)}, between-type {sp.N(same[2], 8)}; "
                    f"unequal depth: {sp.N(diff[0], 8)}, {sp.N(diff[1], 8)}, "
                    f"{sp.N(diff[2], 8)}"))
    return out


if __name__ == "__main__":
    import json

    print(json.dumps(run(), indent=2, default=str))
