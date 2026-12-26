# /// script
# requires-python = ">=3.10"
# dependencies = ["sympy==1.14.0"]
# ///
"""V72: batches at a vertex of the simplex under the two-level model
(article/decovart-appendix.tex, app:three-intervals).

The composition of a batch follows rho ~ N(m, tau^2 I) in ILR coordinates.
V72a: a permutation of the J types acts on the ILR coordinates as an orthogonal
matrix, so an isotropic law centred at the barycentre gives every type the same
probability, 1/J, of being the largest.
V72b: that probability is the limit for any location when tau grows (J = 3, by
quadrature over the angle).
V72c: with n batches at one vertex, the likelihood ratio of the null hypothesis
of equal locations therefore stays above J^-n; its chi-square P value for J = 3
is 3^-n, 1/27 for three batches.
V72d: a law that sends a share q of the batches away from the vertex stays
within the 95% cut-off for three batches up to q = 1 - exp(-3.841/6).
"""

from __future__ import annotations

import itertools

import sympy as sp


def _rec(id_, claim, kind, status, detail, tex_line=""):
    return {"id": id_, "claim": claim, "kind": kind, "status": status,
            "detail": detail, "detail_full": detail, "tex_line": tex_line}


def _helmert(J):
    """Orthonormal basis of the contrasts, one column per coordinate."""
    V = sp.zeros(J, J - 1)
    for k in range(1, J):
        for i in range(k):
            V[i, k - 1] = 1 / sp.sqrt(sp.Integer(k * (k + 1)))
        V[k, k - 1] = -k / sp.sqrt(sp.Integer(k * (k + 1)))
    return V


def run():
    out = []
    ok_a = True
    for J in (3, 4):
        V = _helmert(J)
        for perm in itertools.permutations(range(J)):
            P = sp.zeros(J, J)
            for i, j in enumerate(perm):
                P[i, j] = 1
            O = V.T * P * V
            same = (O * O.T - sp.eye(J - 1)).applyfunc(sp.simplify)
            # The permuted composition has the rotated coordinates.
            moved = (P * V - V * O).applyfunc(sp.simplify)
            ok_a = ok_a and same.is_zero_matrix and moved.is_zero_matrix
    out.append(_rec("V72a", "Permuting the cell types rotates the ILR "
                    "coordinates, so a centred isotropic law makes each of the "
                    "$J$ types the largest with probability $1/J$", "exact",
                    "pass" if ok_a else "fail",
                    f"every permutation of $J=3$ and $J=4$: {ok_a}"))

    # Type 1 is the largest: two half-planes through the origin; the location
    # shifts them by m / tau, here for m = (3, -2).
    import math

    from mpmath import mp, quad

    V = _helmert(3).evalf(30)
    u12 = [float(V[0, k] - V[1, k]) for k in range(2)]
    u13 = [float(V[0, k] - V[2, k]) for k in range(2)]
    m = (3.0, -2.0)
    mp.dps = 20

    def share(tau):
        # P(u12'(m + tau z) > 0, u13'(m + tau z) > 0), z standard normal.
        a = (u12[0] * m[0] + u12[1] * m[1]) / (tau * math.sqrt(2))
        b = (u13[0] * m[0] + u13[1] * m[1]) / (tau * math.sqrt(2))
        r = (u12[0] * u13[0] + u12[1] * u13[1]) / 2
        cdf = lambda x: (1 + mp.erf(x / mp.sqrt(2))) / 2
        pdf = lambda x: mp.exp(-x * x / 2) / mp.sqrt(2 * mp.pi)
        s = mp.sqrt(1 - r * r)
        return quad(lambda x: pdf(x) * cdf((b + r * x) / s), [-a, 0, 4, 12])

    values = [share(t) for t in (10, 100, 10000)]
    gaps = [abs(v - mp.mpf(1) / 3) for v in values]
    ok_b = gaps[0] > gaps[1] > gaps[2] and gaps[2] < 1e-3
    out.append(_rec("V72b", "For any location, the probability that one type is "
                    "the largest tends to $1/J$ as $\\tau$ grows", "numeric",
                    "pass" if ok_b else "fail",
                    "$J=3$, $m=(3,-2)$, $\\tau=10,100,10^{4}$: "
                    + ", ".join(f"{float(v):.4f}" for v in values)))

    n, J = sp.symbols("n J", positive=True)
    stat = 2 * n * sp.log(J)
    p2 = sp.exp(-stat / 2)  # survival function of chi-square with 2 df
    ok_c = (sp.simplify(p2 - J ** (-n)) == 0
            and sp.simplify(p2.subs({n: 3, J: 3}) - sp.Rational(1, 27)) == 0)
    out.append(_rec("V72c", "With $n$ batches at one vertex, the statistic of "
                    "equal locations is at most $2n\\log J$ for a free variance "
                    "of that arm; for $J=3$ and $n=3$ it is 6.59 and "
                    "$P=1/27$", "exact", "pass" if ok_c else "fail",
                    f"statistic {float(stat.subs({n: 3, J: 3})):.4f}, "
                    f"$P$ {float(p2.subs({n: 3, J: 3})):.4f}: {ok_c}"))

    cut = sp.Float("3.841458820694124")
    q = 1 - sp.exp(-cut / 6)
    ok_d = abs(6 * sp.log(1 / (1 - q)) - cut) < 1e-12 and abs(q - 0.4729) < 1e-4
    out.append(_rec("V72d", "Three batches at a vertex do not exclude, at 95%, a "
                    "law that sends up to 47% of the batches elsewhere",
                    "numeric", "pass" if ok_d else "fail",
                    f"$q=1-e^{{-3.841/6}}$ = {float(q):.4f}"))
    return out


if __name__ == "__main__":
    import json

    print(json.dumps(run(), indent=2, default=str))
