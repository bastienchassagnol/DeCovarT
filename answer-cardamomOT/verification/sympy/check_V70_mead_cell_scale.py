# /// script
# requires-python = ">=3.10"
# dependencies = ["sympy==1.14.0"]
# ///
"""V70: MEAD on the scale of the cell proportions (R/02_04_competitor_deconvolution.R,
deconvolute_mead(intervals = TRUE)).

V70a: with X -> X S and V -> S V S, S = diag(s), the corrected least-squares
coefficient (X'X - V)^-1 X'y becomes S^-1 b, so the closed estimate is
p_j = (q_j / s_j) / sum_k (q_k / s_k).
V70b: the same scaling carries the sandwich: the covariance of the closed
estimate computed on the scaled signature equals the delta method of the map
q -> p applied to the covariance of the shares q.
"""

from __future__ import annotations

import sympy as sp


def _rec(id_, claim, kind, status, detail, tex_line=""):
    return {"id": id_, "claim": claim, "kind": kind, "status": status,
            "detail": detail, "detail_full": detail, "tex_line": tex_line}


def _zero(m) -> bool:
    return sp.Matrix(m).applyfunc(sp.simplify).is_zero_matrix is True


def run():
    out = []
    s = sp.symbols("s1:4", positive=True)
    S = sp.diag(*s)
    X = sp.Matrix([[2, 1, 0], [1, 3, 1], [0, 1, 4], [1, 0, 2]])
    y = sp.Matrix([3, 5, 4, 2])
    V = sp.Matrix([[sp.Rational(1, 5), sp.Rational(1, 10), 0],
                   [sp.Rational(1, 10), sp.Rational(1, 4), 0],
                   [0, 0, sp.Rational(1, 3)]])
    b = (X.T * X - V).inv() * X.T * y
    Xs = X * S
    b_s = (Xs.T * Xs - S * V * S).inv() * Xs.T * y
    ok_a = _zero(b_s - S.inv() * b)
    out.append(_rec("V70a", "Scaling the signature columns by the cell sizes "
                    "$s_j$, and the noise correction by $s_js_k$, turns the "
                    "MEAD coefficient $b$ into $b_j/s_j$", "exact",
                    "pass" if ok_a else "fail",
                    f"symbolic sizes, rational $4\\times3$ design: {ok_a}"))

    bb = sp.symbols("b1:4", positive=True)
    q = [k / sum(bb) for k in bb]
    qq = sp.symbols("q1:4", positive=True)
    p_of_q = sp.Matrix([(u / t) / sum(v / w for v, w in zip(qq, s))
                        for u, t in zip(qq, s)])
    back = dict(zip(qq, q))
    j_q = sp.Matrix(q).jacobian(bb)
    j_pq = p_of_q.jacobian(qq).subs(back, simultaneous=True)
    c = sp.Matrix([[2, 1, 0], [1, 3, 1], [0, 1, 1]])
    delta = j_pq * j_q * c * j_q.T * j_pq.T
    bs = sp.symbols("d1:4", positive=True)
    j_s = sp.Matrix([k / sum(bs) for k in bs]).jacobian(bs).subs(
        {d: k / t for d, k, t in zip(bs, bb, s)}, simultaneous=True)
    scaled = j_s * S.inv() * c * S.inv() * j_s.T
    ok_b = _zero(delta - scaled)
    out.append(_rec("V70b", "The sandwich covariance of the closed estimate on "
                    "the scaled signature is the delta method of "
                    "$p_j=(q_j/s_j)/\\sum_k(q_k/s_k)$", "exact",
                    "pass" if ok_b else "fail",
                    f"symbolic coefficients and sizes, $J=3$: {ok_b}"))
    return out


if __name__ == "__main__":
    import json

    print(json.dumps(run(), indent=2, default=str))
