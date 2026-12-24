# /// script
# requires-python = ">=3.10"
# dependencies = ["sympy==1.14.0"]
# ///
"""V71: scaling mismatches between the reference and the bulk (SI Appendix F2,
"Scaling mismatches between the reference and the bulk", and A2, cell sizes).

V71a: signatures supplied with a factor h_j per cell type return p_j / h_j up to
closure: transcript shares for h_j = 1 / S_j, p_j / t_j for a technical size t_j.
V71b: a factor b_g per gene has an exact composition only when it is constant;
otherwise least squares moves the composition towards the type whose markers
carry the large factors.
V71c: the share of the reads of a cell that map to genes, x / (x + s) with s
spike-in reads, understates every ratio of RNA contents x1 / x2 > 1.
V71d: dividing by the library size keeps the length factor of a full-length
library; dividing by the length first, as TPM does, removes it.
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
    p = sp.Matrix(sp.symbols("p1:4", positive=True))
    h = sp.symbols("h1:4", positive=True)
    c = sp.symbols("c", positive=True)
    M = sp.Matrix([[4, 1, 0], [1, 3, 1], [0, 1, 5], [2, 1, 1]])
    H = sp.diag(*h)
    w = ((M * H).T * (M * H)).inv() * (M * H).T * (c * M * p)
    got = w / sum(w)
    want = sp.Matrix([u / v for u, v in zip(p, h)])
    ok_a = _zero(got - want / sum(want))
    out.append(_rec("V71a", "Signatures scaled by $h_j$ per cell type return "
                    "$p_j/h_j$ up to closure, whatever the scale $c$", "exact",
                    "pass" if ok_a else "fail",
                    f"symbolic $p$, $h$, $c$ on a $4\\times3$ design: {ok_a}"))

    M2 = sp.Matrix([[4, 1], [1, 4], [1, 1]])
    q = sp.Matrix([sp.Rational(1, 2), sp.Rational(1, 2)])

    def fit(b):
        y = sp.diag(*b) * M2 * q
        v = (M2.T * M2).inv() * M2.T * y
        return v / sum(v), (y - M2 * v)

    same, res_same = fit([3, 3, 3])
    skew, res_skew = fit([3, 1, 1])
    ok_b = _zero(same - q) and _zero(res_same) and skew[0] > q[0] and not _zero(
        res_skew)
    out.append(_rec("V71b", "A gene factor leaves an exact composition only "
                    "when it is constant; if the markers of type 1 carry the "
                    "large factor, least squares over-estimates type 1",
                    "exact", "pass" if ok_b else "fail",
                    f"factor (3, 1, 1), $p=(1/2,1/2)$: least-squares share "
                    f"{sp.nsimplify(skew[0])} for type 1"))

    x2, d, s = sp.symbols("x2 d s", positive=True)
    x1 = x2 + d
    gap = sp.together(x1 / x2 - (x1 / (x1 + s)) / (x2 / (x2 + s)))
    num, den = sp.fraction(sp.factor(gap))
    ok_c = sp.expand(num).is_positive is True and sp.expand(den).is_positive
    out.append(_rec("V71c", "The gene share $x/(x+s)$ of the reads of a cell "
                    "understates every ratio $x_1/x_2>1$ of RNA contents",
                    "exact", "pass" if ok_c else "fail",
                    f"$x_1/x_2$ minus the ratio of shares is "
                    f"${sp.latex(sp.factor(gap))}>0$"))

    m = sp.symbols("m1:3", positive=True)
    L = sp.symbols("L1:3", positive=True)
    truth = m[0] / sum(m)
    cpm = L[0] * m[0] / (L[0] * m[0] + L[1] * m[1])
    tpm = (L[0] * m[0] / L[0]) / (L[0] * m[0] / L[0] + L[1] * m[1] / L[1])
    ok_d = sp.simplify(tpm - truth) == 0 and sp.simplify(cpm - truth) != 0
    out.append(_rec("V71d", "Library-size units keep the length factor of a "
                    "full-length library; TPM removes it", "exact",
                    "pass" if ok_d else "fail",
                    f"two genes, symbolic lengths: {ok_d}"))
    return out


if __name__ == "__main__":
    import json

    print(json.dumps(run(), indent=2, default=str))
