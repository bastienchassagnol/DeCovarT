#!/usr/bin/env python3
"""Wrap long prose lines of LaTeX sources at 80 characters.

Only lines longer than the limit are split; short lines are never joined, so
the one-sentence-per-line layout of the manuscripts is kept. A line is split
at a space before the limit, never inside display maths or tabular
environments, inside the argument of \\cite, \\ref, \\label, \\url, \\href and
similar commands, or after the first unescaped %. Continuation lines keep the
indentation of the original line. Lines that cannot be split safely are left
as they are and reported.

Usage: python3 scripts/dev/wrap_tex.py FILE.tex [FILE.tex ...] [--check]
"""

from __future__ import annotations

import re
import sys

LIMIT = 80
SKIP_ENVS = {
    "equation", "equation*", "align", "align*", "aligned", "subequations",
    "gather", "multline", "tabular", "tabularx", "tabular*", "longtable",
    "verbatim", "minted", "tikzpicture", "algorithmic", "array", "cases",
}
NOBREAK_CMDS = {
    "cite", "citep", "citet", "ref", "eqref", "cref", "Cref", "label", "url",
    "href", "repo", "repro", "vignette", "includegraphics", "input",
    "externaldocument", "texttt",
}
BEGIN = re.compile(r"\\begin\{([^}]+)\}")
END = re.compile(r"\\end\{([^}]+)\}")


def comment_start(line: str) -> int:
    for i, ch in enumerate(line):
        if ch == "%" and (i == 0 or line[i - 1] != "\\"):
            return i
    return len(line)


def break_points(line: str, stop: int) -> list[int]:
    """Indices of spaces where the line may be split."""
    points, stack, i = [], [], 0
    math = False
    while i < stop:
        ch = line[i]
        if ch == "\\" and i + 1 < stop:
            m = re.match(r"\\([A-Za-z]+|.)", line[i:])
            name = m.group(1)
            if name == "(":
                math = True
            elif name == ")":
                math = False
            j = i + len(m.group(0))
            if j < stop and line[j] == "{":
                stack.append(name)
                i = j + 1
                continue
            i = j
            continue
        if ch == "{":
            stack.append("")
        elif ch == "}" and stack:
            stack.pop()
        elif ch == " " and i > 0 and line[i - 1] != " ":
            protected = any(c in NOBREAK_CMDS for c in stack)
            nxt = line[i + 1] if i + 1 < len(line) else ""
            if not protected and nxt not in "[ " and line[i - 1] != "\\":
                points.append(i)
        i += 1
    return points


def wrap_line(line: str) -> list[str] | None:
    indent = re.match(r"\s*", line).group(0)
    out, rest = [], line
    while len(rest) > LIMIT:
        stop = comment_start(rest)
        pts = [p for p in break_points(rest, stop)
               if len(indent) < p <= LIMIT and rest[:p].strip()]
        if not pts:
            return None if not out else out + [rest]
        p = pts[-1]
        out.append(rest[:p].rstrip())
        rest = indent + rest[p + 1:].lstrip()
    out.append(rest)
    return out


def process(text: str) -> tuple[str, list[int]]:
    lines, out, depth, failed = text.split("\n"), [], [], []
    for n, line in enumerate(lines, 1):
        skipping = any(e in SKIP_ENVS for e in depth)
        stripped = line.lstrip()
        candidate = (len(line) > LIMIT and not skipping
                     and not stripped.startswith("%")
                     and "\\includegraphics" not in line
                     and not stripped.startswith(("\\section", "\\subsection",
                                                  "\\subsubsection")))
        if candidate:
            wrapped = wrap_line(line)
            if wrapped is None:
                failed.append(n)
                out.append(line)
            else:
                out.extend(wrapped)
        else:
            if len(line) > LIMIT and not skipping and not stripped.startswith("%"):
                failed.append(n)
            out.append(line)
        code = line[:comment_start(line)]
        for m in re.finditer(r"\\(begin|end)\{([^}]+)\}", code):
            if m.group(1) == "begin":
                depth.append(m.group(2))
            elif depth and depth[-1] == m.group(2):
                depth.pop()
    return "\n".join(out), failed


def main(argv: list[str]) -> int:
    check = "--check" in argv
    files = [a for a in argv if a != "--check"]
    status = 0
    for f in files:
        text = open(f, encoding="utf-8").read()
        new, failed = process(text)
        if check:
            if new != text:
                print(f"{f}: lines longer than {LIMIT} characters")
                status = 1
        elif new != text:
            open(f, "w", encoding="utf-8").write(new)
        if failed:
            print(f"{f}: not wrapped (protected or unsplittable): "
                  + ", ".join(map(str, failed[:30]))
                  + (" ..." if len(failed) > 30 else ""))
    return status


if __name__ == "__main__":
    assert wrap_line("a " * 50) is not None  # self-check: plain text wraps
    assert all(len(l) <= LIMIT for l in wrap_line("word " * 40))
    sys.exit(main(sys.argv[1:]))
