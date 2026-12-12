---
description: Python environments, uv, Ruff, ty, tests, and library choices
globs: "**/*.py,**/pyproject.toml,**/uv.lock"
alwaysApply: false
paths:
  - "**/*.py"
  - "**/pyproject.toml"
  - "**/uv.lock"
---
# Python

Use Python when appropriate. Do not duplicate an established R API without need.

## Toolchain (default for new work)

Follow the repo if it already chose tools. Otherwise:

- **`uv`**: venvs, lockfiles, `uv run` — not ad-hoc `pip install` in reproducible
  pipelines.
- **Ruff**: format and lint (`ruff check --fix`, `ruff format`).
- **`ty`**: static checking when the repo uses it.
- Configure in **`pyproject.toml`**, not editor-only rules.

Do not mix Conda/Poetry/pip/uv without a documented reason.

## Libraries (smallest fit)

- **NumPy** — arrays and numerical kernels.
- **pandas** — ordinary tabular work.
- **Polars** — large data or lazy pipelines only; do not rewrite working pandas
  for fashion.
- **Pydantic v2** — validated configs and payloads.
- **Typer** + **Rich** — CLIs and structured terminal output.
- **Textual** — full-screen TUI only when needed.
- **`httpx`** — HTTP with explicit timeouts (not new `requests` code).

Match the repository's typing and test conventions.

## Tests

Follow the repository when it already has a layout. Otherwise, for an
installable package:

`behavior-python.md` is one file at the project root. Subpackages are
allowed, so each group of sections is headed by the module path
(`# \`pkg/sub/mod.py\``). Write or update that file before tests. Do not
write tests in that step. A row inferred only from the implementation is
marked `NEEDS REVIEW` and is not tested until the user accepts it. Expected
values come from the reviewed table.

Tests live in `tests/test_<module>.py`, mirroring the package layout.

- pytest: arrange, act, assert, in that order.
- One behaviour per test. Name it `test_<unit>_<condition>_<expected>`.
- `@pytest.mark.parametrize` for table-driven cases, not a loop.
- Assert the exact value from the table. `pytest.raises(..., match=)` is
  anchored at both ends. Escape messages that contain regex metacharacters.
- Boundaries are concrete rows on both sides of the threshold (9, 10 and 11).
- Mock only clocks, randomness, network, subprocesses, and slow or
  destructive operations. Never mock the module under test. Use `tmp_path`
  for files.
- Do not pin the tutorial versions of pytest, pytest-cov, coverage or mutmut.
  Use the versions the repository already chose.

### Coverage gate

A suite for one module is finished when this passes and branch coverage of
that module is at least 90%. Report the number.

```bash
uv run pytest --cov=<module> --cov-branch --cov-report=term-missing
```

Use the repository's existing pytest and coverage settings. Add
`--cov-fail-under=90` only to a coverage job the repository already has. A
one-line change still follows `ponytail`.

### Mutation testing

`mutmut` runs only when the user asks, and only in an installable module or
tool (`pyproject.toml` and an importable package). Loose scripts do not
qualify. Do not add `mutmut` to the dev group until the user asks.

One module per interactive session:

```bash
uv run mutmut run "<module>*"
uv run mutmut results
```

The whole-package run, when the user asks for it, is a GitHub Actions
workflow with `on.schedule.cron: "0 0 1 * *"` (00:00 UTC on the first day of
each month). Not on every push or pull request. For each survivor:
strengthen the test when a table row already covers that behaviour;
otherwise add a `NEEDS REVIEW` row and do not write the test yet; report an
equivalent mutant instead of testing it. A `# pragma: no mutate` comment
skips every mutation on that line, so confirm the other mutants on the line
are already killed before adding it.
