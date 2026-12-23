#!/usr/bin/env bash
# Local bibliography check. The checker lives in the user install
# (~/.local/share/curate_bibliography); GitHub Actions skips this hook.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
CHECK="${CURATE_BIBLIOGRAPHY_HOME:-${HOME}/.local/share/curate_bibliography}/check_bibliography.py"
if [[ ! -f "${CHECK}" ]]; then
  echo "check_bibliography.py is not installed at ${CHECK}." >&2
  echo "Run agent-sync install-user, then retry." >&2
  exit 1
fi
exec python3 "${CHECK}" --root "${ROOT}" "$@"
