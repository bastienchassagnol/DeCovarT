#!/usr/bin/env bash
# Run {precommit} exported hooks with system R (no renv). See AGENTS.md.
set -euo pipefail
hook="$1"
shift
hook_path="$(Rscript -e "cat(system.file('hooks/exported', paste0('${hook}', '.R'), package = 'precommit'))")"
if [[ -z "${hook_path}" || ! -f "${hook_path}" ]]; then
  echo "precommit hook '${hook}' not found; install.packages('precommit')" >&2
  exit 1
fi
exec Rscript "${hook_path}" "$@"
