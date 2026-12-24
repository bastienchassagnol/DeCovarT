#!/usr/bin/env bash
# compress_pdf.sh FILE.pdf: for a PDF too large for GitHub. The original goes to
# FILE_large.pdf, tracked with DVC; FILE.pdf becomes a version at 200 dpi, for
# Git. Compare a page of both before committing.
set -euo pipefail
file=$1
large=${file%.pdf}_large.pdf
[ -s "$file" ] && [ "$file" != "$large" ] || { echo "no such PDF: $file"; exit 1; }
pages() { pdfinfo "$1" | awk '/^Pages/ {print $2}'; }
gs -q -dNOPAUSE -dBATCH -sDEVICE=pdfimage24 -r600 -dDownScaleFactor=3 \
  -o "$file.tmp" "$file"
[ "$(pages "$file.tmp")" = "$(pages "$file")" ] || { echo "pages lost"; exit 1; }
mv -- "$file" "$large"
mv -- "$file.tmp" "$file"
dvc add "$large"
