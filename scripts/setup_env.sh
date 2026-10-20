#!/usr/bin/env bash
# One-time environment check for the bile-acid annotation scripts.
# Installs ONLY the packages that are missing, so a second run costs ~1 s and never
# re-downloads anything. Run it once, before the pre-pass:
#
#     bash scripts/setup_env.sh
#
# Exit status is non-zero only if a missing package could not be installed.
set -u

PY="${PYTHON:-python3}"

# pip name -> import name
declare -A PKGS=(
  [pyteomics]=pyteomics
  [massql]=massql
  [pyyaml]=yaml
  [numpy]=numpy
  [pandas]=pandas
  [jinja2]=jinja2
  [matplotlib]=matplotlib
  [rdkit]=rdkit
)

missing=()
for pip_name in "${!PKGS[@]}"; do
  mod="${PKGS[$pip_name]}"
  if ! "$PY" -c "import ${mod}" >/dev/null 2>&1; then
    missing+=("$pip_name")
  fi
done

if [ ${#missing[@]} -eq 0 ]; then
  echo "setup_env: all packages present (pyteomics massql pyyaml numpy pandas jinja2 matplotlib rdkit)"
else
  echo "setup_env: installing missing: ${missing[*]}"
  if ! "$PY" -m pip install --quiet --break-system-packages "${missing[@]}"; then
    echo "setup_env: pip install failed for: ${missing[*]}" >&2
    exit 1
  fi
fi

# lxml speeds up pyteomics' indexed mzML reader; optional, never fatal.
"$PY" -c "import lxml" >/dev/null 2>&1 || \
  "$PY" -m pip install --quiet --break-system-packages lxml >/dev/null 2>&1 || true

# Report which PDF engine render_report.py will use, so a missing one shows up now, not at the end.
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
"$PY" - "$HERE" <<'EOF'
import sys, os
sys.path.insert(0, os.path.join(sys.argv[1], "report_template"))
import render_report
chrome = render_report.find_chrome()
print("setup_env: PDF engine:", chrome or "no Chrome/Chromium found -- WeasyPrint fallback will be tried")
EOF
