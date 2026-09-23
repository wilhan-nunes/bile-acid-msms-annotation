#!/usr/bin/env bash
# Bundle the bile-acid-msms-annotation skill into a distributable zip.
#
#   ./scripts/bundle_skill.sh [output.zip]
#
# The skill owns its rules (scripts/rules/), so there is nothing to sync -- this
# just runs the tests and zips the skill, excluding .git, __pycache__ and any
# previous bundle.

set -euo pipefail

SCRIPTS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SKILL_DIR="$(dirname "$SCRIPTS_DIR")"
SKILL_NAME="$(basename "$SKILL_DIR")"
SKILLS_PARENT="$(dirname "$SKILL_DIR")"

OUT="${1:-$SKILLS_PARENT/$SKILL_NAME.zip}"
case "$OUT" in
  /*) ;;
  *) OUT="$PWD/$OUT" ;;
esac

for required in "scripts/rules/massql_queries.yaml" \
                "scripts/rules/BA track sheet - PostMN MassQL table.tsv" \
                "scripts/bile_acid_tree.yaml" \
                "assets/ac5c05677_si_002.xlsx" \
                "assets/structures.pdf" \
                "scripts/report_template/report_template.html" \
                "scripts/report_template/render_report.py" \
                "scripts/report_template/spectrum_palette.json" \
                "scripts/dust_region.py" \
                "scripts/adduct_context.py" \
                "scripts/verdict.py" \
                "scripts/gnps2_io.py" \
                "scripts/gnps2_context.py" \
                "references/dust_region_rules.md" \
                "SKILL.md"; do
  if [ ! -f "$SKILL_DIR/$required" ]; then
    echo "ERROR: missing required file $required" >&2
    exit 1
  fi
done

echo "Running tests before bundling..."
for suite in test_all.py test_report.py test_dust_gnps2.py; do
  python3 "$SCRIPTS_DIR/tests/$suite" >/dev/null 2>&1 \
    && echo "  $suite passed" \
    || { echo "  $suite FAILED - fix before distributing" >&2; exit 1; }
done

rm -f "$OUT"
( cd "$SKILLS_PARENT" && zip -r -q "$OUT" "$SKILL_NAME" \
    -x "*/.git/*" "*/__pycache__/*" "*.pyc" "*/.DS_Store" "*.zip" "*.skill" )

echo "Wrote $OUT"
unzip -l "$OUT" | tail -1
