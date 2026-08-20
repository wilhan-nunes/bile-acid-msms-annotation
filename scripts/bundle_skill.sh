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
                "SKILL.md"; do
  if [ ! -f "$SKILL_DIR/$required" ]; then
    echo "ERROR: missing required file $required" >&2
    exit 1
  fi
done

echo "Running tests before bundling..."
python3 "$SCRIPTS_DIR/tests/test_all.py" >/dev/null 2>&1 \
  && echo "  tests passed" \
  || { echo "  TESTS FAILED - fix before distributing" >&2; exit 1; }

rm -f "$OUT"
( cd "$SKILLS_PARENT" && zip -r -q "$OUT" "$SKILL_NAME" \
    -x "*/.git/*" "*/__pycache__/*" "*.pyc" "*/.DS_Store" "*.zip" "*.skill" )

echo "Wrote $OUT"
unzip -l "$OUT" | tail -1
