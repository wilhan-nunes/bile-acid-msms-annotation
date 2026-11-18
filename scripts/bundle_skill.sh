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
                "scripts/delta_lookup.py" \
                "scripts/network_analogs.py" \
                "scripts/network_check.py" \
                "references/bile_acid_deltas.tsv" \
                "references/suspect_library_deltas/delta_masses.tsv" \
                "references/suspect_library_deltas/curated_modifications.tsv" \
                "references/dust_region_rules.md" \
                "references/specialist_quotes.json" \
                "scripts/specialist_quotes.py" \
                "scripts/final_structures.py" \
                "scripts/metabolite_annotation_cleanup/annotation_rules.py" \
                "scripts/metabolite_annotation_cleanup/pubchem_enrich.py" \
                "SKILL.md"; do
  if [ ! -f "$SKILL_DIR/$required" ]; then
    echo "ERROR: missing required file $required" >&2
    exit 1
  fi
done

# Claude rejects uploads whose SKILL.md description exceeds 1024 characters.
desc_len="$(python3 -c 'import re,sys; m=re.search(r"^description:\s*(.*)$", open(sys.argv[1], encoding="utf-8").read(), re.M); print(len(m.group(1)) if m else -1)' "$SKILL_DIR/SKILL.md")"
if [ "$desc_len" -lt 0 ] || [ "$desc_len" -gt 1024 ]; then
  echo "ERROR: SKILL.md description is $desc_len characters (missing, or over the 1024 limit)" >&2
  exit 1
fi

echo "Running tests before bundling..."
for suite in test_all.py test_report.py test_dust_gnps2.py test_quotes.py test_final_structures.py \
             test_delta_lookup.py test_network_analogs.py; do
  if log="$(python3 "$SCRIPTS_DIR/tests/$suite" 2>&1)"; then
    echo "  $suite passed"
  else
    echo "  $suite FAILED - fix before distributing" >&2
    grep -E "FAIL|Error|Traceback" <<<"$log" | head -20 >&2 || true
    exit 1
  fi
done

# Papers/ and the prompt/notes files are source material, not read at runtime; temp/ and
# test_reports/ are local scratch (both gitignored). .claude/ holds local Claude Code settings
# and agent worktrees; session-exports/ holds local session transcripts.
rm -f "$OUT"
( cd "$SKILLS_PARENT" && zip -r -q "$OUT" "$SKILL_NAME" \
    -x "*/.git/*" "*/__pycache__/*" "*.pyc" "*/.DS_Store" "*.zip" "*.skill" \
       "$SKILL_NAME/Papers/*" "$SKILL_NAME/prompt_for_*.md" "$SKILL_NAME/references_update.txt" \
       "$SKILL_NAME/temp/*" "$SKILL_NAME/test_reports/*" \
       "$SKILL_NAME/.claude/*" "$SKILL_NAME/session-exports/*" )

echo "Wrote $OUT"
unzip -l "$OUT" | tail -1
