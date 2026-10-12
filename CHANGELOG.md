# Changelog

All notable changes to the bile-acid MS/MS annotation skill are recorded here.
Add an entry under **Unreleased** with every change to the skill, and move those
entries under a dated heading when the branch is merged.

Changes made before this file was created are in the git history.

## Unreleased

### Changed

- `SKILL.md`: replaced the `description` field with the placeholder `test`.
  Claude uses this field to decide when to load the skill, so with the
  placeholder it will rarely be picked up automatically; it can still be
  invoked by name. Restore a full description before merging if the skill
  should trigger on its own. (2026-10-12)

### Added

- `README.md`: top-level overview of the skill, its inputs and output, how it
  works, the repository layout, and how to run and bundle it. (2026-10-12)
- `CHANGELOG.md`: this file. (2026-10-12)
- `CLAUDE.md`: instructions for Claude to update this changelog with every
  change to the skill. (2026-10-12)
