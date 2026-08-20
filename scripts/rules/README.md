# Rule files — the source of truth

These two files **are** the rules the skill executes. There is no other copy;
`query_catalog.resolve_rule_file()` reads only from this directory.

| File | Loaded by | Contents |
|---|---|---|
| `massql_queries.yaml` | `load_isomer_queries()` | 25 stage1 / stage2 / isomer-discriminating queries (C24 mono/di/trihydroxy) |
| `BA track sheet - PostMN MassQL table.tsv` | `load_core_screen_queries()` | 25 core-class screening queries (C23/C24/C27/aceto/C24-alkylamine/C28-alcohol) |

Edit them here to change the skill's behaviour — no code change is needed. The
classification hierarchy lives one level up in `../bile_acid_tree.yaml`; every
node name there must match a query key in `massql_queries.yaml`, which
`tests/test_all.py::test_every_tree_node_has_a_query` enforces.

Both files were originally kept at the top level of the `ba-agent` repository
(`massql_queries/massql_queries.yaml` and `BA track sheet - PostMN MassQL
table.tsv`) and were moved here on 2026-08-20 so the skill is self-contained and
has exactly one source of truth. `references/citations.md` and
`references/carbon_count_massql_table.md` still cite the track sheet under its
original repo-root location as **[TrackSheet]** — same file, new home.

After editing, re-run the tests and rebuild the bundle:

```bash
python3 ../tests/test_all.py
../bundle_skill.sh
```
