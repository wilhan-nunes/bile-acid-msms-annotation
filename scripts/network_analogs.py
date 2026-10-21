#!/usr/bin/env python3
"""Network analogs: every node in the query's molecular-network component, with the mass
difference read from the graphml and named from the delta tables (SKILL.md, "Network analogs").

    python3 network_analogs.py --graphml network.graphml --feature-id 1234 [--markdown]

annotate_spectrum.py builds the same table inside the pre-pass when --graphml is given
(prepass.json -> gnps2.network.analogs), so on the fast path there is nothing extra to run.

Every number comes from the file:
  * delta = m/z(query node) - m/z(other node), both as written on the graphml nodes. It is never
    summed from rounded edge values and never typed in by hand. The edge's stored delta
    (`mass_difference` / `DeltaMZ` / `deltamz`) is a check only: its sign is not consistent between
    exports, so a disagreement or a flipped sign is counted and reported, not used.
  * When a node has no m/z, a direct edge's |stored delta| is used with sign `unknown` and both
    signs are looked up; a multi-hop delta with an unknown sign is not computed.
  * The path is the shortest one by hops (ties: the highest minimum cosine), and each hop is
    named separately, so a two-step relationship (+O, then +SO3) reads as two steps.

Candidates come from delta_lookup.py (bile-acid layer, [NashDunn2024], [Bittremieux2023]).
A row is a hypothesis about relatedness, never an annotation of the query: hypothesis grade,
capped at `tentative`, and it never raises a tier.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
from collections import Counter
from typing import Optional

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import delta_lookup
import gnps2_io

TIER_CAP = "tentative"
SIGN_CONVENTION = ("Δ = query m/z − node m/z, both read from the graphml nodes (positive: the query is "
                   "heavier). Edge-stored deltas are a check only; their sign is not trusted.")
NOTE = ("Hypotheses about relatedness, not evidence: a neighbour's library name is not an annotation of "
        "the query, and no row raises a tier (cap tentative).")
_FORMULA_ATOM_RE = re.compile(r"([A-Z][a-z]?)(\d*)")


# ---------------------------------------------------------------------------- formulas

def _smiles_formula(smiles: Optional[str]) -> Optional[str]:
    if not smiles:
        return None
    try:
        from rdkit import Chem, RDLogger
        from rdkit.Chem.rdMolDescriptors import CalcMolFormula
    except ImportError:
        return None
    RDLogger.DisableLog("rdApp.*")
    mol = Chem.MolFromSmiles(smiles)
    return CalcMolFormula(mol) if mol is not None else None


def _apply_change(formula: str, change: str) -> Optional[str]:
    """'C24H40O5' + '+SO3' -> 'C24H40O8S'; None when the change removes atoms the formula lacks."""
    if not formula or not change or re.search(r"[+-]\d", formula):
        return None
    counts = Counter()
    for el, n in _FORMULA_ATOM_RE.findall(formula):
        counts[el] += int(n) if n else 1
    for sign, body in re.findall(r"([+-])\s*((?:[A-Z][a-z]?\d*)+)", change):
        for el, n in _FORMULA_ATOM_RE.findall(body):
            counts[el] += (int(n) if n else 1) * (1 if sign == "+" else -1)
    if any(v < 0 for v in counts.values()):
        return None
    order = ["C", "H"] + sorted(el for el in counts if el not in ("C", "H"))
    return "".join(f"{el}{counts[el] if counts[el] != 1 else ''}" for el in order if counts.get(el))


# ---------------------------------------------------------------------------- paths

def _shortest_paths(network: gnps2_io.Network, start: str) -> dict:
    """node id -> (hops, min cosine along the path, path [start ... node], [edges]).

    Breadth-first; among equally short paths the one with the highest minimum cosine wins,
    then the lexically smallest path (deterministic)."""
    best = {start: (0, None, [start], [])}
    frontier = [start]
    while frontier:
        nxt = {}
        for node_id in frontier:
            hops, min_cos, path, edges = best[node_id]
            for neighbour, edge in network.neighbors(node_id):
                other = neighbour.node_id
                if other in best:
                    continue
                cos = edge.cosine if edge.cosine is not None else 0.0
                cand = (hops + 1, cos if min_cos is None else min(min_cos, cos), path + [other], edges + [edge])
                cur = nxt.get(other)
                if cur is None or cand[1] > cur[1] or (cand[1] == cur[1] and cand[2] < cur[2]):
                    nxt[other] = cand
        for other, cand in nxt.items():
            best[other] = cand
        frontier = sorted(nxt)
    return best


# ---------------------------------------------------------------------------- the table

def _label(c: dict) -> str:
    return delta_lookup.candidate_label(c)


def _ion_flag(query_form: Optional[str], node_form: Optional[str]) -> Optional[str]:
    if query_form and node_form and query_form != node_form:
        return (f"ion forms differ (query {query_form}, node {node_form}): the Δ may be an ion-form "
                "difference rather than a structural one")
    return None


def build_analogs(network: gnps2_io.Network, query_id, query_ion_form: Optional[str] = None,
                  tol_da: float = delta_lookup.TOL_DA, max_candidates: int = 5) -> dict:
    """The analog table for one query node. `query_id` may be a node id or a feature id."""
    base = {"computed": False, "source": network.source, "fields_used": network.fields_used,
            "mass_data": network.mass_data, "sign_convention": SIGN_CONVENTION, "note": NOTE,
            "tier_cap": TIER_CAP, "tolerance_da": tol_da,
            "delta_sources": delta_lookup.sources_available()}
    query = network.node(query_id)
    if query is None:
        return {**base, "reason": f"node {query_id} is not in the network"}
    if network.mass_data == "none":
        return {**base, "reason": ("the graphml carries neither node m/z nor edge mass differences "
                                   f"(attributes read: {sorted(network.fields_used.values()) or 'none'}); "
                                   "no network delta can be stated")}
    query_form = query.best_ion or query_ion_form
    paths = _shortest_paths(network, query.node_id)
    # How far the file's stored deltas can be trusted, over every edge of the component: magnitude
    # against the node m/z, and sign against m/z(source) - m/z(target).
    n_disagree = n_flipped = n_checked = 0
    for edge in network.edges:
        if edge.source in paths and edge.target in paths:
            check = network.signed_delta(edge.source, edge)
            if "attr_agrees" in check:
                n_checked += 1
                n_disagree += not check["attr_agrees"]
                n_flipped += bool(check["attr_sign_flipped"])
    rows = []
    for node_id, (hops, min_cos, path, _edges) in paths.items():
        if node_id == query.node_id:
            continue
        node = network.nodes[node_id]
        path_hops = []
        for a, b in zip(path, path[1:]):
            edge = next(e for n, e in network.neighbors(a) if n.node_id == b)
            hop = network.signed_delta(a, edge)
            hop["cosine"] = edge.cosine
            hop["edge_type"] = edge.edge_type
            path_hops.append(hop)

        if query.mz is not None and node.mz is not None:
            delta, sign = round(query.mz - node.mz, 5), "known"
            delta_source = "node m/z"
        elif hops == 1 and path_hops[0]["delta"] is not None:
            delta, sign = path_hops[0]["delta"], "unknown"
            delta_source = path_hops[0]["source"]
        else:
            delta, sign, delta_source = None, "unknown", "not computable: node m/z missing on the path"

        ref_mz = max(m for m in (query.mz, node.mz) if m is not None) if (query.mz or node.mz) else None
        cands = []
        if delta is not None:
            for value in ([delta] if sign == "known" else [delta, -delta]):
                cands += delta_lookup.lookup(value, tol_da, ref_mz=ref_mz)
        top = delta_lookup.top_candidates(cands, limit=max_candidates)

        lib_formula = _smiles_formula(node.library_smiles)
        proposals = []
        if lib_formula and sign == "known":
            for c in top:
                change = c["formula"].split(" (")[0] if c["formula"] else ""
                query_formula = _apply_change(lib_formula, change) if change else None
                if query_formula:
                    proposals.append({"query_formula": query_formula, "via": _label(c)})

        hop_names = []
        if hops > 1:
            for hop in path_hops:
                if hop["delta"] is None:
                    hop_names.append({"hop": f"{hop['from']}->{hop['to']}", "delta": None, "candidates": []})
                    continue
                values = [hop["delta"]] if hop["sign"] == "known" else [hop["delta"], -hop["delta"]]
                hop_c = []
                for v in values:
                    hop_c += delta_lookup.lookup(v, tol_da)
                hop_names.append({"hop": f"{hop['from']}->{hop['to']}", "delta": hop["delta"],
                                  "sign": hop["sign"],
                                  "candidates": [_label(c) for c in delta_lookup.top_candidates(hop_c, 1, 2)]})

        rows.append({
            "node_id": node_id, "feature_keys": list(node.feature_keys), "mz": node.mz, "rt_min": node.rt_min,
            "best_ion": node.best_ion, "library_name": node.library_name, "library_adduct": node.library_adduct,
            "library_smiles": node.library_smiles, "library_score": node.library_score,
            "library_formula": lib_formula, "hops": hops, "path": path,
            "edge_cosine": path_hops[0]["cosine"] if hops == 1 else None,
            "min_cosine": min_cos, "delta": delta, "delta_sign": sign, "delta_source": delta_source,
            "best_err_ppm": top[0]["err_ppm"] if top else None,
            "path_hops": path_hops, "hop_candidates": hop_names,
            "candidates": top, "n_candidates": len(cands),
            "candidate_labels": [_label(c) for c in top],
            "query_formula_proposals": proposals,
            "ion_form_flag": _ion_flag(query_form, node.best_ion or node.library_adduct),
            "implication": _implication(node, delta, sign, top, hops),
        })

    rows.sort(key=lambda r: (r["library_name"] is None, r["hops"], -(r["min_cosine"] or 0.0), r["node_id"]))
    for i, row in enumerate(rows, 1):
        row["id"] = f"N{i}"
    return {**base, "computed": True,
            "query": {"node_id": query.node_id, "feature_keys": list(query.feature_keys), "mz": query.mz,
                      "rt_min": query.rt_min, "best_ion": query.best_ion, "ion_form_used": query_form,
                      "library_name": query.library_name},
            "component_size": len(paths), "n_direct_neighbours": sum(1 for r in rows if r["hops"] == 1),
            "n_library_annotated": sum(1 for r in rows if r["library_name"]),
            "n_edges_checked": n_checked, "n_edge_attr_disagree": n_disagree,
            "n_edge_attr_sign_flipped": n_flipped,
            "edges_scope": network.focus_scope or "all edges", "rows": rows}


def _implication(node, delta, sign, top, hops) -> str:
    who = node.library_name or f"unannotated node {node.node_id}"
    if delta is None:
        return f"no Δ can be stated for {who}: node m/z missing on the path"
    via = f" ({hops} hops)" if hops > 1 else ""
    if not top:
        return (f"query vs {who}{via}: Δ {delta:+.4f} matches no table entry; any formula arithmetic is a "
                "labelled hypothesis")
    best = top[0]
    unknown = " (sign unknown: node m/z missing)" if sign != "known" else ""
    if not best["formula"] and best["status"] == "none":
        return (f"query vs {who}{via}: Δ {delta:+.4f}{unknown} is a frequent suspect delta (count {best['count']}) "
                "with no known rationale [Bittremieux2023] — hypothesis")
    change = best["formula"].split(" (")[0] if best["formula"] else f"{delta:+.4f}"
    return f"query = {who} {change} ({best['rationale'].split(' || ')[0]}){via}{unknown} — hypothesis"


def _cell(text) -> str:
    return str(text).replace("|", "\\|")


def markdown_lines(analogs: dict, limit: int = 40) -> list:
    """The prepass.md 'Network analogs' section."""
    lines = ["## Network analogs (graphml; hypotheses, cap tentative)", ""]
    if not analogs.get("computed"):
        return lines + [f"- Not computed: {analogs.get('reason')}", ""]
    q = analogs["query"]
    lines += [f"- Query node {q['node_id']} (m/z {q['mz']}, ion form {q['ion_form_used'] or '—'}); component of "
              f"{analogs['component_size']} node(s): {analogs['n_direct_neighbours']} direct neighbour(s), "
              f"{analogs['n_library_annotated']} library-annotated.",
              f"- {analogs['sign_convention']}",
              f"- Graphml fields read: " + ", ".join(f"{k}←{v}" for k, v in sorted(analogs["fields_used"].items())),
              f"- Edge-stored deltas, {analogs['n_edges_checked']} component edge(s) checked: "
              f"{analogs['n_edge_attr_disagree']} disagree in magnitude with the node m/z, "
              f"{analogs['n_edge_attr_sign_flipped']} have the opposite sign to m/z(source) − m/z(target) "
              "(node m/z used throughout).",
              f"- {analogs['note']}", "",
              "| id | node | library name | m/z | hops (path) | cosine | Δ (Da) | candidates | implication |",
              "|---|---|---|---:|---|---:|---:|---|---|"]
    for row in analogs["rows"][:limit]:
        cos = row["edge_cosine"] if row["hops"] == 1 else row["min_cosine"]
        path = " → ".join(row["path"][1:-1])
        hops = f"{row['hops']}" + (f" (via {path})" if path else "")
        delta = "—" if row["delta"] is None else f"{row['delta']:+.4f}" + ("?" if row["delta_sign"] != "known" else "")
        lines.append(f"| {row['id']} | {row['node_id']} | {_cell(row['library_name'] or '—')} | {row['mz']} | {hops} | "
                     f"{'—' if cos is None else f'{cos:.3f}'} | {delta} | "
                     f"{_cell('; '.join(row['candidate_labels']) or 'no table entry')} | {_cell(row['implication'])} |")
        for hop in row["hop_candidates"]:
            d = "—" if hop["delta"] is None else f"{hop['delta']:+.4f}"
            lines.append(f"|  | ↳ {hop['hop']} |  |  |  |  | {d} | {_cell('; '.join(hop['candidates']) or 'no table entry')} |  |")
        if row["ion_form_flag"]:
            lines.append(f"|  | ↳ {row['ion_form_flag']} |  |  |  |  |  |  |  |")
    if len(analogs["rows"]) > limit:
        lines.append(f"\n- … {len(analogs['rows']) - limit} more row(s) in prepass.json (gnps2.network.analogs).")
    lines.append("")
    return lines


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--graphml", required=True)
    p.add_argument("--feature-id", required=True, help="the query's node id or GNPS feature id")
    p.add_argument("--ion-form", help="the query's ion form, when the graphml node has no 'Best Ion'")
    p.add_argument("--tol", type=float, default=delta_lookup.TOL_DA)
    p.add_argument("--markdown", action="store_true")
    args = p.parse_args(argv)
    try:
        network = gnps2_io.load_graphml(args.graphml, focus_ids=[args.feature_id])
    except gnps2_io.InputFormatError as exc:
        print(str(exc), file=sys.stderr)
        return 2
    analogs = build_analogs(network, args.feature_id, args.ion_form, args.tol)
    if args.markdown:
        print("\n".join(markdown_lines(analogs)))
    else:
        print(json.dumps(analogs, indent=2, default=str))
    return 0 if analogs["computed"] else 1


if __name__ == "__main__":
    sys.exit(main())
