#!/usr/bin/env python3
"""Tests for the network path: graphml reading (gnps2_io), the analog table (network_analogs)
and the report-side enforcement (network_check).

The Cytoscape-style fixture copies what a real re-exported GNPS network looks like: SUID node ids
with the GNPS feature id in `name`, `deltamz` / `EdgeScore` / `library_compound_name` attribute
names, and a stored edge delta whose sign disagrees with the node m/z. Run with pytest or directly:
`python3 tests/test_network_analogs.py`.
"""

from __future__ import annotations

import os
import sys
import tempfile

SCRIPTS = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, SCRIPTS)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import delta_lookup
import gnps2_io
import network_analogs
import network_check
import prefill_context

QUERY_MZ = 489.2517          # C24 tri-OH sulfate [M+H]+ ([Notebook p.45])
CHOLIC_MZ = 409.2949         # cholic acid [M+H]+, QUERY - SO3
DEOXY_MZ = 393.3000          # cholic acid - O
CHOLIC_SMILES = ("C[C@H](CCC(=O)O)[C@H]1CC[C@H]2[C@H]3[C@H](O)C[C@@H]4C[C@H](O)CC[C@]4(C)"
                 "[C@H]3C[C@H](O)[C@]12C")


def _write(directory, name, text):
    path = os.path.join(directory, name)
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(text)
    return path


def _cytoscape_graphml(directory, with_mz=True, with_delta=True, best_ion=None):
    keys = [("name", "node", "name", "string"), ("component", "node", "component", "long"),
            ("mz", "node", "mz", "double"), ("rt_min", "node", "rt_min", "double"),
            ("lib", "node", "library_compound_name", "string"), ("smi", "node", "library_SMILES", "string"),
            ("ion", "node", "Best Ion", "string"),
            ("dmz", "edge", "deltamz", "double"), ("score", "edge", "EdgeScore", "double"),
            ("etype", "edge", "EdgeType", "string")]
    nodes = {  # SUID: (feature id, component, m/z, library name, smiles)
        "101": ("1", 5, QUERY_MZ, None, None),
        "102": ("2", 5, CHOLIC_MZ, "Cholic acid", CHOLIC_SMILES),
        "103": ("3", 5, DEOXY_MZ, None, None),
        "201": ("7", 9, 300.1000, "Other", None),
        "202": ("8", 9, 314.1157, None, None),
    }
    # (source, target, stored delta, cosine). 101-102 is stored with the opposite sign on purpose.
    edges = [("101", "102", -79.957, 0.91), ("102", "103", 15.995, 0.88), ("201", "202", -14.016, 0.95)]
    out = ['<?xml version="1.0" encoding="UTF-8"?>', '<graphml xmlns="http://graphml.graphdrawing.org/xmlns">']
    out += [f'  <key id="{i}" for="{f}" attr.name="{n}" attr.type="{t}"/>' for i, f, n, t in keys]
    out.append('  <graph id="G" edgedefault="undirected">')
    for suid, (fid, comp, mz, lib, smi) in nodes.items():
        out.append(f'    <node id="{suid}"><data key="name">{fid}</data><data key="component">{comp}</data>'
                   + (f'<data key="mz">{mz}</data>' if with_mz else "")
                   + '<data key="rt_min">4.5</data>'
                   + (f'<data key="lib">{lib}</data>' if lib else "")
                   + (f'<data key="smi">{smi}</data>' if smi else "")
                   + (f'<data key="ion">{best_ion[suid]}</data>' if best_ion and suid in best_ion else "")
                   + "</node>")
    for src, tgt, dmz, cos in edges:
        out.append(f'    <edge source="{src}" target="{tgt}">'
                   + (f'<data key="dmz">{dmz}</data>' if with_delta else "")
                   + f'<data key="score">{cos}</data><data key="etype">Cosine</data></edge>')
    out += ["  </graph>", "</graphml>"]
    return _write(directory, "cytoscape.graphml", "\n".join(out) + "\n")


def _analogs(tmp, **kwargs):
    path = _cytoscape_graphml(tmp, **kwargs)
    network = gnps2_io.load_graphml(path, focus_ids=["1"])
    return path, network, network_analogs.build_analogs(network, "1")


# ==========================================================================
# Reading the graphml
# ==========================================================================

def test_cytoscape_attribute_names_are_read_and_recorded():
    with tempfile.TemporaryDirectory() as tmp:
        network = gnps2_io.load_graphml(_cytoscape_graphml(tmp))
    used = network.fields_used
    assert used["edge.mass_difference"] == "deltamz" and used["edge.cosine"] == "EdgeScore"
    assert used["node.library_name"] == "library_compound_name" and used["node.library_smiles"] == "library_SMILES"
    assert network.node("102").library_name == "Cholic acid"
    assert network.mass_data == "nodes"


def test_gnps2_attribute_names_still_read():
    import test_dust_gnps2
    with tempfile.TemporaryDirectory() as tmp:
        network = gnps2_io.load_graphml(test_dust_gnps2._graphml_file(tmp))
    assert network.fields_used["edge.mass_difference"] == "mass_difference"
    assert network.fields_used["edge.cosine"] == "cosine_score"


def test_a_feature_id_finds_the_node_keyed_by_suid():
    with tempfile.TemporaryDirectory() as tmp:
        network = gnps2_io.load_graphml(_cytoscape_graphml(tmp))
    assert network.node("1").node_id == "101" and network.node(2).node_id == "102"
    assert network.node("101").node_id == "101"


def test_signed_delta_comes_from_node_mz_and_a_flipped_stored_sign_is_flagged():
    with tempfile.TemporaryDirectory() as tmp:
        network = gnps2_io.load_graphml(_cytoscape_graphml(tmp))
    edge = next(e for n, e in network.neighbors("101") if n.node_id == "102")
    d = network.signed_delta("101", edge)
    assert d["sign"] == "known" and abs(d["delta"] - (QUERY_MZ - CHOLIC_MZ)) < 1e-5
    assert d["delta_attr"] == -79.957 and d["attr_agrees"] and d["attr_sign_flipped"]
    back = network.signed_delta("102", edge)
    assert abs(back["delta"] + d["delta"]) < 1e-9


def test_focus_keeps_the_whole_component_and_drops_the_others():
    with tempfile.TemporaryDirectory() as tmp:
        network = gnps2_io.load_graphml(_cytoscape_graphml(tmp), focus_ids=["1"])
    pairs = {(e.source, e.target) for e in network.edges}
    assert pairs == {("101", "102"), ("102", "103")}            # the 2-hop edge is kept
    assert network.edges_filtered and network.focus_scope == "component"


def test_without_node_mz_a_direct_delta_has_an_unknown_sign():
    with tempfile.TemporaryDirectory() as tmp:
        _, network, analogs = _analogs(tmp, with_mz=False)
    assert network.mass_data == "edges_only" and analogs["computed"]
    direct = [r for r in analogs["rows"] if r["hops"] == 1][0]
    assert direct["delta_sign"] == "unknown" and direct["delta"] == 79.957
    assert any(c["delta_theo"] < 0 for c in direct["candidates"]) and any(c["delta_theo"] > 0 for c in direct["candidates"])
    far = [r for r in analogs["rows"] if r["hops"] == 2][0]
    assert far["delta"] is None and "not computable" in far["delta_source"]


def test_no_mass_data_means_no_analog_table():
    with tempfile.TemporaryDirectory() as tmp:
        _, network, analogs = _analogs(tmp, with_mz=False, with_delta=False)
    assert network.mass_data == "none" and analogs["computed"] is False
    assert "neither node m/z nor edge mass differences" in analogs["reason"]


# ==========================================================================
# The analog table
# ==========================================================================

def test_analog_rows_paths_and_candidates():
    with tempfile.TemporaryDirectory() as tmp:
        _, _, analogs = _analogs(tmp)
    assert analogs["computed"] and analogs["component_size"] == 3
    assert analogs["n_edges_checked"] == 2                         # the other component's edge is not counted
    assert analogs["n_edge_attr_sign_flipped"] == 1 and analogs["n_edge_attr_disagree"] == 0   # 101-102 is stored flipped
    n1, n2 = analogs["rows"]
    assert (n1["id"], n1["node_id"], n1["library_name"]) == ("N1", "102", "Cholic acid")
    assert n1["hops"] == 1 and n1["edge_cosine"] == 0.91
    assert abs(n1["delta"] - 79.9568) < 1e-4 and n1["delta_sign"] == "known"
    assert n1["candidates"][0]["table"] == "bile_acid" and n1["candidates"][0]["formula"] == "+SO3"
    assert n1["implication"].startswith("query = Cholic acid +SO3 (sulfation)")
    assert (n2["id"], n2["node_id"], n2["hops"], n2["path"]) == ("N2", "103", 2, ["101", "102", "103"])
    assert n2["min_cosine"] == 0.88 and abs(n2["delta"] - (QUERY_MZ - DEOXY_MZ)) < 1e-5
    assert n2["hop_candidates"][1]["hop"] == "102->103" and "hydroxylation" in n2["hop_candidates"][1]["candidates"][0]


def test_library_formula_plus_delta_gives_a_candidate_query_formula():
    try:
        import rdkit  # noqa: F401
    except ImportError:
        return
    with tempfile.TemporaryDirectory() as tmp:
        _, _, analogs = _analogs(tmp)
    n1 = analogs["rows"][0]
    assert n1["library_formula"] == "C24H40O5"
    assert {"query_formula": "C24H40O8S", "via": delta_lookup.candidate_label(n1["candidates"][0])} \
        in n1["query_formula_proposals"]


def test_different_ion_forms_are_flagged():
    with tempfile.TemporaryDirectory() as tmp:
        _, _, analogs = _analogs(tmp, best_ion={"101": "[M+Na]+", "102": "[M+H]+"})
    assert "ion forms differ" in analogs["rows"][0]["ion_form_flag"]


def test_markdown_section_lists_rows_and_hops():
    with tempfile.TemporaryDirectory() as tmp:
        _, _, analogs = _analogs(tmp)
    text = "\n".join(network_analogs.markdown_lines(analogs))
    assert "## Network analogs" in text and "| N1 | 102 | Cholic acid |" in text and "↳ 102->103" in text
    assert "deltamz" in text and "2 component edge(s) checked" in text


# ==========================================================================
# Report context: prefill block and render-time enforcement
# ==========================================================================

def _prepass(path, analogs):
    return {"gnps2": {"supplied": True, "inputs": {"network": True},
                      "feature_resolution": {"status": "matched"},
                      "network": {"available": True, "source": path, "analogs": analogs}}}


def _context(tmp):
    path, _, analogs = _analogs(tmp)
    ctx = network_check.context_block(_prepass(path, analogs), prefill_context.TODO)
    ctx["network_analogs"]["reading"] = "N1 (cholic acid) differs from the query by +79.9568, a sulfate."
    ctx["confirmatory_evidence_rows"] = [{"id": "C1", "mz": [339.2682], "calc": [339.2682]}]
    return path, ctx


def test_context_block_locks_rows_and_leaves_a_todo_reading():
    with tempfile.TemporaryDirectory() as tmp:
        path, _, analogs = _analogs(tmp)
        ctx = network_check.context_block(_prepass(path, analogs), prefill_context.TODO)
    block = ctx["network_analogs"]
    assert ctx["network_supplied"] and block["computed"] and block["n_total"] == 2
    assert [r["id"] for r in block["rows"]] == ["N1"]                  # annotated or direct only
    assert set(block["index"]) == {"N1", "N2"} and block["reading"].startswith(prefill_context.TODO)
    assert "node 102" in block["rows"][0]["implication"]


def test_no_graphml_gives_no_block_and_an_unresolved_feature_says_why():
    assert network_check.context_block({"gnps2": {"supplied": False}}, "TODO:") is None
    unresolved = {"gnps2": {"supplied": True, "inputs": {"network": True},
                            "feature_resolution": {"status": "ambiguous", "detail": "2 features"}}}
    block = network_check.context_block(unresolved, "TODO:")["network_analogs"]
    assert block["computed"] is False and "ambiguous" in block["reason"]


def test_validate_accepts_extracted_values_and_cited_ids():
    with tempfile.TemporaryDirectory() as tmp:
        _, ctx = _context(tmp)
    network_check.validate(ctx)


def _refuses(ctx, needle):
    try:
        network_check.validate(ctx)
    except network_check.NetworkContextError as exc:
        assert needle in str(exc), str(exc)
    else:
        raise AssertionError(f"expected a refusal mentioning {needle!r}")


def test_validate_refuses_an_invented_network_number():
    with tempfile.TemporaryDirectory() as tmp:
        _, ctx = _context(tmp)
    ctx["unresolved_aspects"] = [{"title": "Network", "text": "The neighbour differs by +80.0123."}]
    _refuses(ctx, "+80.0123")


def test_validate_refuses_an_unknown_n_id_and_a_missing_block():
    with tempfile.TemporaryDirectory() as tmp:
        _, ctx = _context(tmp)
    ctx["network_analogs"]["reading"] = "N7 is a sulfate."
    _refuses(ctx, "['N7']")
    del ctx["network_analogs"]
    _refuses(ctx, "network_analogs is missing")


def test_validate_refuses_an_edited_row():
    with tempfile.TemporaryDirectory() as tmp:
        _, ctx = _context(tmp)
    ctx["network_analogs"]["rows"][0]["delta"] = "+79.9000"
    _refuses(ctx, "does not match the extracted value")


def test_formula_text_is_not_an_id_and_no_graphml_means_no_id_check():
    with tempfile.TemporaryDirectory() as tmp:
        _, ctx = _context(tmp)
    ctx["skeleton_note"] = "Cargo C4H10N2O and N2O are formulas, not ids."
    network_check.validate(ctx)
    assert network_check.validate({"skeleton_note": "loss of N2 from the cargo"}) is None


def test_recheck_against_the_graphml():
    with tempfile.TemporaryDirectory() as tmp:
        path, ctx = _context(tmp)
        network_check.recheck_graphml(ctx)
        ctx["network_analogs"]["index"]["N1"]["delta"] = 79.9
        try:
            network_check.recheck_graphml(ctx)
        except network_check.NetworkContextError as exc:
            assert "differs from the graphml" in str(exc)
        else:
            raise AssertionError("an edited index entry must be refused")
    try:
        network_check.recheck_graphml(ctx)
    except network_check.NetworkContextError as exc:
        assert "not available" in str(exc)
    else:
        raise AssertionError("a missing graphml must be refused")


def test_annotate_writes_the_analog_table_and_markdown():
    import annotate_spectrum
    import gnps2_context
    import test_dust_gnps2
    with tempfile.TemporaryDirectory() as tmp:
        inputs = gnps2_context.GNPS2Inputs(network=gnps2_io.load_graphml(_cytoscape_graphml(tmp), focus_ids=["1"]),
                                           feature_id=1)
    spectrum = test_dust_gnps2._spectrum({339.2682: 5e4, 321.2577: 5e4, **test_dust_gnps2._ring_peaks(10)},
                                         precursor=QUERY_MZ)
    report = annotate_spectrum.annotate(spectrum, gnps2=inputs)
    network = report["gnps2"]["network"]
    assert network["available"] and network["node"]["node_id"] == "101"
    assert network["analogs"]["rows"][0]["library_name"] == "Cholic acid"
    assert network["neighbours"][0]["delta"] == round(QUERY_MZ - CHOLIC_MZ, 5)
    assert "## Network analogs" in annotate_spectrum.render_markdown(report)


if __name__ == "__main__":
    tests = [(n, f) for n, f in sorted(globals().items()) if n.startswith("test_") and callable(f)]
    failed = 0
    for name, fn in tests:
        try:
            fn(); print(f"PASS  {name}")
        except Exception as exc:  # noqa: BLE001
            failed += 1; print(f"FAIL  {name}: {exc!r}")
    print(f"\n{len(tests) - failed}/{len(tests)} passed")
    raise SystemExit(1 if failed else 0)
