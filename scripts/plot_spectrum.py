#!/usr/bin/env python3
"""Section 2 figure: the target MS2 as two stacked, full-width panels in one PNG.

    python3 plot_spectrum.py --context out/context_5499.json --evidence out/evidence_roles.json \
        --out out/spectrum_5499.png [--zoom 95 345]

Top panel: full range (lowest peak to precursor + ~20), relative intensity 0-130 %.
Bottom panel: the dust region and core pair, m/z LO-HI on its own y scale
(default LO = 95, HI = upper core-pair ion + 8; m/z 350 if no core ion is highlighted).

--evidence maps ion m/z -> palette role. It may be
  * the pre-pass JSON (annotate_spectrum.py --json-out): the core pair, the passed isomer-query
    ions of the matched category and the base peak are highlighted -- use this on the fast path;
  * a report context (ctx_prefill.json / the final context): every m/z in its
    confirmatory_evidence_rows is highlighted with that row's role (first row wins; rows with
    "in_figure": false are skipped) -- re-run with it once you have added rows;
  * a plain {"339.2675": "core", ...} object.
Colors come only from report_template/spectrum_palette.json: an ion takes its role's color,
an unassigned peak takes `unassigned_peak_color`.

Also writes <out>.json (the labels drawn, colors used, caption) next to the PNG and prints
the caption to paste into `spectrum_caption`.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import context_cache

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_PALETTE = os.path.join(HERE, "report_template", "spectrum_palette.json")
MATCH_DA = 0.01            # an evidence m/z is matched to the nearest peak within this
LABEL_MIN_PCT = 3.0        # label highlighted ions at >= 3 % of base (core / base peak always)
FIGSIZE, DPI = (14, 11), 160
LABEL_FONT_PT = 9


def load_palette(path: str = DEFAULT_PALETTE) -> dict:
    with open(path, "r", encoding="utf-8") as handle:
        return json.load(handle)


def _floats(value) -> list:
    if isinstance(value, (list, tuple)):
        return [x for v in value for x in _floats(v)]
    if isinstance(value, (int, float)):
        return [float(value)]
    return [float(x) for x in re.findall(r"\d{2,4}\.\d{2,}", str(value))]


def load_evidence(path: str) -> dict:
    """m/z (float) -> role, from a plain mapping or a report context's confirmatory rows."""
    with open(path, "r", encoding="utf-8") as handle:
        data = json.load(handle)
    mapping = {}
    if isinstance(data, dict) and "core_class_screen" in data:
        import prefill_context  # a pre-pass JSON: the ions the pre-pass itself used

        return prefill_context.mechanical_roles(data)
    if isinstance(data, dict) and "confirmatory_evidence_rows" in data:
        rows = data["confirmatory_evidence_rows"]
        if isinstance(rows, str):
            return mapping
        for row in rows:
            if row.get("in_figure") is False or "(neutral)" in str(row.get("mz", "")):
                continue  # dust count, ion form, precursor arithmetic: not single peaks
            for mz in _floats(row.get("mz")):
                mapping.setdefault(round(mz, 4), row["role"])
    else:
        for key, role in data.items():
            if not key.startswith("_"):
                mapping[round(float(key), 4)] = role
    return mapping


def load_core_pair(path: str) -> list:
    """The dehydrated-core pair the zoom is anchored on: the core-class hit's two ions (pre-pass
    JSON) or the first `core` row that lists two ions (report context). [] if there is none."""
    with open(path, "r", encoding="utf-8") as handle:
        data = json.load(handle)
    if isinstance(data, dict) and "core_class_screen" in data:
        for name in data["core_class_screen"]["hits"]:
            return [c["matched_mz"][0] for c in data["core_class_screen"]["results"][name]["conditions"]
                    if c.get("matched_mz")]
        return []
    rows = data.get("confirmatory_evidence_rows") if isinstance(data, dict) else None
    for row in rows if isinstance(rows, list) else []:
        values = _floats(row.get("mz"))
        if row.get("role") == "core" and len(values) == 2:
            return values
    return []


def assign_roles(mz: np.ndarray, evidence: dict) -> dict:
    """peak index -> role, matching each evidence m/z to its nearest peak within MATCH_DA."""
    roles = {}
    for ev_mz, role in evidence.items():
        if mz.size == 0:
            break
        idx = int(np.argmin(np.abs(mz - ev_mz)))
        if abs(mz[idx] - ev_mz) <= MATCH_DA and idx not in roles:
            roles[idx] = role
    return roles


def ion_form_text(meta: dict) -> tuple[str, str]:
    ion = meta.get("ion_form") or {}
    if ion.get("available") and ion.get("best"):
        return ion["best"]["adduct"], "measured"
    if meta["xic_basis"]["source"].startswith("Step 0"):
        return meta["xic_basis"]["adduct"], "Step 0 screen, tentative"
    return meta["xic_basis"]["adduct"], "assumed"


def default_zoom(mz: np.ndarray, roles: dict, core_pair=None) -> tuple[float, float]:
    """LO = 95, HI = upper core-pair ion + 8 (rounded). Without a known pair, the highest core-role
    ion stands in; with no core ion at all, 350."""
    core = list(core_pair or []) or [mz[i] for i, r in roles.items() if r == "core"]
    return 95.0, float(round(max(core) + 8.0)) if core else 350.0


def rt_text(target: dict) -> str:
    rt = target.get("rt_seconds")
    return f"RT {rt / 60.0:.2f} min" if rt is not None else "RT not recorded"


def caption_text(meta: dict, zoom: tuple) -> str:
    adduct, how = ion_form_text(meta)
    t = meta["target"]
    return (f"Scan {t['scan']} ({rt_text(t)}, precursor {t['precursor_mz']:.4f} {adduct}). "
            f"Top: full range. Bottom: m/z {zoom[0]:g}–{zoom[1]:g} on its own scale, where the cargo ions "
            "and the ring-derived “dust” sit. Colors follow the shared palette; gray stems are "
            "unassigned peaks.")


def _spread(xs: list, min_sep: float) -> list:
    """Nudge sorted label x positions apart by at least min_sep, keeping each group centred."""
    if not xs:
        return []
    groups = [[xs[0]]]
    for x in xs[1:]:
        groups.append([x])
        while len(groups) > 1:
            a, b = groups[-2], groups[-1]
            a_end = np.mean(a) + (len(a) - 1) * min_sep / 2
            b_start = np.mean(b) - (len(b) - 1) * min_sep / 2
            if b_start - a_end < min_sep:
                groups[-2:] = [a + b]
            else:
                break
    out = []
    for g in groups:
        centre = np.mean(g)
        start = centre - (len(g) - 1) * min_sep / 2
        out += [start + k * min_sep for k in range(len(g))]
    return out


def _draw_panel(ax, mz, rel, roles, palette, labelled, x_range, y_top, title, fig_px_width):
    unassigned = palette["unassigned_peak_color"]
    role_colors = {r: spec["color"] for r, spec in palette["roles"].items()}
    in_x = (mz >= x_range[0]) & (mz <= x_range[1])
    for i in np.nonzero(in_x)[0]:
        if i not in roles:
            ax.vlines(mz[i], 0, rel[i], color=unassigned, linewidth=0.9, zorder=1)
    for i, role in roles.items():
        if in_x[i]:
            ax.vlines(mz[i], 0, rel[i], color=role_colors[role], linewidth=1.8, zorder=2)

    lab = sorted((i for i in labelled if in_x[i]), key=lambda i: mz[i])
    if lab:
        span = x_range[1] - x_range[0]
        min_sep = span * (LABEL_FONT_PT * DPI / 72 * 1.25) / (fig_px_width * 0.9)
        xs = _spread([float(mz[i]) for i in lab], min_sep)
        pad = 0.012 * y_top
        for i, x in zip(lab, xs):
            color = role_colors[roles[i]]
            y = rel[i] + pad   # just above the stem; the y headroom (130 % / 1.3x) leaves room
            if abs(x - mz[i]) > 1e-9:
                ax.plot([mz[i], x], [rel[i] + pad * 0.2, y], color=color, linewidth=0.5, zorder=3)
            ax.text(x, y, f"{mz[i]:.4f}", rotation=90, ha="center", va="bottom", color=color,
                    fontsize=LABEL_FONT_PT, zorder=4)
    ax.set_xlim(*x_range)
    ax.set_ylim(0, y_top)
    ax.set_title(title, fontsize=12, loc="left")
    ax.set_ylabel("Relative intensity (%)")
    ax.spines[["top", "right"]].set_visible(False)


def plot(cache, evidence: dict, out_png: str, zoom=None, palette_path: str = DEFAULT_PALETTE,
         core_pair=None) -> dict:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    palette = load_palette(palette_path)
    unknown = sorted({r for r in evidence.values() if r not in palette["roles"]})
    if unknown:
        raise ValueError(f"unknown palette role(s) {unknown}; roles are {sorted(palette['roles'])}")
    meta = cache.meta
    spec = cache.target
    mz, inten = spec.mz, spec.intensity
    rel = 100.0 * inten / inten.max() if inten.size else inten
    roles = assign_roles(mz, evidence)
    base_idx = int(np.argmax(inten)) if inten.size else None
    labelled = {i for i, r in roles.items()
                if rel[i] >= LABEL_MIN_PCT or r in ("core", "base_peak") or i == base_idx}
    zoom = tuple(zoom) if zoom else default_zoom(mz, roles, core_pair)
    adduct, how = ion_form_text(meta)
    precursor = meta["target"]["precursor_mz"]

    fig, (top, bottom) = plt.subplots(2, 1, figsize=FIGSIZE, dpi=DPI)
    width_px = FIGSIZE[0] * DPI
    x_full = (float(mz.min()) - 5 if mz.size else 50.0, precursor + 20)
    _draw_panel(top, mz, rel, roles, palette, labelled, x_full, 130.0,
                f"Scan {meta['scan']}, {rt_text(meta['target'])} — full range, precursor {precursor:.4f} {adduct} ({how})",
                width_px)
    struct = palette["roles"]["structure"]["color"]
    top.axvline(precursor, color=struct, linestyle=":", linewidth=1.2, zorder=0)
    top.text(precursor, 126, f"precursor {precursor:.4f}", rotation=90, ha="right", va="top",
             color=struct, fontsize=LABEL_FONT_PT)

    in_zoom = (mz >= zoom[0]) & (mz <= zoom[1])
    z_top = 1.3 * float(rel[in_zoom].max()) if in_zoom.any() else 10.0
    zoom_labelled = {i for i in roles if in_zoom[i]}
    _draw_panel(bottom, mz, rel, roles, palette, zoom_labelled, zoom, z_top,
                f"Dust region and core pair, m/z {zoom[0]:g}–{zoom[1]:g} (own scale)", width_px)
    bottom.set_xlabel("m/z")

    present = [r for r in palette["roles"] if r in set(roles.values())]
    handles = [Line2D([0], [0], color=palette["roles"][r]["color"], linewidth=3, label=palette["roles"][r]["label"])
               for r in present]
    handles.append(Line2D([0], [0], color=palette["unassigned_peak_color"], linewidth=3, label="Unassigned"))
    top.legend(handles=handles, loc="upper left", ncol=2, fontsize=9, frameon=False)

    fig.tight_layout()
    os.makedirs(os.path.dirname(os.path.abspath(out_png)), exist_ok=True)
    fig.savefig(out_png, dpi=DPI)
    # What was actually drawn (read back from the artists, for the tests and the sidecar).
    from matplotlib.colors import to_hex
    drawn = set()
    for ax in fig.axes:
        for coll in ax.collections:
            drawn |= {to_hex(c) for c in coll.get_colors()}
        for line in ax.lines:
            drawn.add(to_hex(line.get_color()))
        for text in ax.texts:
            drawn.add(to_hex(text.get_color()))
    n_axes = len(fig.axes)
    plt.close(fig)

    unmatched = [m for m in evidence if not any(abs(mz[i] - m) <= MATCH_DA for i in roles)]
    info = {
        "png": out_png, "n_axes": n_axes, "zoom": list(zoom), "drawn_colors": sorted(drawn),
        "colors_used": sorted({palette["roles"][r]["color"] for r in roles.values()}
                              | {palette["unassigned_peak_color"], struct}),
        "labels_top": [round(float(mz[i]), 4) for i in sorted(labelled, key=lambda i: mz[i])],
        "labels_zoom": [round(float(mz[i]), 4) for i in sorted(zoom_labelled, key=lambda i: mz[i])],
        "roles": {f"{mz[i]:.4f}": r for i, r in sorted(roles.items(), key=lambda kv: mz[kv[0]])},
        "base_peak_mz": round(float(mz[base_idx]), 4) if base_idx is not None else None,
        "evidence_mz_without_peak": unmatched,
        "caption": caption_text(meta, zoom),
    }
    with open(os.path.splitext(out_png)[0] + ".json", "w", encoding="utf-8") as handle:
        json.dump(info, handle, indent=1)
    return info


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--context", required=True, help="context_<scan>.json from extract_context.py")
    parser.add_argument("--evidence", required=True, help="m/z -> role JSON, or a report context with evidence rows")
    parser.add_argument("--zoom", nargs=2, type=float, metavar=("LO", "HI"))
    parser.add_argument("--out", help="PNG path (default: spectrum_<scan>.png next to the context)")
    parser.add_argument("--palette", default=DEFAULT_PALETTE)
    args = parser.parse_args(argv)
    cache = context_cache.ContextCache(args.context)
    out = args.out or os.path.join(os.path.dirname(os.path.abspath(args.context)), f"spectrum_{cache.meta['scan']}.png")
    try:
        info = plot(cache, load_evidence(args.evidence), out, args.zoom, args.palette,
                    core_pair=load_core_pair(args.evidence))
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    print(f"wrote {out} ({len(info['labels_top'])} labels top, {len(info['labels_zoom'])} in the zoom)")
    if info["evidence_mz_without_peak"]:
        print(f"warning: evidence m/z with no peak within {MATCH_DA} Da: {info['evidence_mz_without_peak']}",
              file=sys.stderr)
    print("caption (spectrum_caption must say exactly this): " + info["caption"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
