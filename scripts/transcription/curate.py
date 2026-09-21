#!/usr/bin/env python3
"""Build curated MS/MS-flagged notes from a transcript + extracted screen-share frames.

Usage: curate.py <session_dir> [speaker_label]
Expects <session_dir>/analysis/{transcript.json, frames_extract.log, frames/}.
Writes <session_dir>/analysis/curated_notes.md. Requires tesseract and Pillow.
"""
import json, re, shutil, subprocess, sys, os

if shutil.which("tesseract") is None:
    sys.exit("error: tesseract not found on PATH (needed to read peak labels from frames)")

SESSION_DIR = sys.argv[1]
ANALYSIS = os.path.join(SESSION_DIR, "analysis")
SPEAKER_LABEL = sys.argv[2] if len(sys.argv) > 2 else "Speaker"

TRANSCRIPT = os.path.join(ANALYSIS, "transcript.json")
FRAMES_LOG = os.path.join(ANALYSIS, "frames_extract.log")
FRAMES_DIR = os.path.join(ANALYSIS, "frames")
OUT_MD = os.path.join(ANALYSIS, "curated_notes.md")

FLAG_PATTERNS = {
    "stereochemistry assignment": r"\b(stereochemistry|epimer|3\s*[a-z]?\s*hydroxyl|alpha[- ]?hydroxyl|beta[- ]?hydroxyl|3α|3β|axial|equatorial|configuration|diastereomer)\b",
    "fragment loss pattern": r"\b(diagnostic (loss|ion)|neutral loss|loss of \d+|fragment(ation)? (ion|pattern)|water loss|dehydration)\b",
    "negative-mode diagnostic ion": r"\b(negative mode|negative ion(ization)?|ESI[\s-]?[−-]|\[M[\s-]?H\][\s-]?|deprotonated)\b",
    "positive-mode ion": r"\b(positive mode|positive ion(ization)?|ESI[\s+]?\+|\[M\+H\]\+?|protonated)\b",
    "polarity switch": r"\b(polarity switch|switch(ed|ing)? to (negative|positive)|neg(ative)? (and|vs\.?|versus) pos(itive)?)\b",
    "precursor/product ion": r"\b(precursor ion|product ion|base peak|parent ion)\b",
    "XIC/chromatography": r"\b(XIC|extracted ion chromatogram|retention time|collision energy)\b",
    "library/spectral match": r"\b(library match(ing)?|spectral (library|match)|GNPS|molecular network(ing)?)\b",
    "quantitation": r"\b(quant(itation|ify|itative)?|calibration curve|standard curve)\b",
}
MZ_PATTERN = re.compile(r"\bm\s*/\s*z\.?\s*(?:of|at|=|is)?\s*(\d{2,4}(?:\.\d+)?)\b", re.IGNORECASE)
# bare 2-4 digit numbers in an already-flagged sentence, e.g. "loss of 62 to form that 386";
# lower confidence than an explicit "m/z" mention, so only surfaced when the slide confirms them
BARE_NUM_PATTERN = re.compile(r"\b(\d{2,4}(?:\.\d{1,4})?)\b")
AXIS_NOISE = {"0", "25", "50", "75", "100"}

MIN_FRAME_GAP = 5.0  # seconds; safety margin against near-duplicate frame timestamps


def load_transcript():
    with open(TRANSCRIPT) as f:
        return json.load(f)["segments"]


def load_frame_times():
    times = []
    with open(FRAMES_LOG) as f:
        log = f.read()
    for m in re.finditer(r"pts_time:([\d.]+)", log):
        times.append(float(m.group(1)))
    frames = sorted(os.listdir(FRAMES_DIR))
    if len(frames) != len(times):
        print(f"WARNING: frame/timestamp count mismatch ({len(frames)} frames vs {len(times)} timestamps); "
              f"pairing by index up to the shorter length", file=sys.stderr)
    pairs = list(zip(frames, times))
    deduped = []
    for fname, t in pairs:
        if deduped and t - deduped[-1][1] < MIN_FRAME_GAP:
            deduped[-1] = (fname, t)
        else:
            deduped.append((fname, t))
    return deduped


def fmt_ts(seconds):
    h = int(seconds // 3600)
    m = int((seconds % 3600) // 60)
    s = int(seconds % 60)
    return f"{h:02d}:{m:02d}:{s:02d}"


def ocr_peak_candidates(path):
    """Candidate m/z peak labels from OCR, excluding axis ticks by bounding-box position."""
    try:
        tsv = subprocess.run(
            ["tesseract", path, "stdout", "--psm", "11", "tsv",
             "-c", "tessedit_char_whitelist=0123456789."],
            capture_output=True, text=True, timeout=30, check=True
        ).stdout
    except (subprocess.CalledProcessError, subprocess.TimeoutExpired) as e:
        print(f"WARNING: OCR failed for {path}: {e}", file=sys.stderr)
        return []
    lines = tsv.strip().split("\n")
    if not lines:
        return []
    header = lines[0].split("\t")
    try:
        li, ti, wi, hi, txti = (header.index(k) for k in ("left", "top", "width", "height", "text"))
    except ValueError:
        return []
    from PIL import Image
    with Image.open(path) as im:
        W, H = im.size
    candidates = []
    for line in lines[1:]:
        parts = line.split("\t")
        if len(parts) <= txti:
            continue
        text = parts[txti].strip()
        if not re.fullmatch(r"\d{2,4}(\.\d{1,4})?", text):
            continue
        left, top = float(parts[li]), float(parts[ti])
        # skip near left edge (y-axis) or near bottom (x-axis ticks)
        if left < 0.08 * W or top > 0.88 * H:
            continue
        val = text.rstrip(".")
        if val in AXIS_NOISE:
            continue
        try:
            fval = float(val)
        except ValueError:
            continue
        if fval < 30 or fval > 2000:
            continue
        candidates.append(text)
    return candidates


def match_peak(spoken, slide_peaks):
    """Spoken nominal-mass numbers (e.g. '386') match exact-mass slide labels (e.g. '386.3062')."""
    try:
        sv = float(spoken)
    except ValueError:
        return False
    for p in slide_peaks:
        try:
            pv = float(p)
        except ValueError:
            continue
        if abs(sv - pv) < 1.0 or int(sv) == int(pv):
            return True
    return False


def find_frame_for_time(t, frame_times):
    chosen = None
    for fname, ft in frame_times:
        if ft <= t:
            chosen = fname
        else:
            break
    return chosen or (frame_times[0][0] if frame_times else None)


def main():
    segments = load_transcript()
    frame_times = load_frame_times()
    frame_peak_cache = {}

    excerpts = []
    cur = None
    GAP_MERGE = 8.0  # seconds; merge consecutive flagged segments within this gap

    for seg in segments:
        text = seg["text"].strip()
        if not text:
            continue
        flags = {label for label, pat in FLAG_PATTERNS.items() if re.search(pat, text, re.IGNORECASE)}
        mz_mentions = MZ_PATTERN.findall(text)
        if not flags and not mz_mentions:
            continue
        bare_nums = []
        if flags:
            explicit = set(mz_mentions)
            for n in BARE_NUM_PATTERN.findall(text):
                if n in explicit or n in AXIS_NOISE:
                    continue
                if 30 <= float(n) <= 2000:
                    bare_nums.append(n)
        if cur and seg["start"] - cur["end"] <= GAP_MERGE:
            cur["end"] = seg["end"]
            cur["text"] += " " + text
            cur["flags"] |= flags
            cur["mz"] += mz_mentions
            cur["mz_bare"] += bare_nums
        else:
            if cur:
                excerpts.append(cur)
            cur = {"start": seg["start"], "end": seg["end"], "text": text, "flags": flags,
                   "mz": list(mz_mentions), "mz_bare": list(bare_nums)}
    if cur:
        excerpts.append(cur)

    lines = []
    lines.append(f"# Curated MS/MS Notes — {os.path.basename(SESSION_DIR)}\n")
    lines.append(f"_{len(excerpts)} flagged moments out of {len(segments)} transcript segments; {len(frame_times)} screen-share frames captured._\n")
    lines.append("> **Note:** Speaker diarization was not available (no HF token / pyannote setup), so all excerpts are labeled generically. Peak values marked *(slide)* were confirmed via OCR of the matched frame; values with no marker were only mentioned verbally and may reflect ASR transcription error on digits.\n")
    lines.append("---\n")

    for ex in excerpts:
        frame = find_frame_for_time(ex["start"], frame_times)
        frame_path = os.path.join(FRAMES_DIR, frame) if frame else None
        slide_peaks = []
        if frame_path:
            if frame_path not in frame_peak_cache:
                frame_peak_cache[frame_path] = ocr_peak_candidates(frame_path)
            slide_peaks = frame_peak_cache[frame_path]

        peaks_line = []
        seen = set()
        for mz in ex["mz"]:
            if mz in seen:
                continue
            seen.add(mz)
            marker = " (confirmed on slide)" if match_peak(mz, slide_peaks) else ""
            peaks_line.append(f"m/z {mz}{marker}")
        for mz in ex.get("mz_bare", []):
            if mz in seen:
                continue
            seen.add(mz)
            if match_peak(mz, slide_peaks):
                peaks_line.append(f"m/z {mz} (confirmed on slide)")
        extra_slide = [p for p in slide_peaks if not match_peak(p, seen)][:6]

        ts = f"[{fmt_ts(ex['start'])}–{fmt_ts(ex['end'])}]"
        frame_ref = f" — frame: {frame}" if frame else ""
        lines.append(f"{ts} {SPEAKER_LABEL}{frame_ref}")
        lines.append(f'"{ex["text"].strip()}"')
        lines.append(f"→ flagged: {', '.join(sorted(ex['flags'])) if ex['flags'] else 'm/z mention'}")
        if peaks_line or extra_slide:
            extra_str = f" | other peaks visible on slide: {', '.join(extra_slide)}" if extra_slide else ""
            lines.append(f"→ peaks discussed: {', '.join(peaks_line) if peaks_line else '(no confirmed peak values)'}{extra_str}")
        lines.append("")

    with open(OUT_MD, "w") as f:
        f.write("\n".join(lines))
    print(f"Wrote {len(excerpts)} excerpts to {OUT_MD}")


if __name__ == "__main__":
    main()
