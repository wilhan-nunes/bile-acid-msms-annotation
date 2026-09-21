# Session transcripts

Whisper (medium, word timestamps) transcripts of four Zoom sessions on negative- vs positive-mode
MS/MS of bile acids (Sept 14-15, 2026), with MS/MS-flagged excerpts and the screen-share frames they cite.

Per session folder:
- `transcript.json` - full transcript with segment/word timestamps
- `curated_notes.md` - flagged excerpts: timestamp, quote, flag categories, peaks discussed
- `frames/` - only the frames referenced by `curated_notes.md` (full sampled sets omitted for size)

Caveats:
- No speaker diarization; all excerpts are labeled "Speaker".
- Frames were sampled every 20 s (session 1 used scene-change detection). "Confirmed on slide" peak values come from
  Tesseract OCR of the matched frame and can be wrong (e.g. 309 read as 189); spoken numbers may be ASR errors.
- Regenerate notes with `scripts/transcription/curate.py <session_dir> [speaker_label]`
  (expects `analysis/{transcript.json,frames_extract.log,frames/}`; needs tesseract and Pillow).
- Session 1's notes were generated from scene-change frames before frame de-duplication was added; regenerating yields
  the same excerpts but a header reporting 12 instead of 16 frames.
