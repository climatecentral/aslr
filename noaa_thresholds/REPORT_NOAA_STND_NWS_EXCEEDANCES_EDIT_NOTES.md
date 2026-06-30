# Edit notes for `REPORT_NOAA_STND_NWS_EXCEEDANCES.md` (2026-01-21 update)

This companion file records high-level structural edits and places where I had to interpret intent. It is not meant to be included in the PDF.

## Resolved choices (from follow-up)

- (1) Report purpose: status update (Option C).
- (2) Flood day definition: daily maximum exceeds threshold (Option A).
- (3) Counterfactual description: plain-language “remove ASLR, then recompute” in main text (Option A).
- (4) NOAA-record/STND gate: first-pass constraint; consider MHHW sensitivity (Option B).
- (5) Time-fixed thresholds: state as current approach; time-varying not implemented (Option B).
- (6) Comms headline: lead with absolute flood days; use relative metrics as support (Option A).
- (7) Negative attributable days: valid reductions; treat as such (Option A).
- (8) “Validation” wording: acceptable to call it validation in the report (Option A).
- (9) Provenance detail: keep CO-OPS/API mechanics out of the main narrative (Option A).
- (10) “Operationalize”: make the ASLR repo “toolkit-ready” for integration into the existing SLR toolkit (custom).

## B) Change log (high-level; not line-by-line)

- Reframed the opening as an internal memo: added a 2-sentence purpose and a one-line “feedback requested” audience prompt at the top.
- Replaced the long, narrative front matter with a compact executive summary split into two small sections (“What I did” and “What I found / what I need”).
- Added a “Key points (scan first)” section to reduce cognitive load and make the intended takeaways explicit.
- Reorganized into a predictable structure: Background → What I did → Results → Validation/checks → Limitations/risks → Decisions/feedback → Next steps → Appendix.
- Moved most file paths and artifact lists out of the main narrative into an Appendix to keep the reading flow clean.
- Reduced emphasis styling to zero (no bold), relying on headings + short bullets for scanability.
- Tightened figure presentation: renamed to “Headline figures”, simplified captions, and grouped QC figures under Validation.

## C) Ambiguities / intent interpretations (with wording options)

These are places where the original intent could be read more than one way; I picked a reasonable default in the rewrite. If you answer the questions, I can lock the language down.

### 1) What the report is “for” (decision vs documentation vs status)

- Option A (decision memo): “This report summarizes the NOAA/NWS-threshold flood-day workflow and requests decisions on framing and datum/threshold assumptions before operationalization.”
- Option B (documentation): “This report documents the NOAA/NWS-threshold flood-day workflow and its outputs so others can reproduce and extend it.”
- Option C (status update): “This report provides a brief status update on the NOAA/NWS-threshold flood-day workflow and its initial results.”

Chosen: Option C (status update framing).

### 2) “Flood day” definition precision (daily max vs other aggregations)

- Option A: “Flood day = day when daily maximum observed sea level exceeds the station’s NWS minor threshold.”
- Option B: “Flood day = day with at least one observation exceeding the station’s NWS minor threshold.”

Chosen: Option A (daily maximum).

### 3) How to describe “counterfactual” and the ASLR subtraction

- Option A (plain): “Counterfactual removes ASLR from observed sea level, then recomputes threshold exceedances.”
- Option B (precise): “Counterfactual uses daily max of (sea level − ASLR/1000) compared to the same threshold.”

Chosen: Option A in main text; formula detail can live in the Appendix as needed.

### 4) Station universe + gating rationale (what we’re claiming and why)

- Option A: “We restrict to stations whose selected GESLA record is NOAA to ensure STND datum consistency.”
- Option B: “We restrict to NOAA-record stations as a pragmatic first pass; a sensitivity run in MHHW may broaden coverage.”

Chosen: Option B (first-pass constraint; consider MHHW sensitivity).

### 5) Threshold timing assumption (time-fixed thresholds) and how strongly to state it

- Option A (strong): “We apply the latest published NWS thresholds to all years (1950–2018).”
- Option B (cautious): “We currently apply the latest published thresholds to all years; time-varying thresholds may be more faithful but are not implemented.”

Chosen: Option B (current approach; time-varying not implemented).

### 6) What metric we should foreground (absolute vs relative)

- Option A: “Lead with impact-aligned absolute flood days; use relative metrics as supporting context.”
- Option B: “Lead with relative change metrics; show absolute counts only as station-specific context.”

Chosen: Option A (absolute flood days as headline; relative metrics as support/robustness).

### 7) Handling negative attributable days (policy and wording)

- Option A (neutral): “Negative attributable days can occur where local ASLR is negative; we will show them and explain why.”
- Option B (presentation rule): “We will report negatives but clip them in some summary plots, with a clear note.”
- Option C (separate category): “We will separate ‘reductions’ from ‘increases’ in attributable days and summarize both.”

Chosen: Option A (negative values are valid reductions and should be treated as such). Open detail: preferred plotting/summary convention.

### 8) “Validation” claim strength (what constitutes “passed”)

- Option A: “Validation indicates relative-change behavior is consistent across definitions, while absolute magnitudes differ.”
- Option B: “Validation indicates the NWS-threshold pipeline behaves plausibly and agrees with EWL on relative-change patterns.”

Chosen: Option A (use “validation” wording; emphasize what it does and does not validate).

### 9) Audience specificity (how much NOAA/CO-OPS API detail belongs here)

- Option A: “Keep API mechanics out of the memo; include only outputs + assumptions, with reproducibility pointers.”
- Option B: “Include one short paragraph on threshold provenance (CO-OPS metadata fields, NOS vs NWS) to avoid confusion.”

Chosen: Option A (keep mechanics out of the main narrative; Appendix only).

### 10) What “operationalize” means (scope of engineering ask)

- Option A: “Operationalize = rerunnable scripts + stable outputs for internal tools, run occasionally by a small group.”
- Option B: “Operationalize = automated scheduled runs, environment pinning, and monitoring for upstream NOAA changes.”

Chosen: custom: make the ASLR repo “toolkit-ready” for integration into the existing SLR toolkit (stable interface, dependency pinning, safe iteration path).
