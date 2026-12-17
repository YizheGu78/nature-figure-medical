# Configuration reference

Use JSON, UTF-8. All input paths are relative to the spec file (absolute paths also work). Keep specs and source data local. `render` supports arbitrary rectangular grid spans; use the built-in renderer for ordinary figures and custom code for complex layouts. All figures remain drafts until scientific and visual review.

For bioinformatics panel names, column schemas and statistical meanings, read
[bioinformatics.md](bioinformatics.md). For prompt-authored plots outside the
built-in catalog, read [custom-plot-workflow.md](custom-plot-workflow.md).

## Figure schema

- `claim`: one evidence-supported scientific claim; `journal`: target or provisional profile.
- `size_mm`: physical width/height (default 183 × 130); `dpi`: >=300, default 600; verify journal-specific dimensions.
- `grid`: [rows, columns]; `wspace`, `hspace`: relative gaps. Each panel has unique lowercase `id`, evidence `role`, `type`, `cell`: [zero-based row, column, row span, column span]. No overlaps.
- Optional `margins`: normalized `left`, `right`, `bottom`, `top` bounds, e.g. `{ "left": 0.2, "right": 0.8, "bottom": 0.2, "top": 0.9 }`, to accommodate long labels and subordinate tracks. Optional `figure_note` prints a visible figure-level note, including synthetic-demo disclosure.
- `image_grid`: `modality` (histology, microscopy, fluorescence, western_blot, clinical_imaging, medical_ai, other), `columns`, `images` array. Image: `source` (approved display image), `raw` (original source), `label`, `processing` (explicit changes or none), `reuse`, `quantification`, optional integer `crop` [left, top, right, bottom]. Explicit `pixel_um` (µm/display pixel) and `scale_bar_um` required for microscopy; `scale_color` white/black. Never assume calibration from magnification. Native 8-bit L/RGB/RGBA display files only; preserve and document any conversion from 16-bit or multichannel originals. No inferred channel mixing, contrast changes, WB splicing or ROI selection. User must approve any such operation; disclose splicing and boundaries when present in source. Scale bar overlay may hide scientific details: review locally.
- `bar`, `dot`: CSV `source`, category column `x`, value `y`; optional `error` column with provided nonnegative uncertainty, `highlight` category, `rotation`, `xlabel`, `ylabel`, `ylim`. No automatic aggregation. `statistics` must document n and units, center, spread, test, correction, comparison and source. For AI specify test split, seed/fold count, metric and variability. Do not silently convert metrics into percentages.
- `line`, `scatter`: numeric x/y columns, optional `group`. `heatmap`: long-form CSV with categorical x/y and `value` column, complete unique grid, optional `color_label`, `cmap` (perceptually appropriate). `statistics` required for quantitative panels. For PCA, volcano, ROC and survival, supply verified data points and use scatter/line or original upstream templates/custom source if specialized axes/thresholds are needed. Do not generate data.
- `alignment_exemptions`: optional upstream-format explicit, reasoned exemptions only. Never widen the tolerance to hide a misalignment.

## Schematic schema

`claim`, `size_mm`, `nodes` (unique id, label, zero-based column, optional role=innovation), `edges` ([from,to]). Forward DAG only. The simple template is not a biological illustration library; use custom editable vectors for anatomy, feedback loops or dense interactions and audit using upstream guidance. Do not use any generated schematic as experimental evidence.

## QA

Inspect `qa.json`, `provenance.json` and `alignment.json`. All logs are stored locally. `BLOCKED` means an audit was not run or not verifiable; `FAIL` requires repair; `REVIEW_REQUIRED` means automated gates succeeded but manual scientific/visual review is still required. Use upstream QA contract for final review. Duplicate flags are candidates only; exact reuse may be legitimate but must be justified. Inspect the final output at intended physical size plus relevant high-resolution details. A contact sheet is never adequate for pathology interpretation. Do not claim submission-ready status until actual journal-specific requirements and human review have been fulfilled.


### Custom alignment reports

For `medical.py audit`, provide a JSON object with the full backend-measured `layout` manifest (including `schema_version`, figure dimensions in points, panels, comparison groups and any reasoned exemptions) and `pdf_sha256` for the final exported PDF. The built-in renderer writes this automatically. For a custom Matplotlib source, measure with upstream `matplotlib_layout_manifest(fig, ...)` after the final draw, export the PDF without changing layout or cropping its canvas, then record its SHA-256. A single-panel exemption also needs its measured one-panel layout. Re-exporting the PDF requires rebinding the current measured report. The hash detects mismatched files; it does not prove that user-supplied geometry was measured honestly.

Stored verdicts, counts and tolerances are not trusted: the dispatcher reruns the geometry checks at 1.5 pt with panel labels required and checks the canvas against the PDF. Legacy status-only reports must be regenerated. Missing/invalid reports remain BLOCKED, misaligned geometry is FAIL, and malformed inputs or failed execution replace previous QA with ERROR. Old draft files may remain after a failure; always consult the latest qa.json before using them.
