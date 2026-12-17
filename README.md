# Nature Figure Medical

Independent, Python-first Codex Skill for biomedical and bioinformatics figures and reproducible multi-panel assembly. It includes **19 bioinformatics panel types**, the original medical image/quantitative panels, and a prompt-authored Python route for uncommon plots. Inspired by [Nature Skills](https://github.com/Yuan1z0825/nature-skills); not affiliated with Nature or Springer Nature. The original source is pinned in `scripts/bootstrap.py` and its audits are reused unmodified after verifying Git blob hashes. This package is a working starter implementation, not a fully validated publication platform.

## Figure gallery / 功能图例

**All figures below use reproducible synthetic demonstration data, not experimental or clinical evidence.** The images are navigation previews; rendering also exports editable PDF/SVG and 600-dpi PNG/TIFF. Five multipanel figures cover all 19 native bioinformatics types; the sixth demonstrates the custom plotting route.

| Direction / 方向 | Supported plots / 支持的图 | Example |
|---|---|---|
| Differential expression and distributions / 差异表达与分布 | Volcano, MA, box, violin | [Figure 1](#gallery-differential) |
| Expression and sample relationships / 表达与样本关系 | PCA, cluster-ordered expression heatmap, correlation heatmap | [Figure 2](#gallery-expression) |
| Enrichment / 富集 | GO/KEGG result dot/bar plots, supplied GSEA running curve | [Figure 3](#gallery-enrichment) |
| Single cell / 单细胞 | Precomputed embedding, marker dot, cell composition | [Figures 2](#gallery-expression), [3](#gallery-enrichment), [5](#gallery-sets) |
| Clinical association / 临床关联 | Forest, supplied survival curves, ROC, PR | [Figure 4](#gallery-clinical) |
| Set intersections / 集合交集 | UpSet, 2–3-set Venn | [Figure 5](#gallery-sets) |
| Prompt fallback / 小众图兜底 | Custom Python with the same exports, provenance and QA | [Figure 6](#gallery-custom) |

See the [bioinformatics input schemas](references/bioinformatics.md) and
[custom plotting workflow](references/custom-plot-workflow.md) for exact inputs,
options and limits. Existing differential/enrichment statistics, UMAP/t-SNE
coordinates, survival estimates and ROC/PR curves must come from the source
analysis; this plotting skill does not fit those analyses automatically.

<a name="gallery-differential"></a>

### 1. Differential expression and distributions / 差异表达与分布

**a** Volcano: supplied log2 fold changes and adjusted P values, with explicit display thresholds. **b** MA: mean normalized expression versus log2 fold change. **c** Box plot with individual observations. **d** Violin plot with individual observations. No significance tests are generated.

![Synthetic volcano, MA, box and violin plot examples](docs/images/01_differential.png)

<a name="gallery-expression"></a>

### 2. Expression and sample relationships / 表达与样本关系

**a** PCA from an explicitly identified prepared feature matrix, with explained variance. **b** Row-z-scored expression heatmap ordered by hierarchical clustering. **c** Sample correlation heatmap. **d** Precomputed embedding display; these example coordinates are synthetic, not an actual UMAP/t-SNE fit. Cluster trees and complex annotations use the custom route.

![Synthetic PCA, clustered expression heatmap, sample correlation and embedding examples](docs/images/02_expression.png)

<a name="gallery-enrichment"></a>

### 3. Enrichment and single-cell markers / 富集与单细胞标记

**a** GO/KEGG-style enrichment dot plot: gene ratio on x, gene count as dot area, supplied adjusted P value as color. **b** Enrichment bar plot. **c** Supplied running enrichment score and gene-set hit positions. **d** Marker dot plot: supplied mean expression as color and expressing fraction as dot area. No enrichment inference or missing cell values are invented.

![Synthetic enrichment dot and bar plots, GSEA running curve and single-cell marker dot plot](docs/images/03_enrichment_singlecell.png)

<a name="gallery-clinical"></a>

### 4. Clinical association and prediction / 临床关联与预测评估

**a** Forest plot of supplied effect estimates and confidence intervals. **b** Supplied survival step curves, confidence bands and censor marks. **c** ROC curves. **d** Precision–recall curves. These are illustrative input curves, not fitted clinical models; the skill does not calculate Cox/KM estimates, log-rank tests or AUC values.

![Synthetic forest plot, supplied survival curves, ROC and precision-recall curves](docs/images/04_clinical.png)

<a name="gallery-sets"></a>

### 5. Cell composition and set intersections / 细胞组成与集合交集

**a** Cell composition as stacked fractions. **b** UpSet-style exact exclusive intersection sizes and set membership. **c** Three-set Venn with exact exclusive counts; circle areas are schematic and not proportional to set size.

![Synthetic cell composition, UpSet intersections and three-set Venn examples](docs/images/05_composition_sets.png)

<a name="gallery-custom"></a>

### 6. Prompt-authored custom plot / Prompt 自定义绘图

For uncommon plots, use the prompt to author and preserve a local Python script,
then call `medical.export_custom(...)`. This example bins supplied synthetic x/y
coordinates into a hexbin plot. It demonstrates the shared export and review
path; it does not mean every specialized plot is preimplemented. Original
source/data hashes, measured alignment, editable exports and QA reports are
retained.

![Custom hexbin example using supplied synthetic coordinates and the shared exporter](docs/images/06_custom_hexbin.png)

### Reproduce the gallery / 复现图例

After installing dependencies and the pinned audit resources:

```bash
python examples/make_bio_demo.py --out output/bio_demo_data
python scripts/medical.py render output/bio_demo_data/01_differential.json --out output/01_differential
python scripts/medical.py render output/bio_demo_data/02_expression.json --out output/02_expression
python scripts/medical.py render output/bio_demo_data/03_enrichment_singlecell.json --out output/03_enrichment_singlecell
python scripts/medical.py render output/bio_demo_data/04_clinical.json --out output/04_clinical
python scripts/medical.py render output/bio_demo_data/05_composition_sets.json --out output/05_composition_sets
python examples/custom_plot.py --skill-dir . --csv output/bio_demo_data/embedding.csv --x x --y y --out output/06_custom_hexbin --claim "Synthetic demonstration only" --journal "provisional demo" --preprocessing "Synthetic coordinates only"
```

The gallery was checked with **40 passing tests** and six completed automated
export reviews. Demonstration figures retain `REVIEW_REQUIRED`: automated
checks do not replace scientific and human review. See each output's `qa.json`,
`provenance.json` and `alignment.json`. Preview image sizes differ from the
600-dpi figure exports.

## Install / 安装

Python 3.10+ recommended. Clone/extract this entire folder, then from its root:

Linux/macOS:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python scripts/bootstrap.py
python -m unittest discover -s tests -v
```

Windows PowerShell (activation is optional when using the interpreter path directly):

```powershell
py -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe scripts/bootstrap.py
.\.venv\Scripts\python.exe -m unittest discover -s tests -v
```

The bootstrap downloads only named upstream scripts/references, never your research data; for an offline pinned upstream checkout use `python scripts/bootstrap.py --upstream-checkout /path/to/nature-skills`. Source checkouts do not include downloaded `vendor/` resources; run the bootstrap to enable the original audits. A missing audit explicitly blocks automated approval. You can render drafts offline.

Copy the complete folder (including downloaded vendor files) into the Codex skills directory, e.g. on Linux/macOS `~/.agents/skills/nature-figure-medical/`, or the user skill directory configured for your Codex installation. Restart/reload skills if needed. Invoke `$nature-figure-medical` and identify only the relevant project data. The Python interpreter used by Codex must have the dependencies installed. A Skill link does not activate the virtual environment: use this project's `.venv/bin/python` explicitly when the default Python lacks packages (Windows: `.venv\Scripts\python.exe`). On Windows, use the corresponding user directory and Python command. No API key needed.

## Demo / 使用

```bash
python examples/make_demo.py
python scripts/medical.py inventory examples/demo_data --out output/inventory
python scripts/medical.py render examples/demo_data/figure.json --out output/demo
python scripts/medical.py schematic examples/schematic.json --out output/schematic
```

The demo contains synthetic non-medical placeholder images and illustrative numbers, **not experimental evidence**. Without vendor resources render/schematic exit 2 with status BLOCKED; the draft outputs remain available. On a completed installation, resolve all reported failures and inspect any warnings. `output/demo/figure.pdf`, SVG, TIFF, PNG, preview and full provenance/QA JSON are exported. The final visual and scientific review is mandatory. Source data, local paths and outputs may be confidential; do not commit them to a public repo.

### QA integration

The generated SVG omits Matplotlib's legacy DOCTYPE so the upstream SVG safety audit can parse it. `scripts/audit_svg_compat.py` supplies the missing `math` import to the pinned upstream audit at runtime; downloaded vendor files and their verified hashes remain unchanged. The adapter still rejects DTDs/entities in untrusted SVG. Schematics also run PDF font and strict collision checks.

Low-resolution previews are exported separately from submission files. PNG/TIFF exports are checked for actual DPI and pixel dimensions. Source preflight can warn about dynamic DPI/width because these come from JSON; review the requested dimensions and actual exports rather than treating source analysis as proof of output geometry.

`alignment.json` now contains measured `layout` geometry and the exported `pdf_sha256`. The dispatcher recalculates alignment at 1.5 pt, checks panel labels, and verifies the PDF hash and canvas dimensions. Status-only reports and old wrappers are blocked; rerender to regenerate them. Every render, schematic, or audit invalidates previous QA before reading inputs; exceptions write ERROR, and interrupted runs remain BLOCKED.

### Token-saving design / 节省 Token 的方式

- Short router with task-specific references; no repeated scan of project or vendor source.
- Reusable JSON specifications and a deterministic renderer; modify only affected values instead of rewriting plotting code. Image-grid and quantitative panels can be mixed and spanned.
- Local image inventory, contact sheets (up to 48 per sheet), SHA-256 and difference-hash candidate screening; read original medical details when needed.
- Cache decoded/cropped display pixels by source SHA-256 and crop. Cache is local to output; delete `.medfig-cache` to invalidate it. It does not cache scientific conclusions or bypass final QA.
- Single render/QA command, compact JSON result; complete logs are saved for targeted review. Final font/collision/alignment checks run every render, not skipped for token savings.
- Reuse the spec for revisions; final figure size and resolution do not depend on preview resolution. The custom branch retains LLM creative control for complex mechanisms and layouts.

### Scope

| Ready in this version | Not implemented / needs validation |
|---|---|
| Image grid, calibrated scale bars, crop records, arbitrary grid spans | Automatic ROI selection, clinical/biological interpretation, specialized WB splicing |
| Original bar/dot/line/scatter/heatmap and 19 bioinformatics panel types; mixed figures | Differential/enrichment inference, raw sequencing pipelines, UMAP/t-SNE fitting, Cox/KM fitting, log-rank, automatic AUC or paired statistical tests |
| Volcano, MA, box/violin, PCA, expression/correlation heatmaps | PCA requires explicit prepared features; clustered heatmaps display reordered cells, not complex annotation trees |
| GO/KEGG result dot/bar, supplied GSEA curves, marker dots, embeddings, composition | Enrichment statistics, missing marker values and cell annotations must come from the source analysis |
| Supplied forest/survival/ROC/PR curves, exclusive UpSet and 2-3-set Venn | Real clinical evidence validation; Venn circles are schematic, not area-proportional |
| Prompt-authored custom Python via `medical.export_custom` | Arbitrary niche plots are custom development, not preimplemented catalog entries |
| Forward editable schematic | Automated anatomical illustration, arbitrary edge routing and feedback loops |
| Local image cache, compact QA dispatcher | Incremental QA cache, automatic layout repair, quantitative token benchmarking |
| Pinned upstream QA integration | Built-in mixed and schematic demos tested; real biomedical cases and token savings still need validation |

See `references/spec.md`. Compare original and new workflows on the same real figures with identical dimensions/data, report total input/cached input/output tokens, tool calls, render attempts and QA/human outcomes. Do not substitute reduced preview resolution for required scientific review. No patient data should be uploaded to a remote image model or public repository.

### Bioinformatics and prompt fallback

Run `python scripts/medical.py types` for the catalog. See
`references/bioinformatics.md` for exact table schemas and plotting semantics,
and `references/custom-plot-workflow.md` for uncommon plots. Native panels use
the existing JSON `render` interface and can mix with image panels. Missing
values error by default; exclusions, log caps, transformations, PCA scores,
clustering order and module hashes are recorded locally.

```bash
python examples/make_bio_demo.py --out output/bio_demo_data
python scripts/medical.py render output/bio_demo_data/01_differential.json --out output/differential
python -m unittest discover -s tests -v
```

The generator writes 19 single-panel specs plus five multipanel suites. All
inputs are synthetic. The custom hexbin example accepts real supplied CSV via
CLI arguments and retains a source-audit snapshot of the custom script and its
actual shared exporter implementation; this snapshot is inspected, not run.
JSON reads and audit subprocess communication explicitly use UTF-8 so Windows
does not require a global encoding change.
