# Bioinformatics plotting from result tables

## Route and scope

The built-in renderer produces figures from prepared tables. It does not run
DESeq2/edgeR/limma, GO/KEGG/GSEA inference, Seurat/Scanpy clustering, Cox/KM
fitting, or raw sequencing processing. Do not turn a request to visualize
results into an unrequested analysis pipeline. If a necessary result is absent,
identify the missing table/column or agree a separate analysis task.

Use the existing `render` command and JSON panel structure in `spec.md`.
All panels need `id`, `role`, `type`, `cell`, `source` and a nonempty
`statistics` object. Document the original software/version, contrast or
grouping, units, preprocessing, sample/replicate definition, correction and
evaluation split where applicable. Metadata is retained; the renderer cannot
verify the biological truth of supplied metadata.

CSV must have unique nonempty headers, UTF-8/UTF-8 BOM, and consistent row
lengths. Column names below are defaults; each option maps a semantic field to
an existing CSV column. No automatic guesses based on numeric column positions.

## Catalog

| `type` | Default input columns / mapping options | Meaning and special options |
|---|---|---|
| `volcano` | `log2FoldChange` (`lfc`), `padj` (`p`); optional `gene` (`label`) | x=log2FC, y=-log10(P); `p_kind`, `p_threshold` (0.05), `lfc_threshold` (1); explicit `label_genes` (max 12) |
| `ma` | Above plus `baseMean` (`mean`) | Positive mean normalized expression on log x; log2FC on y. The renderer does not shrink fold changes |
| `box`, `violin` | `group` (`group`), `value` (`y`) | Individual observations, not group means; optional `points`, `order`, `rotation`, deterministic jitter `seed`. Violin needs nonconstant groups with at least two observations |
| `pca` | Wide table: `sample` (`sample`), explicit `features: [G1,G2,...]`, optional `group` column | Centered SVD of prepared data; mandatory `preprocessing`; optional `standardize: true`, `transform: log1p` (explicit, nonnegative input). Percent variance and scores recorded |
| `embedding` | `x`, `y`, optional `group` | Existing UMAP/t-SNE/PCA/PCoA coordinates; mandatory `method` and `preprocessing`. No embedding is computed or refitted |
| `expression_heatmap` | Complete long table `sample` (`x`), `gene` (`y`), `value` (`value`) | `scale: none/row_zscore` (sample SD, ddof=1); `cluster_rows`, `cluster_columns`; `distance: euclidean/correlation`, `linkage: average/complete/single/ward`. Ward requires Euclidean. Displays cluster-ordered cells, not dendrogram trees |
| `correlation_heatmap` | Same wide format as PCA; mandatory `features`, `preprocessing` | `axis: samples/features`; `method: pearson/spearman`. No P values computed. Optional `cluster_rows` applies a shared display order to both axes |
| `enrichment_dot` | `Description` (`term`), `GeneRatio` (`x`), `Count` (`count`), `p.adjust` (`p`) | x=provided numeric or numerator/denominator ratio, dot area=count, color=-log10(P); `p_kind`, `sort: p/input`, explicit `top_n`, `wrap` |
| `enrichment_bar` | Same, Count not required | Horizontal bar length=GeneRatio; `x_kind: numeric` permits a supplied numeric field such as NES or count, and requires a scientifically correct `xlabel`. Color retains the supplied P meaning |
| `gsea` | `rank` (`rank`), `running_es` (`es`), `hit` (`hit`, 0/1) | Existing running ES and hit positions; mandatory `gene_set`, `ranking_method`. No ES/NES, permutations or FDR are calculated. Compact ES + hit track; custom route for a full rank-metric/leading-edge figure |
| `marker_dot` | Complete long table `gene` (`gene`), `group` (`group`), `mean` (`mean`), `fraction` (`fraction`) | Dot area=expressing fraction **0-1**, color=provided mean expression; mandatory `expression_scale`, `mean_definition` (all cells or expressing cells), `fraction_definition`; `gene_order`, `order` |
| `composition` | Complete long table `sample` (`x`), `cell_type` (`group`), `fraction` (`value`) | Stacked fractions must sum to 1 per sample. `input_kind: count` explicitly converts supplied integer counts to fractions; no inference or silent rescaling. `sample_order`, `order` |
| `forest` | `term` (`term`), `estimate`, `lower`, `upper` (all mappable) | Existing estimate and CI; mandatory `effect_measure`, `confidence_level` (e.g. 0.95), `effect_scale: ratio/difference`. Ratio uses log x and reference 1; difference uses reference 0 |
| `survival` | `time` (`x`), `survival` (`y`), optional `group` | Existing step curves; mandatory `time_unit`, `estimator`. Optional `lower`+`upper` and 0/1 `censor` columns. No KM/Cox/log-rank or confidence estimation |
| `roc` | `fpr` (`x`), `tpr` (`y`), optional `group` | Existing rates in 0-1; mandatory `evaluation` describing split, positive class, source. Preserves tied x step order. No AUC calculation |
| `pr` | `recall` (`x`), `precision` (`y`), optional `group` | Existing rates and evaluation metadata. Optional `baseline_prevalence` only when supplied; no invented class prevalence or average precision |
| `upset` | Long membership table `item` (`item`), `set` (`set`) | Exact **exclusive** intersections across all supplied sets, 2-12 sets. Optional explicit `top_n`, omitted count recorded. No duplicate membership rows |
| `venn` | Same membership table | 2-3 sets. Exact exclusive counts, schematic circles **not proportional to set size**. Use UpSet for more sets |

The original `image_grid`, `bar`, `dot`, `line`, `scatter` and `heatmap` types
remain available. Do not confuse `dot` (one value/error per group), `marker_dot`
(cell-group x gene), and `enrichment_dot` (pathway statistics).

## Display rules and exclusions

- `missing` defaults to `error`. Explicit `missing: drop` excludes rows with
  blank/NA/NaN/null required fields and records counts; invalid numeric values,
  malformed CSV, incomplete heatmap grids and impossible probabilities still
  fail. Dropping rows is not imputation. Missing marker/composition cells do not
  mean zero; provide explicit values or change the input selection.
- `p_kind` defaults to `adjusted` and expects `padj` or `p.adjust`. For raw
  P values set **both** `p_kind: raw` and the real `p` column. Never label raw
  P values as FDR. This skill does not correct multiplicity.
- A zero P value cannot be logged. Supply `p_floor` explicitly (0 < floor < 1)
  only for a documented display cap; original values still determine threshold
  colors. Clipped counts and the floor are recorded. No hidden epsilon.
- `lfc_threshold` and `p_threshold` are configurable display thresholds, not
  universal significance rules. Confirm that the comparison and up/down
  direction match the source analysis.
- PCA does not silently select high-variance genes. Select the feature list and
  describe preprocessing. `standardize` is false by default; `transform` is
  `none`. Constant features are recorded; a completely constant input fails.
- Heatmaps keep all supplied cells. Row z-scores reject constant genes. Clustering
  reorders display only and records the final orders, metric and linkage.
  Trees, annotation strips, splits and complex multi-omics heatmaps use the
  custom route until a tested native implementation exists.
- Large point layers are rasterized above 5000 points while vector labels are
  retained. There is no automatic downsampling, statistical testing or batch
  correction. Very large single-cell tables may need a separately agreed
  aggregation/selection strategy.
- Common styling: `xlabel`, `ylabel`, `title`, `xlim`, `ylim` (ascending numeric
  limits); relevant types accept `rotation`, `legend_loc`, `cmap`, `point_size`.
  Heatmaps accept `vmin`, `vmax`, `center_zero`, `show_xlabels`, `show_ylabels`.
  Figure-level `margins`, `wspace`, `hspace` provide room for long terms, inset
  colorbars and UpSet membership tracks. Do not reduce font sizes or relax QA
  just to fit a crowded panel.
- Differential and survival/ROC/PR legends are outside by default; `legend_outside: false` uses
  `legend_loc` inside the plot. Bioinformatics figures reserve larger default
  margins for labels and legends, and extra bottom space for UpSet. Explicit
  margins override these defaults and must pass the same clipping checks.

## Minimal volcano specification

```json
{
  "claim": "The stated contrast and interpretation from the user's analysis",
  "journal": "provisional research profile",
  "size_mm": [140, 110], "dpi": 600, "grid": [1, 1],
  "panels": [{
    "id": "a", "role": "display existing differential-expression results",
    "type": "volcano", "cell": [0, 0, 1, 1], "source": "deseq2_results.csv",
    "lfc": "log2FoldChange", "p": "padj", "p_kind": "adjusted",
    "p_threshold": 0.05, "lfc_threshold": 1,
    "statistics": {"software": "user-supplied DESeq2 version", "contrast": "user-defined", "correction": "user-supplied method"}
  }]
}
```

Replace the example metadata with actual source information. `missing: drop`
and `p_floor` are absent deliberately: establish how to handle NA and exact
zeros from the real analysis before adding those options.

## Reproducible demonstrations

`python examples/make_bio_demo.py --out OUTPUT/demo_data` writes 19 individual
JSON specs, five multipanel suites and synthetic CSVs. It does not alter the
installed skill. Run `medical.py render OUTPUT/demo_data/01_differential.json
--out OUTPUT/differential`, then repeat for the other suites. Every example
states that it is synthetic; genes, calibration, values and illustrative
clinical curves are not experimental evidence.

Source hashes, exclusions, transformations, PCA scores/variance, orders,
thresholds and plotting warnings are saved in `provenance.json` under each
quantitative source's `details`. `qa.json` additionally hashes the renderer
modules. Inspect the final preview and automated findings for every output.

## Semantics checked against primary documentation

- DESeq2 MA and result definitions: https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html
- Scanpy marker dot size/color: https://scanpy.scverse.org/en/latest/api/generated/scanpy.pl.dotplot.html
- GSEA running ES / hit-track interpretation: https://docs.gsea-msigdb.org/GSEA/GSEA_User_Guide/
- SciPy linkage and Ward distance restriction: https://docs.scipy.org/doc/scipy/reference/generated/scipy.cluster.hierarchy.linkage.html
