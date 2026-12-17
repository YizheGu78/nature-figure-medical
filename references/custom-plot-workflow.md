# Prompt-authored plots for uncommon requirements

Use this route when a scientific figure cannot be represented faithfully by a
built-in panel. Examples include oncoprints, circos/chord plots, networks,
complex annotated heatmaps, spatial maps, full GSEA tracks, trajectory panels,
specialized multi-omics diagrams or bespoke statistical displays. These are
custom development tasks, not claims that those plot types are natively
implemented. Reuse an existing verified tool/library when appropriate.

1. Establish the data columns and their scientific meanings, units, contrast,
   preprocessing, statistical source, intended message, dimensions and output
   path. Inspect only relevant data. If a derived result is missing, identify it;
   do not invent biological values, mechanisms, test results or uncertainty.
2. Save a local `plot_custom.py` next to the output specification. Use the user's
   prompt and the plot's conventions to choose the geometry, scales, encodings
   and labels. Do not silently substitute a scatter plot or generic heatmap for
   a specialized figure whose semantics differ. No image-generation API.
3. Use Python and the project's explicitly selected interpreter. Import the
   installed skill's `scripts/medical.py`; its Matplotlib style and exporter can
   be reused. Save dependency/version information if adding a specialized
   library. Do not require a new dependency when the existing stack suffices.
4. Finish with `medical.export_custom`. Pass the current Matplotlib figure,
   actual main panel axes (exclude colorbars/insets), unique lowercase panel
   ids, the saved source script, output directory and provenance. The helper
   adds panel letters, so do not add them a second time. Example:

   ```python
   result = medical.export_custom(
       fig, axes=[ax], panel_ids=['a'], source=__file__, out=output_dir,
       dpi=600,
       provenance={
           'claim': user_claim,
           'journal': target_or_provisional_profile,
           'sources': [str(source_csv)],
           'statistics': user_verified_statistics,
           'preprocessing': documented_preprocessing,
       },
   )
   ```

   It saves PDF/SVG/PNG/TIFF, preview, source hashes and a measured layout bound
   to the exported PDF, then runs the existing QA dispatcher. It closes the
   figure, including on failure. Source preflight inspects a non-executed
   snapshot of the custom script and its actual shared submission exporter.
   Navigation-only preview code is separate from submission-DPI preflight;
   all module hashes are retained and final PNG/TIFF dimensions/DPI are checked
   directly. `examples/custom_plot.py` is a runnable
   hexbin example for supplied x/y data and a starting point, not the geometry
   to force on every task.
5. Inspect the preview, output dimensions/DPI and `qa.json`, including any source
   preflight warnings. Fix failures and rerun after modifications. Keep all
   actual axes and panel ids in the measured report. Do not invent a PASS
   alignment file, loosen tolerances, hide overlaps or drop inconvenient data.
   Reasoned alignment exemptions are reserved for genuinely incomparable axes
   and must explain the actual design.
6. Deliver paths, exceptions and honest QA/scientific review status. An image
   without input provenance or completed checks remains a draft. Automated QA
   cannot determine whether a novel plot correctly supports a biological claim.

For existing external SVGs, retain the original and audit using the SVG route
in `SKILL.md`. Do not rasterize editable vectors merely to avoid SVG checks.
