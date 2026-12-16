# Nature Figure Medical

Independent, Python-first Codex Skill for biomedical figures and reproducible multi-panel assembly. Inspired by [Nature Skills](https://github.com/Yuan1z0825/nature-skills); not affiliated with Nature or Springer Nature. The original source is pinned in `scripts/bootstrap.py` and its audits are reused unmodified after verifying Git blob hashes. This package is a working starter implementation, not a fully validated publication platform.

## Install / 安装

Python 3.10+ recommended. Clone/extract this entire folder, then from its root:

```bash
python -m pip install -r requirements.txt
python scripts/bootstrap.py
python -m unittest discover -s tests -v
```

The bootstrap downloads only named upstream scripts/references, never your research data; for an offline pinned upstream checkout use `python scripts/bootstrap.py --upstream-checkout /path/to/nature-skills`. No original upstream scripts are bundled in this ZIP; the installer must complete to enable the original audits. A missing audit explicitly blocks automated approval. You can render drafts offline.

Copy the complete folder (including downloaded vendor files) into the Codex skills directory, e.g. on Linux/macOS `~/.agents/skills/nature-figure-medical/`, or the user skill directory configured for your Codex installation. Restart/reload skills if needed. Invoke `$nature-figure-medical` and identify only the relevant project data. The Python interpreter used by Codex must have the dependencies installed. On Windows, use the corresponding user directory and Python command. No API key needed.

## Demo / 使用

```bash
python examples/make_demo.py
python scripts/medical.py inventory examples/demo_data --out output/inventory
python scripts/medical.py render examples/demo_data/figure.json --out output/demo
python scripts/medical.py schematic examples/schematic.json --out output/schematic
```

The demo contains synthetic non-medical placeholder images and illustrative numbers, **not experimental evidence**. Without vendor resources render/schematic exit 2 with status BLOCKED; the draft outputs remain available. On a completed installation, resolve all reported failures and inspect any warnings. `output/demo/figure.pdf`, SVG, TIFF, PNG, preview and full provenance/QA JSON are exported. The final visual and scientific review is mandatory. Source data, local paths and outputs may be confidential; do not commit them to a public repo.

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
| Bar/dot/line/scatter/heatmap; mixed figures | Native survival/volcano/ROC/paired statistical engines; use supplied verified data or custom source |
| Forward editable schematic | Automated anatomical illustration, arbitrary edge routing and feedback loops |
| Local image cache, compact QA dispatcher | Incremental QA cache, automatic layout repair, quantitative token benchmarking |
| Pinned upstream QA integration | Full integration must be tested after bootstrap; no claim of quality parity or specific token savings |

See `references/spec.md`. Compare original and new workflows on the same real figures with identical dimensions/data, report total input/cached input/output tokens, tool calls, render attempts and QA/human outcomes. Do not substitute reduced preview resolution for required scientific review. No patient data should be uploaded to a remote image model or public repository.
