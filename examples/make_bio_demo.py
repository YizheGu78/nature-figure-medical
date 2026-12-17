"""Create reproducible synthetic fixtures, never biological evidence.

Usage: python examples/make_bio_demo.py --out PATH
All paths and data are written under PATH; installed examples are not modified.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np


def build_demo(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(20261217)
    stats = {'source': 'synthetic example, no actual samples', 'test': 'none',
             'software': 'make_bio_demo.py, fixed seed 20261217'}

    def table(name, fields, records):
        path = out / (name + '.csv')
        with path.open('w', encoding='utf-8', newline='') as stream:
            writer = csv.writer(stream)
            writer.writerow(fields)
            writer.writerows(records)
        return path.name

    def panel(typ, source, **kwargs):
        return {'id': 'a', 'role': f'synthetic {typ} display only', 'type': typ,
                'source': source, 'cell': [0, 0, 1, 1], 'statistics': stats.copy(), **kwargs}

    panels = []
    differential = []
    for i in range(120):
        fc = float(rng.normal(0, 1.15)); p = float(rng.uniform(.005, 1))
        if i < 12:
            fc = (1 if i < 6 else -1) * float(rng.uniform(1.5, 3.5))
            p = float(rng.uniform(.00001, .008))
        differential.append([f'Gene{i + 1}', fc, p, float(rng.uniform(1, 1000))])
    diff = table('differential', ['gene', 'log2FoldChange', 'padj', 'baseMean'], differential)
    panels += [panel('volcano', diff), panel('ma', diff)]

    values = table('distributions', ['group', 'value'],
                   [[group, float(value)] for group, mean in [('Control', 2), ('Case', 3)]
                    for value in rng.normal(mean, .45, 18)])
    panels += [panel('box', values, ylabel='Synthetic expression'),
               panel('violin', values, ylabel='Synthetic expression')]

    features = [f'G{i + 1}' for i in range(6)]
    matrix = rng.normal(3, .8, (8, 6))
    matrix[4:, :3] += 1.5
    wide = table('expression_wide', ['sample', 'condition', *features],
                 [[f'S{i + 1}', 'Control' if i < 4 else 'Case', *row.tolist()] for i, row in enumerate(matrix)])
    preprocessing = 'Synthetic normalized continuous values; no real normalization or batch correction'
    panels.append(panel('pca', wide, features=features, group='condition', preprocessing=preprocessing))
    long = table('expression_long', ['gene', 'sample', 'value'],
                 [[feature, f'S{i + 1}', float(matrix[i, j])]
                  for j, feature in enumerate(features) for i in range(len(matrix))])
    panels += [panel('expression_heatmap', long, scale='row_zscore', center_zero=True,
                     cluster_rows=True, cluster_columns=True),
               panel('correlation_heatmap', wide, features=features, preprocessing=preprocessing)]
    embed = table('embedding', ['x', 'y', 'cluster'],
                  [[float(point[0]), float(point[1]), label]
                   for label, offset in [('T cells', (-1, 0)), ('B cells', (1, 1)), ('Myeloid', (1, -1))]
                   for point in rng.normal(offset, .3, (20, 2))])
    panels.append(panel('embedding', embed, group='cluster', method='synthetic coordinates, not a UMAP/t-SNE fit',
                        preprocessing='illustrative synthetic points only', xlabel='Embedding 1', ylabel='Embedding 2'))

    enrichment = table('enrichment', ['Description', 'GeneRatio', 'Count', 'p.adjust'], [
        ['Interferon response', '12/80', 12, .0002], ['Antigen processing', '9/80', 9, .001],
        ['Cell cycle', '8/80', 8, .006], ['Cytokine signaling', '6/80', 6, .015],
        ['Oxidative stress', '5/80', 5, .04]])
    panels += [panel('enrichment_dot', enrichment), panel('enrichment_bar', enrichment)]
    # A toy bridge illustrates running-score geometry, not an enrichment result.
    hits = np.zeros(80); hits[[1, 4, 8, 12, 18, 30, 45, 61]] = 1
    es = np.cumsum(np.where(hits == 1, 1 / hits.sum(), -1 / (len(hits) - hits.sum())))
    running = table('gsea', ['rank', 'running_es', 'hit'],
                    [[i + 1, float(score), int(hit)] for i, (score, hit) in enumerate(zip(es, hits))])
    panels.append(panel('gsea', running, gene_set='Synthetic set', ranking_method='synthetic ordered positions; no enrichment test'))
    marker = table('marker', ['gene', 'group', 'mean', 'fraction'],
                   [[gene, group, float(rng.uniform(.1, 3)), float(rng.uniform(.05, 1))]
                    for gene in ['CD3D', 'MS4A1', 'LYZ', 'NKG7'] for group in ['T', 'B', 'Myeloid']])
    panels.append(panel('marker_dot', marker, expression_scale='synthetic log-normalized illustration',
                        mean_definition='synthetic mean across the illustrative group; not measured cells',
                        fraction_definition='supplied synthetic fraction in [0,1]; no measured cells'))

    effect = table('forest', ['term', 'estimate', 'lower', 'upper'], [
        ['Gene score', 1.7, 1.2, 2.4], ['Age (per decade)', 1.2, 1.05, 1.4],
        ['Treatment', .7, .5, .98]])
    panels.append(panel('forest', effect, effect_measure='Hazard ratio', effect_scale='ratio', confidence_level=.95))
    survival_rows = []
    for label, values in [('Group A', [1, .95, .88, .8, .75, .7]), ('Group B', [1, .9, .76, .64, .5, .42])]:
        for i, value in enumerate(values):
            survival_rows.append([i * 6, value, max(0, value - .08), min(1, value + .08), label, int(i == 3)])
    surv = table('survival', ['time', 'survival', 'lower', 'upper', 'group', 'censor'], survival_rows)
    panels.append(panel('survival', surv, group='group', lower='lower', upper='upper', censor='censor',
                        time_unit='months', estimator='supplied synthetic step curve; not a Kaplan-Meier fit'))
    roc = table('roc', ['fpr', 'tpr', 'model'], [[x, y, label]
                for label, ys in [('Model A', [0, .45, .72, .9, 1]), ('Model B', [0, .3, .6, .8, 1])]
                for x, y in zip([0, .1, .3, .6, 1], ys)])
    evaluation = 'synthetic illustration; no real positive class, split or fitted model'
    panels.append(panel('roc', roc, group='model', evaluation=evaluation))
    pr = table('pr', ['recall', 'precision', 'model'], [[x, y, label]
               for label, ys in [('Model A', [1, .95, .88, .75, .55]), ('Model B', [1, .88, .76, .62, .5])]
               for x, y in zip([0, .2, .5, .8, 1], ys)])
    panels.append(panel('pr', pr, group='model', evaluation=evaluation, baseline_prevalence=.5))

    comp = table('composition', ['sample', 'cell_type', 'fraction'],
                 [[sample, group, value] for sample, fractions in [('S1', [.5, .3, .2]), ('S2', [.3, .3, .4]), ('S3', [.4, .2, .4])]
                  for group, value in zip(['T', 'B', 'Myeloid'], fractions)])
    panels.append(panel('composition', comp))
    memberships = table('memberships', ['item', 'set'],
                        [[item, name] for name, items in [('DE genes', ['a', 'b', 'c', 'd', 'e']),
                                                         ('Markers', ['b', 'c', 'f', 'g']),
                                                         ('Pathway', ['c', 'd', 'g', 'h'])] for item in items])
    panels += [panel('upset', memberships), panel('venn', memberships)]

    # Individual specifications make unusual axis/legend needs independently reproducible.
    paths = []
    for entry in panels:
        spec = {'claim': 'Synthetic demonstration only; no experimental evidence',
                'journal': 'provisional demonstration profile', 'size_mm': [140, 110], 'dpi': 600,
                'figure_note': 'SYNTHETIC DEMO - NOT EXPERIMENTAL EVIDENCE',
                'grid': [1, 1], 'margins': {'left': .28, 'right': .78, 'bottom': .28, 'top': .86},
                'panels': [entry]}
        path = out / (entry['type'] + '.json')
        path.write_text(json.dumps(spec, indent=2, ensure_ascii=False), encoding='utf-8')
        paths.append(path)

    groups = [('01_differential', panels[:4]), ('02_expression', panels[4:8]),
              ('03_enrichment_singlecell', panels[8:12]), ('04_clinical', panels[12:16]),
              ('05_composition_sets', panels[16:])]
    suites = []
    for name, entries in groups:
        copied = []
        for i, entry in enumerate(entries):
            copied.append({**entry, 'id': chr(97 + i), 'cell': [i // 2, i % 2, 1, 1]})
        spec = {'claim': 'Synthetic demonstrations only; no biological or clinical claim',
                'journal': 'provisional demonstration profile', 'size_mm': [240, 200], 'dpi': 600,
                'figure_note': 'SYNTHETIC DEMO - NOT EXPERIMENTAL EVIDENCE',
                'grid': [2, 2], 'wspace': .9, 'hspace': .65,
                'margins': {'left': .20, 'right': .85, 'bottom': .18, 'top': .90}, 'panels': copied}
        path = out / (name + '.json')
        path.write_text(json.dumps(spec, indent=2, ensure_ascii=False), encoding='utf-8')
        suites.append(str(path))
    (out / 'demo-index.json').write_text(json.dumps({'synthetic': True, 'panels': [p['type'] for p in panels],
                                                    'suites': suites}, indent=2), encoding='utf-8')
    return paths


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps({'synthetic_specs': len(build_demo(args.out)), 'output': str(args.out)}))
