"""Scientific encodings, invalid-input behavior, and real bio-panel integration."""
import copy
import csv
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
import medical as m
import bioinformatics as bio

demo_spec = importlib.util.spec_from_file_location('bio_demo', ROOT / 'examples' / 'make_bio_demo.py')
demo = importlib.util.module_from_spec(demo_spec)
demo_spec.loader.exec_module(demo)


class TestBioinformatics(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.temp.cleanup)
        cls.root = Path(cls.temp.name) / '中文路径'
        cls.paths = demo.build_demo(cls.root)
        cls.fixtures = {}
        for path in cls.paths:
            spec = json.loads(path.read_text(encoding='utf-8'))
            panel = spec['panels'][0]
            cls.fixtures[panel['type']] = panel, m.rows(cls.root / panel['source'])

    def draw(self, typ, updates=None, data=None):
        panel, original = self.fixtures[typ]
        panel = {**copy.deepcopy(panel), **(updates or {})}
        fig, ax = m.plt.subplots()
        self.addCleanup(m.plt.close, fig)
        result = bio.draw_panel(ax, panel, original if data is None else data)
        fig.canvas.draw()
        json.dumps(result, allow_nan=False)
        return result, ax

    def test_all_nineteen_types_render_from_synthetic_tables(self):
        self.assertEqual(set(self.fixtures), set(bio.TYPES))
        for typ in bio.TYPES:
            with self.subTest(typ=typ):
                result, ax = self.draw(typ)
                self.assertEqual(result['excluded_missing_rows'], 0)
                self.assertEqual(result['panel_type'], typ)
                m.plt.close(ax.figure)

    def test_volcano_thresholds_use_supplied_adjusted_p(self):
        data = [{'gene': 'up', 'log2FoldChange': '2', 'padj': '.01'},
                {'gene': 'down', 'log2FoldChange': '-1', 'padj': '.05'},
                {'gene': 'small', 'log2FoldChange': '.5', 'padj': '.0001'},
                {'gene': 'no', 'log2FoldChange': '3', 'padj': '.3'}]
        result, ax = self.draw('volcano', data=data)
        self.assertEqual(result['counts'], {'Up': 1, 'Down': 1, 'Other': 2})
        self.assertIn('Adjusted P', ax.get_ylabel())
        self.assertEqual(result['statistical_analysis'], 'supplied results only')

    def test_raw_p_is_explicit_and_never_relabeled_as_adjusted(self):
        result, ax = self.draw('volcano', {'p_kind': 'raw', 'p': 'pvalue'},
                              [{'log2FoldChange': '2', 'pvalue': '.01'}])
        self.assertEqual(result['p_kind'], 'raw')
        self.assertIn('Raw P', ax.get_ylabel())

    def test_zero_p_requires_explicit_floor_and_records_clipping(self):
        data = [{'log2FoldChange': '2', 'padj': '0'}]
        with self.assertRaisesRegex(ValueError, 'p_floor'):
            self.draw('volcano', data=data)
        result, _ = self.draw('volcano', {'p_floor': 1e-100}, data)
        self.assertEqual(result['clipped_p_values'], 1)
        with self.assertRaises(ValueError):
            self.draw('volcano', data=[{'log2FoldChange': '2', 'padj': '1.1'}])

    def test_p_floor_cannot_put_significant_points_below_threshold_line(self):
        with self.assertRaisesRegex(ValueError, 'below p_threshold'):
            self.draw('volcano', {'p_floor': .1, 'p_threshold': .05})

    def test_missing_values_error_or_explicitly_drop(self):
        data = [{'log2FoldChange': 'NA', 'padj': '.1'},
                {'log2FoldChange': '2', 'padj': '.01'}]
        with self.assertRaisesRegex(ValueError, 'missing=drop'):
            self.draw('volcano', data=data)
        result, _ = self.draw('volcano', {'missing': 'drop'}, data)
        self.assertEqual(result['excluded_missing_rows'], 1)
        self.assertEqual(result['counts'], {'Up': 1})

    def test_missing_columns_and_nonfinite_values_are_not_silently_removed(self):
        with self.assertRaisesRegex(ValueError, 'Missing columns'):
            self.draw('volcano', data=[{'pvalue': '.1'}])
        with self.assertRaises(ValueError):
            self.draw('volcano', data=[{'log2FoldChange': 'inf', 'padj': '.01'}])

    def test_ma_rejects_nonpositive_log_axis_mean(self):
        with self.assertRaisesRegex(ValueError, 'positive'):
            self.draw('ma', data=[{'log2FoldChange': '1', 'padj': '.1', 'baseMean': '0'}])

    def test_pca_known_geometry_and_variance(self):
        points = np.array([[-2, -1], [-2, 1], [2, -1], [2, 1]], dtype=float)
        data = [{'sample': f's{i}', 'a': str(x), 'b': str(y)} for i, (x, y) in enumerate(points)]
        result, _ = self.draw('pca', {'features': ['a', 'b'], 'group': None,
                                      'preprocessing': 'known centered test coordinates'}, data)
        np.testing.assert_allclose(result['explained_variance_ratio'], [.8, .2])
        scores = np.array([[row['PC1'], row['PC2']] for row in result['scores']])
        np.testing.assert_allclose(scores.mean(axis=0), [0, 0], atol=1e-12)
        for i in range(len(points)):
            for j in range(len(points)):
                self.assertAlmostEqual(np.linalg.norm(scores[i] - scores[j]), np.linalg.norm(points[i] - points[j]))

    def test_pca_refuses_unknown_preprocessing_and_constant_input(self):
        with self.assertRaisesRegex(ValueError, 'preprocessing'):
            self.draw('pca', {'preprocessing': ''})
        data = [{'sample': str(i), 'a': '1', 'b': '1'} for i in range(3)]
        with self.assertRaisesRegex(ValueError, 'no variation'):
            self.draw('pca', {'features': ['a', 'b'], 'group': None}, data)

    def test_embedding_requires_existing_coordinates_and_provenance(self):
        with self.assertRaisesRegex(ValueError, 'method'):
            self.draw('embedding', {'method': ''})
        result, _ = self.draw('embedding')
        self.assertFalse(result['embedding_computed'])

    def test_heatmap_rejects_duplicate_and_missing_cells(self):
        _, data = self.fixtures['expression_heatmap']
        with self.assertRaisesRegex(ValueError, 'Duplicate'):
            self.draw('expression_heatmap', data=data + [data[0]])
        with self.assertRaisesRegex(ValueError, 'Missing heatmap'):
            self.draw('expression_heatmap', data=data[1:])

    def test_heatmap_records_zscore_and_clustering_permutations(self):
        result, _ = self.draw('expression_heatmap')
        self.assertEqual(result['scale'], 'row_zscore')
        self.assertEqual(result['zscore_ddof'], 1)
        self.assertEqual(set(result['row_order']), {f'G{i + 1}' for i in range(6)})
        self.assertEqual(set(result['column_order']), {f'S{i + 1}' for i in range(8)})
        self.assertEqual(result['row_clustering']['linkage'], 'average')

    def test_ward_with_correlation_distance_is_rejected(self):
        with self.assertRaisesRegex(ValueError, 'Ward'):
            self.draw('expression_heatmap', {'linkage': 'ward', 'distance': 'correlation'})

    def test_correlations_have_known_signs_and_no_inferential_p_values(self):
        data = [{'sample': 'one', 'a': '1', 'b': '2', 'c': '2'},
                {'sample': 'same', 'a': '5', 'b': '7', 'c': '7'},
                {'sample': 'reverse', 'a': '9', 'b': '4', 'c': '4'}]
        for method in ('pearson', 'spearman'):
            result, _ = self.draw('correlation_heatmap', {'features': ['a', 'b', 'c'], 'method': method}, data)
            np.testing.assert_allclose(result['correlation'], [[1, 1, -1], [1, 1, -1], [-1, -1, 1]])
            self.assertFalse(result['p_values_computed'])

    def test_enrichment_accepts_clusterprofiler_ratios_and_records_top_n(self):
        result, ax = self.draw('enrichment_dot', {'top_n': 2})
        self.assertEqual(result['omitted_by_top_n'], 3)
        self.assertEqual(result['selected_terms'], ['Interferon response', 'Antigen processing'])
        np.testing.assert_allclose(ax.collections[0].get_offsets()[:, 0], [12 / 80, 9 / 80])
        np.testing.assert_allclose(ax.collections[0].get_sizes(), [120, 90])

    def test_enrichment_gene_counts_must_be_integers(self):
        _, data = self.fixtures['enrichment_dot']
        bad = copy.deepcopy(data); bad[0]['Count'] = '2.5'
        with self.assertRaisesRegex(ValueError, 'integers'):
            self.draw('enrichment_dot', data=bad)

    def test_marker_dot_uses_fraction_for_area_and_rejects_percentages(self):
        _, data = self.fixtures['marker_dot']
        result, ax = self.draw('marker_dot')
        np.testing.assert_allclose(ax.collections[0].get_sizes(), [120 * float(row['fraction']) for row in data])
        bad = copy.deepcopy(data); bad[0]['fraction'] = '50'
        with self.assertRaisesRegex(ValueError, 'not percentages'):
            self.draw('marker_dot', data=bad)
        with self.assertRaisesRegex(ValueError, 'complete'):
            self.draw('marker_dot', data=data[1:])

    def test_composition_refuses_silent_normalization_but_accepts_explicit_counts(self):
        _, data = self.fixtures['composition']
        bad = copy.deepcopy(data); bad[0]['fraction'] = '.9'
        with self.assertRaisesRegex(ValueError, 'sum to 1'):
            self.draw('composition', data=bad)
        counts = [{'sample': 's', 'cell_type': label, 'count': value}
                  for label, value in [('A', '2'), ('B', '6')]]
        result, ax = self.draw('composition', {'input_kind': 'count', 'value': 'count'}, counts)
        self.assertTrue(result['normalized_from_counts'])
        self.assertEqual(result['sample_totals'], [8])
        self.assertEqual([patch.get_height() for patch in ax.patches], [.25, .75])

    def test_forest_requires_valid_supplied_intervals(self):
        bad = [{'term': 'effect', 'estimate': '1', 'lower': '2', 'upper': '3'}]
        with self.assertRaisesRegex(ValueError, 'contain'):
            self.draw('forest', data=bad)
        with self.assertRaisesRegex(ValueError, 'effect_scale'):
            self.draw('forest', {'effect_scale': None})

    def test_survival_and_roc_reject_impossible_monotonicity(self):
        with self.assertRaisesRegex(ValueError, 'cannot increase'):
            self.draw('survival', {'group': None, 'lower': None, 'upper': None, 'censor': None},
                      [{'time': '0', 'survival': '.5'}, {'time': '1', 'survival': '.7'}])
        with self.assertRaisesRegex(ValueError, 'TPR must not decrease'):
            self.draw('roc', {'group': None}, [{'fpr': '0', 'tpr': '.7'}, {'fpr': '.5', 'tpr': '.2'}])

    def test_gsea_does_not_invent_test_or_normalized_score(self):
        result, _ = self.draw('gsea')
        self.assertFalse(result['enrichment_computed'])
        self.assertEqual(result['displayed_hits'], 8)
        with self.assertRaisesRegex(ValueError, 'ranking_method'):
            self.draw('gsea', {'ranking_method': None})

    def test_set_intersections_are_exclusive_and_exact(self):
        panel, data = self.fixtures['upset']
        labels, counts, result = bio.memberships(data, panel)
        self.assertEqual(labels, ['DE genes', 'Markers', 'Pathway'])
        self.assertEqual(result['unique_items'], 8)
        self.assertEqual(counts[(True, True, True)], 1)
        self.assertEqual(counts[(True, False, False)], 2)
        self.assertEqual(sum(counts.values()), 8)
        with self.assertRaisesRegex(ValueError, 'Duplicate'):
            self.draw('upset', data=data + [data[0]])
        result, _ = self.draw('venn')
        self.assertFalse(result['area_proportional'])
        self.assertTrue(result['warnings'])

    def test_csv_bom_unicode_and_duplicate_headers(self):
        path = self.root / '编码.csv'
        path.write_text('gene,value\n基因一,2\n', encoding='utf-8-sig')
        self.assertEqual(m.rows(path)[0]['gene'], '基因一')
        path.write_text('gene,gene\na,b\n', encoding='utf-8')
        with self.assertRaisesRegex(ValueError, 'unique'):
            m.rows(path)

    def test_real_export_runs_existing_audits_and_preserves_input_hashes(self):
        panel = copy.deepcopy(self.fixtures['volcano'][0])
        spec_path = self.root / '火山图.json'
        m.write_json(spec_path, {'claim': 'synthetic regression only', 'journal': 'test',
                                'size_mm': [140, 110], 'dpi': 300, 'grid': [1, 1], 'panels': [panel]})
        out = self.root / 'integration'
        result = m.render(spec_path, out)
        expected = 'REVIEW_REQUIRED' if all((m.VENDOR / name).is_file() for name in
                                           ['validate_figure.py', 'audit_pdf_text.py', 'audit_figure_collisions.py', 'audit_panel_alignment.py']) else 'BLOCKED'
        self.assertEqual(result['status'], expected)
        provenance = json.loads((out / 'provenance.json').read_text(encoding='utf-8'))
        source = provenance['quantitative_sources'][0]
        self.assertEqual(source['sha256'], m.digest(self.root / panel['source']))
        self.assertEqual(source['details']['panel_type'], 'volcano')
        self.assertTrue((out / 'figure.svg').is_file())

    def test_custom_export_invalidates_stale_qa_when_provenance_is_missing(self):
        out = self.root / 'bad-custom'
        out.mkdir(exist_ok=True)
        m.write_json(out / 'qa.json', {'status': 'REVIEW_REQUIRED'})
        fig, ax = m.plt.subplots()
        with self.assertRaisesRegex(ValueError, 'metadata'):
            m.export_custom(fig, axes=[ax], panel_ids=['a'], source=__file__, out=out, provenance={})
        self.assertEqual(json.loads((out / 'qa.json').read_text(encoding='utf-8'))['status'], 'ERROR')
        self.assertFalse(m.plt.fignum_exists(fig.number))

    def test_survival_confidence_band_export_keeps_legend_clear(self):
        if not (m.VENDOR / 'audit_panel_alignment.py').is_file():
            self.skipTest('Pinned upstream audit scripts are absent')
        panel = copy.deepcopy(self.fixtures['survival'][0])
        spec = self.root / 'survival-export.json'
        m.write_json(spec, {'claim': 'synthetic illustration', 'journal': 'test', 'size_mm': [140, 110],
                           'dpi': 300, 'grid': [1, 1], 'panels': [panel]})
        result = m.render(spec, self.root / 'survival-export')
        self.assertEqual(result['status'], 'REVIEW_REQUIRED')
        qa = json.loads((self.root / 'survival-export' / 'qa.json').read_text(encoding='utf-8'))
        self.assertEqual(qa['checks']['upstream_collision']['status'], 'PASS')

    def test_custom_hexbin_entrypoint_uses_complete_export_and_real_qa(self):
        if not (m.VENDOR / 'audit_panel_alignment.py').is_file():
            self.skipTest('Pinned upstream audit scripts are absent')
        out = self.root / 'custom-example'
        command = [sys.executable, '-X', 'utf8', str(ROOT / 'examples' / 'custom_plot.py'),
                   '--skill-dir', str(ROOT), '--csv', str(self.root / 'embedding.csv'),
                   '--x', 'x', '--y', 'y', '--out', str(out), '--claim', 'synthetic illustration',
                   '--journal', 'test', '--preprocessing', 'synthetic points only']
        result = subprocess.run(command, capture_output=True, text=True, encoding='utf-8', timeout=120)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        qa = json.loads((out / 'qa.json').read_text(encoding='utf-8'))
        self.assertEqual(qa['status'], 'REVIEW_REQUIRED')
        for suffix in ['pdf', 'svg', 'png', 'tiff']:
            self.assertTrue((out / ('figure.' + suffix)).is_file())
        provenance = json.loads((out / 'provenance.json').read_text(encoding='utf-8'))
        self.assertEqual(provenance['sources'][0]['sha256'], m.digest(self.root / 'embedding.csv'))
        self.assertEqual(provenance['mode'], 'prompt-authored custom Python')


if __name__ == '__main__':
    unittest.main()
