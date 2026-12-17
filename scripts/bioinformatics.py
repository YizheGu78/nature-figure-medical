"""Bioinformatics panels from explicit result tables; no inferential analysis.

Each renderer returns a JSON-serializable description of exclusions, display
transformations and derived descriptive quantities for the provenance report.
"""
from __future__ import annotations

from collections import Counter
import math
import textwrap

import matplotlib as mpl
import numpy as np
from matplotlib.patches import Circle


TYPES = (
    'volcano', 'ma', 'box', 'violin', 'pca', 'embedding',
    'expression_heatmap', 'correlation_heatmap', 'enrichment_dot',
    'enrichment_bar', 'gsea', 'marker_dot', 'composition', 'forest',
    'survival', 'roc', 'pr', 'upset', 'venn',
)
PALETTE = ['#426C8A', '#D28A42', '#438D83', '#906FA1', '#B85F65', '#777777']
MISSING = {'', 'na', 'nan', 'null', 'none', 'n/a'}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def number(value):
    try:
        result = float(value)
    except (ValueError, TypeError) as exc:
        raise ValueError(f'Expected a finite number, received {value!r}') from exc
    require(math.isfinite(result), 'Nonfinite numeric value')
    return result


def column(panel, key, default):
    value = panel.get(key, default)
    require(isinstance(value, str) and value.strip(), f'{key} must name a CSV column')
    return value


def clean(data, fields, panel):
    require(data, 'CSV is empty')
    require(all(field in data[0] for field in fields),
            'Missing columns: ' + ', '.join(field for field in fields if field not in data[0]))
    policy = panel.get('missing', 'error')
    require(policy in {'error', 'drop'}, 'missing must be error or drop')
    invalid = [i for i, row in enumerate(data)
               if any(str(row.get(field, '')).strip().lower() in MISSING for field in fields)]
    require(not invalid or policy == 'drop',
            f'{len(invalid)} rows contain missing required values; explicitly set missing=drop to exclude them')
    bad = set(invalid)
    kept = [row for i, row in enumerate(data) if i not in bad]
    require(kept, 'No usable rows after missing-value exclusions')
    return kept, {'input_rows': len(data), 'excluded_missing_rows': len(invalid),
                  'missing_policy': policy, 'warnings': []}


def ordered(values, requested=None):
    labels = list(dict.fromkeys(values))
    if requested is not None:
        require(isinstance(requested, list) and len(set(requested)) == len(requested)
                and set(requested) == set(labels), 'Explicit order must contain each observed category exactly once')
        return requested
    return labels


def color(index):
    return PALETTE[index] if index < len(PALETTE) else mpl.colormaps['tab20']((index % 20) / 19)


def probability(values, panel):
    raw = np.array([number(value) for value in values])
    require(np.all((raw >= 0) & (raw <= 1)), 'P values must be within [0, 1]')
    floor = panel.get('p_floor')
    require(not np.any(raw == 0) or floor is not None,
            'Zero P values require an explicit positive p_floor for the logarithmic display')
    if floor is not None:
        floor = number(floor)
        require(0 < floor < 1, 'p_floor must be within (0, 1)')
    shown = np.maximum(raw, floor) if floor is not None else raw.copy()
    return raw, -np.log10(shown), int(np.count_nonzero(shown != raw))


def p_kind(panel):
    kind = panel.get('p_kind', 'adjusted')
    require(kind in {'adjusted', 'raw'}, 'p_kind must be adjusted or raw; no correction is computed')
    return kind, 'Adjusted P' if kind == 'adjusted' else 'Raw P'


def label_points(ax, panel, data, xs, ys):
    requested = panel.get('label_genes', [])
    require(isinstance(requested, list) and len(requested) <= 12,
            'label_genes must list at most 12 explicit labels; use a larger/custom layout for more')
    if not requested:
        return
    field = column(panel, 'label', 'gene')
    require(all(field in row for row in data), f'Missing label column: {field}')
    seen = [row[field] for row in data]
    require(set(requested) <= set(seen), 'Some requested gene labels are absent after exclusions')
    require(all(seen.count(value) == 1 for value in requested), 'Requested gene labels must identify unique rows')
    for row, x, y in zip(data, xs, ys):
        if row[field] in requested:
            ax.annotate(row[field], (x, y), xytext=(3, 4), textcoords='offset points', fontsize=6)


def differential(ax, panel, data):
    kind, p_label = p_kind(panel)
    fc = column(panel, 'lfc', 'log2FoldChange')
    pval = column(panel, 'p', 'padj' if kind == 'adjusted' else 'pvalue')
    mean = column(panel, 'mean', 'baseMean')
    fields = [fc, pval] + ([mean] if panel['type'] == 'ma' else [])
    data, meta = clean(data, fields, panel)
    effects = np.array([number(row[fc]) for row in data])
    ps, neglog, clipped = probability([row[pval] for row in data], panel)
    threshold = number(panel.get('p_threshold', .05))
    lfc_threshold = number(panel.get('lfc_threshold', 1))
    require(0 < threshold <= 1 and lfc_threshold >= 0, 'Invalid differential display thresholds')
    require(panel.get('p_floor') is None or number(panel['p_floor']) < threshold,
            'p_floor must be below p_threshold so display caps do not reverse the threshold geometry')
    passing = (ps <= threshold) & (np.abs(effects) >= lfc_threshold)
    categories = np.where(passing & (effects > 0), 'Up',
                          np.where(passing & (effects < 0), 'Down', 'Other'))
    if panel['type'] == 'volcano':
        xs, ys = effects, neglog
        ax.axhline(-math.log10(threshold), color='#999999', lw=.6, ls='--')
        for boundary in sorted({-lfc_threshold, lfc_threshold}):
            ax.axvline(boundary, color='#999999', lw=.6, ls='--')
        ax.set(xlabel='log2 fold change', ylabel=f'-log10({p_label})')
    else:
        xs = np.array([number(row[mean]) for row in data])
        require(np.all(xs > 0), 'MA mean values must be positive for the logarithmic x axis')
        ys = effects
        ax.set_xscale('log')
        ax.axhline(0, color='#999999', lw=.6)
        ax.set(xlabel='Mean normalized expression', ylabel='log2 fold change')
    for label, tone in [('Other', '#B8BEC4'), ('Down', '#426C8A'), ('Up', '#B85F65')]:
        mask = categories == label
        if np.any(mask):
            ax.scatter(xs[mask], ys[mask], c=tone, s=panel.get('point_size', 8),
                       alpha=.8, linewidths=0, label=f'{label} ({int(mask.sum())})',
                       rasterized=len(data) > 5000)
    if panel.get('legend_outside', True):
        ax.legend(loc='upper left', bbox_to_anchor=(1.03, 1), fontsize=5.5, borderaxespad=0)
    else:
        ax.legend(loc=panel.get('legend_loc', 'best'), fontsize=5.5)
    label_points(ax, panel, data, xs, ys)
    meta.update(p_kind=kind, p_column=pval, p_threshold=threshold,
                lfc_threshold=lfc_threshold, p_floor=panel.get('p_floor'), clipped_p_values=clipped,
                counts=dict(Counter(categories.tolist())), statistical_analysis='supplied results only')
    return meta


def distribution(ax, panel, data):
    group = column(panel, 'group', 'group')
    value = column(panel, 'y', 'value')
    data, meta = clean(data, [group, value], panel)
    labels = ordered([row[group] for row in data], panel.get('order'))
    vectors = [np.array([number(row[value]) for row in data if row[group] == label]) for label in labels]
    positions = np.arange(len(labels))
    if panel['type'] == 'box':
        artists = ax.boxplot(vectors, positions=positions, widths=.5, patch_artist=True,
                             showfliers=not panel.get('points', True),
                             medianprops={'color': '#222222', 'linewidth': 1})
        for index, box in enumerate(artists['boxes']):
            box.set(facecolor=color(index), alpha=.5)
    else:
        require(all(len(values) >= 2 and np.ptp(values) > 0 for values in vectors),
                'Each violin needs at least two nonconstant observations; use box/points for constant groups')
        artists = ax.violinplot(vectors, positions=positions, widths=.8,
                               showmeans=False, showmedians=True, showextrema=False)
        for index, body in enumerate(artists['bodies']):
            body.set(facecolor=color(index), edgecolor=color(index), alpha=.5)
    if panel.get('points', True):
        rng = np.random.default_rng(int(panel.get('seed', 0)))
        for index, values in enumerate(vectors):
            ax.scatter(index + rng.uniform(-.12, .12, len(values)), values,
                       s=6, c=[color(index)], alpha=.6, linewidths=0, rasterized=len(data) > 5000)
    ax.set_xticks(positions, labels, rotation=panel.get('rotation', 0))
    ax.set_ylabel(panel.get('ylabel', value))
    meta.update(group_sizes={label: len(values) for label, values in zip(labels, vectors)},
                jitter_seed=int(panel.get('seed', 0)), statistical_tests='none')
    return meta


def matrix_input(data, panel):
    features = panel.get('features')
    require(isinstance(features, list) and len(features) >= 2 and len(set(features)) == len(features),
            'features must explicitly list at least two unique numeric CSV columns')
    sample = column(panel, 'sample', 'sample')
    group = panel.get('group')
    require(sample not in features and group not in features, 'Identifiers and group labels cannot be numeric features')
    data, meta = clean(data, [sample, *features] + ([group] if group else []), panel)
    samples = [row[sample] for row in data]
    require(len(set(samples)) == len(samples), 'Duplicate sample identifiers')
    matrix = np.array([[number(row[field]) for field in features] for row in data])
    require(len(samples) >= 2, 'At least two samples required')
    transform = panel.get('transform', 'none')
    require(transform in {'none', 'log1p'}, 'transform must be none or log1p')
    if transform == 'log1p':
        require(np.all(matrix >= 0), 'log1p input must be nonnegative')
        matrix = np.log1p(matrix)
    require(isinstance(panel.get('preprocessing'), str) and panel['preprocessing'].strip(),
            'Document input preprocessing; no normalization or batch correction is inferred')
    meta.update(features=features, samples=samples, transform=transform,
                preprocessing=panel['preprocessing'])
    return data, matrix, samples, meta


def group_scatter(ax, panel, xs, ys, groups):
    labels = ordered(groups, panel.get('order'))
    for index, label in enumerate(labels):
        mask = np.array([g == label for g in groups])
        ax.scatter(xs[mask], ys[mask], s=panel.get('point_size', 12), c=[color(index)],
                   alpha=panel.get('alpha', .8), linewidths=0,
                   label=label, rasterized=len(groups) > 5000)
    if panel.get('group'):
        ax.legend(loc=panel.get('legend_loc', 'best'), fontsize=5.5)
    return labels


def pca(ax, panel, data):
    data, matrix, samples, meta = matrix_input(data, panel)
    require(len(samples) >= 3, 'PCA display needs at least three samples')
    centered = matrix - matrix.mean(axis=0)
    standardize = panel.get('standardize', False)
    require(isinstance(standardize, bool), 'standardize must be true or false')
    deviations = centered.std(axis=0, ddof=1)
    constant = deviations == 0
    if standardize:
        centered = centered / np.where(constant, 1, deviations)
    u, singular, vt = np.linalg.svd(centered, full_matrices=False)
    require(float(np.sum(singular ** 2)) > 0, 'PCA input has no variation')
    scores = u[:, :2] * singular[:2]
    for i in range(2):
        if vt[i, np.argmax(np.abs(vt[i]))] < 0:
            scores[:, i] *= -1
            vt[i] *= -1
    explained = singular ** 2 / np.sum(singular ** 2)
    groups = [row[panel['group']] for row in data] if panel.get('group') else ['Samples'] * len(data)
    group_scatter(ax, panel, scores[:, 0], scores[:, 1], groups)
    ax.set(xlabel=f'PC1 ({explained[0] * 100:.1f}%)', ylabel=f'PC2 ({explained[1] * 100:.1f}%)')
    meta.update(method='centered SVD; no inferential test', standardized=standardize,
                constant_features=[f for f, flag in zip(meta['features'], constant) if flag],
                explained_variance_ratio=explained[:2].tolist(),
                scores=[{'sample': label, 'PC1': float(x), 'PC2': float(y)}
                        for label, (x, y) in zip(samples, scores)])
    return meta


def embedding(ax, panel, data):
    x = column(panel, 'x', 'x'); y = column(panel, 'y', 'y')
    group = panel.get('group')
    data, meta = clean(data, [x, y] + ([group] if group else []), panel)
    require(panel.get('method') and panel.get('preprocessing'),
            'Precomputed embeddings require method and preprocessing provenance')
    xs = np.array([number(row[x]) for row in data]); ys = np.array([number(row[y]) for row in data])
    groups = [row[group] for row in data] if group else ['Observations'] * len(data)
    labels = group_scatter(ax, panel, xs, ys, groups)
    ax.set(xlabel=panel.get('xlabel', x), ylabel=panel.get('ylabel', y))
    meta.update(method=panel['method'], preprocessing=panel['preprocessing'],
                embedding_computed=False, groups=labels)
    return meta


def colorbar(ax, artist, label, y=0, height=1):
    cax = ax.inset_axes([1.04, y, .045, height])
    cb = ax.figure.colorbar(artist, cax=cax)
    cb.set_label(label, fontsize=6)
    cb.ax.tick_params(labelsize=5.5)


def clustered_order(matrix, panel, axis):
    if not panel.get('cluster_' + axis, False):
        return list(range(len(matrix))), None
    require(len(matrix) >= 2, 'Clustering needs at least two entries')
    from scipy.cluster.hierarchy import linkage, leaves_list
    metric = panel.get('distance', 'euclidean')
    method = panel.get('linkage', 'average')
    require(metric in {'euclidean', 'correlation'}, 'distance must be euclidean or correlation')
    require(method in {'average', 'complete', 'single', 'ward'}, 'Unsupported linkage method')
    require(method != 'ward' or metric == 'euclidean', 'Ward linkage requires Euclidean distance')
    if metric == 'correlation':
        require(np.all(np.ptp(matrix, axis=1) > 0), 'Correlation distance is undefined for constant rows')
    tree = linkage(matrix, method=method, metric=metric, optimal_ordering=True)
    return leaves_list(tree).tolist(), {'distance': metric, 'linkage': method}


def heatmap_image(ax, matrix, xlabels, ylabels, panel, scale_label):
    kwargs = {}
    if panel.get('center_zero', False):
        limit = float(np.max(np.abs(matrix))) or 1
        kwargs.update(vmin=-limit, vmax=limit)
    for name in ('vmin', 'vmax'):
        if name in panel:
            kwargs[name] = number(panel[name])
    if 'vmin' in kwargs and 'vmax' in kwargs:
        require(kwargs['vmin'] < kwargs['vmax'], 'vmin must be smaller than vmax')
    im = ax.imshow(matrix, aspect='auto', interpolation='none',
                   cmap=panel.get('cmap', 'RdBu_r' if panel.get('center_zero') else 'viridis'), **kwargs)
    if panel.get('show_xlabels', True):
        ax.set_xticks(range(len(xlabels)), xlabels, rotation=panel.get('rotation', 45), ha='right')
    else:
        ax.set_xticks([])
    if panel.get('show_ylabels', True):
        ax.set_yticks(range(len(ylabels)), ylabels)
    else:
        ax.set_yticks([])
    ax.tick_params(length=0, labelsize=6)
    colorbar(ax, im, panel.get('color_label', scale_label))
    return im


def expression_heatmap(ax, panel, data):
    x = column(panel, 'x', 'sample'); y = column(panel, 'y', 'gene')
    value = column(panel, 'value', 'value')
    data, meta = clean(data, [x, y, value], panel)
    xs = ordered([row[x] for row in data], panel.get('x_order'))
    ys = ordered([row[y] for row in data], panel.get('y_order'))
    require(len(xs) * len(ys) <= 2_000_000, 'Select an explicit manageable feature set before heatmap rendering')
    matrix = np.full((len(ys), len(xs)), np.nan)
    xi = {label: i for i, label in enumerate(xs)}; yi = {label: i for i, label in enumerate(ys)}
    for row in data:
        i, j = yi[row[y]], xi[row[x]]
        require(np.isnan(matrix[i, j]), 'Duplicate expression heatmap cell')
        matrix[i, j] = number(row[value])
    require(np.isfinite(matrix).all(), 'Missing heatmap cells; no imputation is performed')
    scaling = panel.get('scale', 'none')
    require(scaling in {'none', 'row_zscore'}, 'scale must be none or row_zscore')
    if scaling == 'row_zscore':
        require(matrix.shape[1] > 1, 'Row z-scores need at least two samples')
        sd = matrix.std(axis=1, ddof=1)
        require(np.all(sd > 0), 'Row z-scores are undefined for constant genes; select/remove them explicitly')
        matrix = (matrix - matrix.mean(axis=1, keepdims=True)) / sd[:, None]
    ro, row_method = clustered_order(matrix, panel, 'rows')
    co, col_method = clustered_order(matrix.T, panel, 'columns')
    heatmap_image(ax, matrix[np.ix_(ro, co)], [xs[i] for i in co], [ys[i] for i in ro],
                  panel, 'Row z-score' if scaling == 'row_zscore' else value)
    meta.update(scale=scaling, zscore_ddof=1 if scaling == 'row_zscore' else None,
                row_order=[ys[i] for i in ro], column_order=[xs[i] for i in co],
                row_clustering=row_method, column_clustering=col_method, imputation='none')
    return meta


def correlation_heatmap(ax, panel, data):
    _, matrix, samples, meta = matrix_input(data, panel)
    axis = panel.get('axis', 'samples')
    require(axis in {'samples', 'features'}, 'axis must be samples or features')
    observations = matrix if axis == 'samples' else matrix.T
    require(np.all(np.ptp(observations, axis=1) > 0), 'Correlation is undefined for constant vectors')
    method = panel.get('method', 'pearson')
    require(method in {'pearson', 'spearman'}, 'method must be pearson or spearman')
    if method == 'spearman':
        from scipy.stats import rankdata
        observations = rankdata(observations, axis=1, method='average')
    corr = np.corrcoef(observations)
    labels = samples if axis == 'samples' else meta['features']
    order, clustering = clustered_order(corr, panel, 'rows')
    style = {'vmin': -1, 'vmax': 1, 'cmap': 'RdBu_r', **panel}
    heatmap_image(ax, corr[np.ix_(order, order)], [labels[i] for i in order],
                  [labels[i] for i in order], style, f'{method.title()} r')
    meta.update(method=method, axis=axis, order=[labels[i] for i in order],
                clustering=clustering, correlation=corr.tolist(), p_values_computed=False)
    return meta


def ratio(value):
    text = str(value)
    if '/' in text:
        parts = text.split('/')
        require(len(parts) == 2, 'Gene ratio must be numeric or numerator/denominator')
        numerator, denominator = map(number, parts)
        require(denominator > 0, 'Gene ratio denominator must be positive')
        value = numerator / denominator
    result = number(value)
    require(0 <= result <= 1, 'Gene ratio must be within [0, 1]')
    return result


def enrichment(ax, panel, data):
    kind, p_label = p_kind(panel)
    term = column(panel, 'term', 'Description')
    pval = column(panel, 'p', 'p.adjust' if kind == 'adjusted' else 'pvalue')
    x = column(panel, 'x', 'GeneRatio'); count = column(panel, 'count', 'Count')
    data, meta = clean(data, [term, pval, x] + ([count] if panel['type'] == 'enrichment_dot' else []), panel)
    require(len(set(row[term] for row in data)) == len(data), 'Duplicate enrichment terms; subset a contrast/ontology explicitly')
    raw, _, _ = probability([row[pval] for row in data], panel)
    order = np.argsort(raw, kind='stable') if panel.get('sort', 'p') == 'p' else np.arange(len(data))
    require(panel.get('sort', 'p') in {'p', 'input'}, 'sort must be p or input')
    top_n = panel.get('top_n', len(data))
    require(isinstance(top_n, int) and top_n > 0, 'top_n must be a positive integer')
    chosen = [data[i] for i in order[:top_n]]
    _, strengths, clipped = probability([row[pval] for row in chosen], panel)
    x_kind = panel.get('x_kind', 'ratio')
    require(x_kind in {'ratio', 'numeric'}, 'x_kind must be ratio or numeric')
    xs = [ratio(row[x]) if x_kind == 'ratio' else number(row[x]) for row in chosen]
    ys = np.arange(len(chosen))
    if panel['type'] == 'enrichment_dot':
        counts = np.array([number(row[count]) for row in chosen])
        require(np.all(counts > 0) and np.all(counts == np.floor(counts)), 'Enrichment counts must be positive integers')
        if x_kind == 'ratio':
            require(all(value > 0 for value in xs), 'Positive enrichment counts require positive gene ratios')
        sizes = 120 * counts / counts.max()
        im = ax.scatter(xs, ys, s=sizes, c=strengths, cmap=panel.get('cmap', 'viridis'), linewidths=.3, edgecolors='#444444')
        # A compact area legend is kept outside the axes, below the colorbar.
        for value in sorted(set([float(counts.min()), float(counts.max())])):
            ax.scatter([], [], s=120 * value / counts.max(), c='#777777', label=f'{value:g}')
        ax.legend(title='Count', loc='upper left', bbox_to_anchor=(1.03, .38),
                  fontsize=5.5, title_fontsize=6, handletextpad=.3, borderaxespad=0)
        colorbar(ax, im, f'-log10({p_label})', y=.55, height=.45)
    else:
        norm = mpl.colors.Normalize(float(strengths.min()), float(strengths.max()) if np.ptp(strengths) else float(strengths.max()) + 1)
        cmap = mpl.colormaps[panel.get('cmap', 'viridis')]
        ax.barh(ys, xs, color=cmap(norm(strengths)), height=.65)
        colorbar(ax, mpl.cm.ScalarMappable(norm=norm, cmap=cmap), f'-log10({p_label})')
    labels = [textwrap.fill(str(row[term]), width=int(panel.get('wrap', 22))) for row in chosen]
    ax.set_yticks(ys, labels, fontsize=6)
    ax.invert_yaxis(); ax.set_xlabel(panel.get('xlabel', 'Gene ratio' if x_kind == 'ratio' else x))
    meta.update(p_kind=kind, p_column=pval, selected_terms=[row[term] for row in chosen],
                omitted_by_top_n=max(0, len(data) - top_n), clipped_p_values=clipped,
                size_encoding='area proportional to supplied count' if panel['type'] == 'enrichment_dot' else None)
    return meta


def gsea(ax, panel, data):
    rank = column(panel, 'rank', 'rank'); es = column(panel, 'es', 'running_es')
    hit = column(panel, 'hit', 'hit'); metric = panel.get('metric')
    data, meta = clean(data, [rank, es, hit] + ([metric] if metric else []), panel)
    require(panel.get('ranking_method') and panel.get('gene_set'), 'GSEA requires gene_set and ranking_method metadata')
    data = sorted(data, key=lambda row: number(row[rank]))
    xs = np.array([number(row[rank]) for row in data]); ys = np.array([number(row[es]) for row in data])
    require(np.all(xs >= 0) and np.all(np.diff(xs) > 0), 'GSEA ranks must be unique, nonnegative and increasing')
    hits = np.array([number(row[hit]) for row in data])
    require(np.all(np.isin(hits, [0, 1])), 'GSEA hit must be 0 or 1')
    ax.axhline(0, color='#999999', lw=.6)
    ax.plot(xs, ys, color=PALETTE[2], lw=1.2)
    inset = ax.inset_axes([0, .04, 1, .10])
    inset.vlines(xs[hits == 1], 0, 1, color='#333333', lw=.5)
    inset.set(xlim=(xs.min(), xs.max()), ylim=(0, 1)); inset.axis('off')
    ax.set(xlabel='Rank in ordered gene list', ylabel='Running enrichment score')
    ax.margins(y=.25)
    meta.update(gene_set=panel['gene_set'], ranking_method=panel['ranking_method'],
                enrichment_computed=False, displayed_hits=int(hits.sum()),
                peak_supplied_es=float(ys[np.argmax(np.abs(ys))]))
    if metric:
        meta['rank_metric_range'] = [min(number(row[metric]) for row in data), max(number(row[metric]) for row in data)]
        meta['warnings'].append('Rank metric retained in provenance; compact GSEA panel displays supplied running ES and hit ticks only')
    return meta


def marker_dot(ax, panel, data):
    gene = column(panel, 'gene', 'gene'); group = column(panel, 'group', 'group')
    mean = column(panel, 'mean', 'mean'); fraction = column(panel, 'fraction', 'fraction')
    data, meta = clean(data, [gene, group, mean, fraction], panel)
    require(panel.get('expression_scale') and panel.get('fraction_definition') and panel.get('mean_definition'),
            'Document expression_scale, mean_definition and fraction_definition for marker dots')
    genes = ordered([row[gene] for row in data], panel.get('gene_order'))
    groups = ordered([row[group] for row in data], panel.get('order'))
    require(len({(row[gene], row[group]) for row in data}) == len(data), 'Duplicate marker gene/group cell')
    require(len(data) == len(genes) * len(groups), 'Marker dot table must contain the complete gene/group grid; missing does not mean zero')
    fractions = np.array([number(row[fraction]) for row in data])
    require(np.all((fractions >= 0) & (fractions <= 1)), 'Marker fractions must be within [0, 1], not percentages')
    xs = [genes.index(row[gene]) for row in data]; ys = [groups.index(row[group]) for row in data]
    means = [number(row[mean]) for row in data]
    im = ax.scatter(xs, ys, s=120 * fractions, c=means, cmap=panel.get('cmap', 'viridis'), linewidths=0)
    ax.set_xticks(range(len(genes)), genes, rotation=panel.get('rotation', 45), ha='right')
    ax.set_yticks(range(len(groups)), groups)
    ax.set(xlim=(-.6, len(genes) - .4), ylim=(len(groups) - .4, -.6))
    ax.tick_params(length=0, labelsize=6)
    colorbar(ax, im, panel.get('color_label', 'Mean expression'), y=.55, height=.45)
    for size in [.25, .5, 1]:
        ax.scatter([], [], s=120 * size, c='#777777', label=f'{size:.0%}')
    ax.legend(title='Expressing', loc='upper left', bbox_to_anchor=(1.03, .38),
              fontsize=5.5, title_fontsize=6, handletextpad=.3, borderaxespad=0)
    meta.update(expression_scale=panel['expression_scale'], mean_definition=panel['mean_definition'],
                fraction_definition=panel['fraction_definition'],
                size_encoding='area proportional to supplied expressing fraction', gene_order=genes, group_order=groups)
    return meta


def composition(ax, panel, data):
    sample = column(panel, 'x', 'sample'); group = column(panel, 'group', 'cell_type')
    value = column(panel, 'value', 'fraction')
    data, meta = clean(data, [sample, group, value], panel)
    samples = ordered([row[sample] for row in data], panel.get('sample_order'))
    groups = ordered([row[group] for row in data], panel.get('order'))
    require(len({(row[sample], row[group]) for row in data}) == len(data), 'Duplicate composition sample/group cell')
    require(len(data) == len(samples) * len(groups), 'Composition requires a complete grid; provide explicit zeros for absent categories')
    lookup = {(row[sample], row[group]): number(row[value]) for row in data}
    matrix = np.array([[lookup[(s, g)] for s in samples] for g in groups])
    require(np.all(matrix >= 0), 'Composition values must be nonnegative')
    totals = matrix.sum(axis=0)
    mode = panel.get('input_kind', 'fraction')
    require(mode in {'fraction', 'count'}, 'input_kind must be fraction or count')
    if mode == 'count':
        require(np.all(matrix == np.floor(matrix)) and np.all(totals > 0), 'Counts must be nonnegative integers with positive sample totals')
        matrix = matrix / totals
    else:
        require(np.all(matrix <= 1) and np.allclose(totals, 1, atol=1e-6, rtol=0),
                'Fractions must sum to 1 per sample; no silent normalization')
    bottom = np.zeros(len(samples))
    for i, group_label in enumerate(groups):
        ax.bar(range(len(samples)), matrix[i], bottom=bottom, color=color(i), width=.7, label=group_label)
        bottom += matrix[i]
    ax.set_xticks(range(len(samples)), samples, rotation=panel.get('rotation', 45), ha='right')
    ax.set(ylim=(0, 1), ylabel='Cell fraction')
    ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1), fontsize=5.5, borderaxespad=0)
    meta.update(input_kind=mode, normalized_from_counts=mode == 'count',
                sample_totals=totals.tolist(), sample_order=samples, group_order=groups)
    return meta


def forest(ax, panel, data):
    term = column(panel, 'term', 'term'); estimate = column(panel, 'estimate', 'estimate')
    lower = column(panel, 'lower', 'lower'); upper = column(panel, 'upper', 'upper')
    data, meta = clean(data, [term, estimate, lower, upper], panel)
    require(panel.get('effect_measure') and panel.get('confidence_level'),
            'Forest plots require effect_measure and confidence_level provenance')
    level = number(panel['confidence_level']); require(0 < level < 1, 'confidence_level must be within (0, 1)')
    require(len(set(row[term] for row in data)) == len(data), 'Duplicate forest terms')
    vals = np.array([[number(row[field]) for field in (estimate, lower, upper)] for row in data])
    center, lo, hi = vals.T
    require(np.all(lo <= center) and np.all(center <= hi), 'Confidence intervals must contain their estimates')
    scale = panel.get('effect_scale')
    require(scale in {'ratio', 'difference'}, 'Explicit effect_scale must be ratio or difference')
    if scale == 'ratio':
        require(np.all(vals > 0), 'Ratio effects and intervals must be positive')
        ax.set_xscale('log')
    ax.axvline(1 if scale == 'ratio' else 0, color='#999999', ls='--', lw=.7)
    ax.errorbar(center, np.arange(len(data)), xerr=[center - lo, hi - center],
                fmt='s', color=PALETTE[0], ms=3, capsize=2, lw=.8)
    ax.set_yticks(range(len(data)), [row[term] for row in data], fontsize=6)
    ax.invert_yaxis(); ax.set_xlabel(f"{panel['effect_measure']} ({level * 100:g}% CI)")
    meta.update(effect_measure=panel['effect_measure'], effect_scale=scale,
                confidence_level=level, estimates_and_intervals='supplied; no model fit')
    return meta


def curves(ax, panel, data):
    typ = panel['type']; group = panel.get('group')
    x = column(panel, 'x', 'time' if typ == 'survival' else 'fpr' if typ == 'roc' else 'recall')
    y = column(panel, 'y', 'survival' if typ == 'survival' else 'tpr' if typ == 'roc' else 'precision')
    lower, upper, censor = panel.get('lower'), panel.get('upper'), panel.get('censor')
    require(bool(lower) == bool(upper), 'Supply both lower and upper confidence limits or neither')
    extra = ([lower, upper] if lower else []) + ([censor] if censor else [])
    data, meta = clean(data, [x, y] + ([group] if group else []) + extra, panel)
    if typ == 'survival':
        require(panel.get('time_unit') and panel.get('estimator'), 'Survival curves require time_unit and estimator metadata')
    else:
        require(panel.get('evaluation'), 'ROC/PR curves require evaluation split, positive class and source metadata')
    labels = ordered([row[group] if group else 'Curve' for row in data], panel.get('order'))
    for index, label in enumerate(labels):
        selected = [row for row in data if not group or row[group] == label]
        # Stable x sort preserves vertical ROC and survival steps at tied positions.
        selected = sorted(selected, key=lambda row: number(row[x]))
        xs = np.array([number(row[x]) for row in selected]); ys = np.array([number(row[y]) for row in selected])
        require(len(xs) >= 2 and np.all(xs >= 0), 'Each curve needs at least two nonnegative x coordinates')
        require(np.all((ys >= 0) & (ys <= 1)), 'Survival/rate values must be within [0, 1]')
        if typ == 'survival':
            require(np.all(np.diff(ys) <= 1e-10), 'Survival probability cannot increase over time')
        else:
            require(np.all(xs <= 1), 'ROC/PR x coordinates must be within [0, 1]')
            if typ == 'roc':
                require(np.all(np.diff(ys) >= -1e-10), 'TPR must not decrease as FPR increases')
        drawstyle = 'steps-post' if typ in {'survival', 'pr'} else 'default'
        ax.plot(xs, ys, color=color(index), label=label, lw=1.1, drawstyle=drawstyle)
        if lower:
            lo = np.array([number(row[lower]) for row in selected]); hi = np.array([number(row[upper]) for row in selected])
            require(np.all((lo >= 0) & (lo <= ys) & (hi >= ys) & (hi <= 1)), 'Invalid curve confidence bounds')
            ax.fill_between(xs, lo, hi, color=color(index), alpha=.15,
                            step='post' if typ in {'survival', 'pr'} else None)
        if censor:
            require(typ == 'survival', 'Censor marks are only supported on supplied survival curves')
            flags = np.array([number(row[censor]) for row in selected])
            require(np.all(np.isin(flags, [0, 1])), 'censor must be 0 or 1')
            ax.plot(xs[flags == 1], ys[flags == 1], '+', c=color(index), ms=4)
    if typ == 'survival':
        ax.set(xlabel=f"Time ({panel['time_unit']})", ylabel='Survival probability', ylim=(0, 1.03))
    else:
        ax.set(xlim=(0, 1), ylim=(0, 1.03),
               xlabel='False positive rate' if typ == 'roc' else 'Recall',
               ylabel='True positive rate' if typ == 'roc' else 'Precision')
        if typ == 'roc':
            ax.plot([0, 1], [0, 1], ls='--', color='#999999', lw=.6)
        elif 'baseline_prevalence' in panel:
            prevalence = number(panel['baseline_prevalence'])
            require(0 <= prevalence <= 1, 'baseline_prevalence must be within [0, 1]')
            ax.axhline(prevalence, ls='--', color='#999999', lw=.6)
    if group:
        if panel.get('legend_outside', True):
            ax.legend(loc='upper left', bbox_to_anchor=(1.03, 1), fontsize=5.5, borderaxespad=0)
        else:
            ax.legend(loc=panel.get('legend_loc', 'best'), fontsize=5.5)
    meta.update(curves=labels, statistical_analysis='supplied curves only; no fitting, AUC, log-rank or CI computation',
                estimator=panel.get('estimator'), evaluation=panel.get('evaluation'),
                time_unit=panel.get('time_unit'), curve_order='stable ascending x; ties preserved')
    return meta


def memberships(data, panel):
    item = column(panel, 'item', 'item'); field = column(panel, 'set', 'set')
    data, meta = clean(data, [item, field], panel)
    require(len({(row[item], row[field]) for row in data}) == len(data), 'Duplicate item/set membership')
    sets = ordered([row[field] for row in data], panel.get('order'))
    lookup = {}
    for row in data:
        lookup.setdefault(row[item], set()).add(row[field])
    counts = Counter(tuple(label in labels for label in sets) for labels in lookup.values())
    meta.update(set_order=sets, unique_items=len(lookup),
                set_sizes={label: sum(label in labels for labels in lookup.values()) for label in sets},
                intersection_semantics='exclusive: exact membership within all supplied sets')
    return sets, counts, meta


def upset(ax, panel, data):
    sets, counts, meta = memberships(data, panel)
    require(2 <= len(sets) <= 12, 'UpSet template supports 2-12 sets; use custom layout beyond this')
    intersections = sorted(counts, key=lambda key: (-counts[key], key))
    top_n = panel.get('top_n', len(intersections))
    require(isinstance(top_n, int) and top_n > 0, 'top_n must be a positive integer')
    shown = intersections[:top_n]
    # Main axes hold counts; membership matrix is a subordinate inset.
    ax.bar(range(len(shown)), [counts[key] for key in shown], color=PALETTE[0], width=.65)
    ax.set(ylabel='Intersection size', xticks=[])
    matrix = ax.inset_axes([0, -.40, 1, .32])
    for j, key in enumerate(shown):
        members = np.flatnonzero(key)
        matrix.scatter([j] * len(sets), range(len(sets)), s=9, color='#DDDDDD', linewidths=0)
        matrix.scatter([j] * len(members), members, s=14, color='#333333', linewidths=0)
        if len(members) > 1:
            matrix.plot([j, j], [members.min(), members.max()], c='#333333', lw=.8)
    matrix.set(xlim=(-.6, len(shown) - .4), ylim=(len(sets) - .5, -.5), xticks=[])
    matrix.set_yticks(range(len(sets)), sets, fontsize=6); matrix.tick_params(length=0)
    for spine in matrix.spines.values():
        spine.set_visible(False)
    meta.update(displayed_intersections=[{'members': [s for s, flag in zip(sets, key) if flag], 'count': counts[key]} for key in shown],
                omitted_intersections=max(0, len(intersections) - top_n),
                omitted_items=sum(counts[key] for key in intersections[top_n:]))
    return meta


def venn(ax, panel, data):
    sets, counts, meta = memberships(data, panel)
    require(len(sets) in {2, 3}, 'Venn template supports exactly 2 or 3 sets; use UpSet for larger collections')
    # Keep the main panel geometry comparable to its neighbors; circles live in
    # a physically square child axes instead of shrinking the main plot axes.
    ax.axis('off')
    box = ax.get_position()
    ratio = box.width * ax.figure.get_figwidth() / (box.height * ax.figure.get_figheight())
    width, height = (1 / ratio, 1) if ratio > 1 else (1, ratio)
    ax = ax.inset_axes([(1 - width) / 2, (1 - height) / 2, width, height])
    ax.axis('off'); ax.set_aspect('equal'); ax.set(xlim=(-1.6, 1.6), ylim=(-1.6, 1.6))
    centers = [(-.45, 0), (.45, 0)] if len(sets) == 2 else [(-.45, .35), (.45, .35), (0, -.4)]
    for index, (center, label) in enumerate(zip(centers, sets)):
        ax.add_patch(Circle(center, .85, facecolor=color(index), edgecolor=color(index), alpha=.25, lw=.8))
        ax.text(center[0] * 2.4, center[1] + (.98 if index < 2 else -1.03), label,
                ha='center', va='center', fontsize=6)
    positions = {(1, 0): (-.85, 0), (0, 1): (.85, 0), (1, 1): (0, 0)} if len(sets) == 2 else {
        (1, 0, 0): (-.8, .65), (0, 1, 0): (.8, .65), (0, 0, 1): (0, -.9),
        (1, 1, 0): (0, .65), (1, 0, 1): (-.45, -.25), (0, 1, 1): (.45, -.25), (1, 1, 1): (0, .1)}
    for key, position in positions.items():
        ax.text(*position, str(counts.get(key, 0)), ha='center', va='center', fontsize=7)
    meta['warnings'].append('Venn regions are schematic, not area-proportional; counts are exact')
    meta['area_proportional'] = False
    return meta


def draw_panel(ax, panel, data):
    typ = panel['type']
    dispatch = {'volcano': differential, 'ma': differential,
                'box': distribution, 'violin': distribution, 'pca': pca,
                'embedding': embedding, 'expression_heatmap': expression_heatmap,
                'correlation_heatmap': correlation_heatmap,
                'enrichment_dot': enrichment, 'enrichment_bar': enrichment,
                'gsea': gsea, 'marker_dot': marker_dot, 'composition': composition,
                'forest': forest, 'survival': curves, 'roc': curves, 'pr': curves,
                'upset': upset, 'venn': venn}
    require(typ in dispatch, f'Unsupported bioinformatics panel: {typ}')
    result = dispatch[typ](ax, panel, data)
    if ax.get_xscale() == 'log':
        ax.xaxis.set_major_locator(mpl.ticker.LogLocator(base=10, subs=(1, 2, 5) if typ == 'forest' else (1,)))
        ax.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda value, position: f'{value:g}'))
        ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    for key in ('xlabel', 'ylabel', 'title'):
        if key in panel:
            getattr(ax, 'set_' + key)(panel[key], **({'fontsize': 7} if key == 'title' else {}))
    for key in ('xlim', 'ylim'):
        if key in panel:
            limits = panel[key]
            require(len(limits) == 2 and number(limits[0]) < number(limits[1]), f'Invalid {key}')
            getattr(ax, 'set_' + key)(*limits)
    result['panel_type'] = typ
    return result
