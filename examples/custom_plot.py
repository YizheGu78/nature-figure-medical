"""Runnable custom hexbin figure from supplied CSV; a prompt-editable example."""
import argparse
from pathlib import Path
import json
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--skill-dir', type=Path, required=True)
    parser.add_argument('--csv', type=Path, required=True)
    parser.add_argument('--x', required=True)
    parser.add_argument('--y', required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--claim', required=True)
    parser.add_argument('--journal', required=True)
    parser.add_argument('--preprocessing', required=True)
    args = parser.parse_args()
    sys.path.insert(0, str(args.skill_dir / 'scripts'))
    import medical
    rows = medical.rows(args.csv)
    medical.require(rows and all(args.x in row and args.y in row for row in rows), 'Missing x/y input columns')
    xs = [medical.num(row[args.x]) for row in rows]
    ys = [medical.num(row[args.y]) for row in rows]
    fig, ax = medical.plt.subplots(figsize=(140 / 25.4, 110 / 25.4))
    fig.subplots_adjust(left=.18, right=.78, bottom=.18, top=.88)
    artist = ax.hexbin(xs, ys, gridsize=20, mincnt=1, cmap='viridis', linewidths=0)
    ax.set(xlabel=args.x, ylabel=args.y)
    cax = ax.inset_axes([1.04, 0, .045, 1])
    fig.colorbar(artist, cax=cax, label='Observation count')
    result = medical.export_custom(
        fig, axes=[ax], panel_ids=['a'], source=__file__, out=args.out,
        provenance={'claim': args.claim, 'journal': args.journal,
                    'sources': [str(args.csv)], 'preprocessing': args.preprocessing,
                    'statistics': {'test': 'none', 'binning': 'hexbin, gridsize=20, mincnt=1'}})
    print(json.dumps(result, ensure_ascii=False))
    return 0 if result['status'] == 'REVIEW_REQUIRED' else 1


if __name__ == '__main__':
    raise SystemExit(main())
