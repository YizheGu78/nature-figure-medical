"""Run the pinned upstream SVG audit without changing its verified source."""
import math
import runpy
from pathlib import Path

if __name__ == '__main__':
    # Pinned upstream 2d9b0f4 uses math in rotate transforms without importing it.
    runpy.run_path(str(Path(__file__).resolve().parents[1]/'vendor/scripts/audit_svg_schematic.py'),
                   run_name='__main__', init_globals={'math': math})
