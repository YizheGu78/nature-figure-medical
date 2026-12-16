"""Install pinned, unmodified upstream resources; no research data is sent."""
import argparse
import hashlib
from pathlib import Path
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]
COMMIT = '2d9b0f4665526241009ac582f420a83b4f136aa0'
BASE = 'https://raw.githubusercontent.com/Yuan1z0825/nature-skills/' + COMMIT + '/'
FILES = {
 'LICENSE':'261eeb9e9f8b2b4b0d119366dda99c6fd7d35c64',
 'scripts/audit_panel_alignment.py':'ccceac328fce90e4346751e31615f5b0b6e24fca',
 'scripts/audit_pdf_text.py':'548a360ec18f0af09a32eab40fc84f5011cdcfab',
 'scripts/audit_figure_collisions.py':'4de09fe12fafc0773b8bf9eb172a6aa8ea59d218',
 'scripts/validate_figure.py':'da46146cb3320f085f9c21868a3751082cc81166',
 'scripts/audit_svg_schematic.py':'d8e0f75d3ef8ff93ac1b9248cac13fc3de71fb75',
 'references/qa-contract.md':'fb4c8d5942a5f3ccd979f4cc0a7f62f1b06759cb',
 'references/multipanel-evidence-architecture.md':'c63d21905f06b22a3845d23b82c61461e6f81fd7',
 'references/vector-schematic-workflow.md':'749534f8bdb73c5d18bc474333b7bb23b00d18d9',
 'references/vector-schematic-style-rules.md':'17a9fa6325e60c25bc3626599fa616f3967e1dda',
 'references/ai-graphical-abstract-workflow.md':'5b57c0657d3be085dfa4784cf7bacf347442fa01',
 'references/common-patterns.md':'68efbd84f625ee12d208e5c8e9c7159c82aa4a0d',
 'references/nature-article-requirements.md':'1d0e3508d6f43c987da74349aece07d2c98b3cae',
}

def blob_sha(data):
    return hashlib.sha1(f'blob {len(data)}\0'.encode() + data).hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--upstream-checkout',type=Path,help='offline source checkout at pinned commit')
    a=p.parse_args()
    for path, expected in FILES.items():
        target=ROOT/'vendor'/path
        if target.exists() and blob_sha(target.read_bytes())==expected: continue
        remote=path if path=='LICENSE' else 'skills/nature-figure/'+path
        if a.upstream_checkout:
            data=(a.upstream_checkout/remote).read_bytes()
        else:
            with urlopen(BASE+remote,timeout=30) as response: data=response.read()
        if blob_sha(data)!=expected: raise SystemExit('Upstream blob mismatch: '+path)
        target.parent.mkdir(parents=True,exist_ok=True)
        target.write_bytes(data)
    print('Installed and verified',len(FILES),'pinned upstream resources.')

if __name__=='__main__': main()
