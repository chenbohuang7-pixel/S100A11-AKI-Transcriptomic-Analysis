"""Static release validation. Does not run sequencing analysis."""
from pathlib import Path
import ast,json,zipfile,hashlib
ROOT=Path(__file__).resolve().parents[1]
for p in list((ROOT/'code').glob('*.py'))+[ROOT/'run_analysis.py']+list((ROOT/'tests').glob('*.py')):
    ast.parse(p.read_text(encoding='utf-8'),filename=str(p))
cfg=json.loads((ROOT/'config.json').read_text());assert not cfg['annotation']['pt_kidney_clusters'] and not cfg['annotation']['injury_pt_clusters']
assert cfg['doublets']['policy']=='remove'
assert (ROOT/'code/edgeR_analysis.R').exists()
print('PASS: Python syntax, configurable annotation stages, default doublet removal, R module present')
