"""Check all retained file bytes, Python syntax and the internal source graph."""
import ast,hashlib,json,runpy
from pathlib import Path
ROOT=Path(__file__).resolve().parent
rows=json.loads((ROOT/'file-manifest.json').read_text(encoding='utf-8'))
for row in rows:
    path=(ROOT/row['path']).resolve()
    assert path.is_relative_to(ROOT) and path.is_file(),row['path']
    assert hashlib.sha256(path.read_bytes()).hexdigest()==row['sha256'],row['path']
    if path.suffix=='.py':ast.parse(path.read_text(encoding='utf-8-sig'),filename=row['path'])
graph=runpy.run_path(str(ROOT/'tools/verify_dependencies.py'))['verify']()
print(json.dumps(dict(Passed=True,Files=len(rows),HashesAndPythonSyntax=True,Dependencies=graph),indent=2))
