"""Load only the frozen components needed for exact multiplier construction.

The legacy generic initializer derives weight profiles for every large
vertex. Component recursion and Q assembly do not use that catalogue.
Reusing their unmodified implementations avoids expanding unrelated data.
"""
import hashlib,importlib.util,json,types
from functools import lru_cache
from pathlib import Path

class FrozenQSources:
    # The frozen generator method uses lru_cache, so its receiver must retain
    # object identity/hashability (SimpleNamespace is unhashable).
    pass

@lru_cache(None)
def load_frozen_q_sources(root,source_hashes_json):
    root=Path(root)
    for name,h in json.loads(source_hashes_json).items():
        assert hashlib.sha256((root/name).read_bytes()).hexdigest()==h,('Frozen source hash',name)
    spec=importlib.util.spec_from_file_location('high_ward_frozen_kernel_once',root/'ward-product-kernel-v2.py')
    K=importlib.util.module_from_spec(spec);spec.loader.exec_module(K)
    sym=K.Symbols.__new__(K.Symbols)
    sym.root=root;sym.cache={};sym.catalogs={};sym.cg={};sym.matrices={};sym.polys={};sym.weights={};sym.rho={}
    gate=json.loads((root/'rational-gauge-v2-result.json').read_text());index=root/'rational-gauge-v2-index.json'
    assert gate['Passed'] and K.S.G.sha(index)==gate['IndexSHA256']
    sym.index={x['Path']:x for x in json.loads(index.read_text())['Artifacts']}
    gate=json.loads((root/'ward-vertex-gauge-result.json').read_text());index=root/'ward-rational-vertices-index.json'
    assert gate['Passed'] and K.S.G.sha(index)==gate['IndexSHA256']
    sym.index.update({x['Path']:x for x in json.loads(index.read_text())['Artifacts']})
    sym.primitive=sym.read('rationalized-v2-primitive-operators.json')
    # This object intentionally exposes only generator(), symbols and root.
    # Projecting arbitrary highest weights still needs its separate catalogue.
    kernel=FrozenQSources();kernel.root=root;kernel.symbols=sym;kernel.legacy=K
    data=json.loads((root/'physical-ward-coordinate-Q.json').read_text())
    assert data['Passed'] and data['ExactMonomialReplay']
    kernel.coords={'Q':[(r,K.S.Q.parse(r['Coefficient'])) for r in data['Coordinates']
                        if any(K.S.Q.parse(r['Coefficient']))]}
    kernel.generator=types.MethodType(K.Kernel.generator,kernel)
    return kernel
