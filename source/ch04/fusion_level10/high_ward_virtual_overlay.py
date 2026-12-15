"""Read the existing exact virtual psi^4 covariants as auxiliary sources."""
import hashlib,json


def install(symbols):
    root=symbols.root
    def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
    result=json.loads((root/'virtual-psi4-gauge-result.json').read_text());path=root/'virtual-psi4-rational-index.json'
    assert result['Passed'] and sha(path)==result['IndexSHA256']
    index=json.loads(path.read_text());gpath=root/'virtual-psi4-rational-gauge.json'
    assert sha(gpath)==index['GaugeSHA256']
    gauge=json.loads(gpath.read_text());original=json.loads((root/'radical-gauge-result.json').read_text())
    assert original['Passed'] and gauge['OriginalGaugeSHA256']==original['OutputSHA256']
    records={d['Path']:d for d in index['Artifacts']}
    assert not set(records)&set(symbols.index)
    symbols.index.update(records);old_vertex=symbols.vertex;old_sector=symbols.sector
    def load(kind,ident,fallback):
        name='rationalized-virtual-psi4-'+kind+'/'+ident+'.json'
        if name not in records:return fallback(ident)
        data=symbols.read(name)
        assert data['ExactPositiveSquareRootReplay'] and data['CoefficientField']=='Q(i,sqrt(2))'
        return data
    symbols.vertex=lambda ident:load('vertices',ident,old_vertex)
    symbols.sector=lambda ident:load('sectors',ident,old_sector)
    sectors=[]
    for name in records:
        if name.startswith('rationalized-virtual-psi4-sectors/'):
            data=symbols.read(name)
            sectors.append({key:data[key] for key in ['ID','Color','Spin','PBWRows']})
    return dict(IndexSHA256=sha(path),GaugeSHA256=index['GaugeSHA256'],NoPhysicalGramRowAdded=True,Sectors=sectors)
