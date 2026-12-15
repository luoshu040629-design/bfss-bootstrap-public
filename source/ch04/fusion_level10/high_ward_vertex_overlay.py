"""Install a hash-checked source-only vertex overlay on a frozen reader."""
import hashlib,json
from pathlib import Path


def install(symbols,directory):
    root=Path(directory);index_path=root/'vertex-overlay-index.json'
    def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
    result=json.loads((root/'result.json').read_text())
    assert result['Passed'] and sha(index_path)==result['IndexSHA256']
    index=json.loads(index_path.read_text())
    assert index['Passed'] and index['NoPhysicalCoordinateChanged']
    gauge=json.loads((symbols.root/'radical-gauge-result.json').read_text())
    assert gauge['Passed'] and index['GaugeSHA256']==gauge['OutputSHA256']
    records={d['ID']:d for d in index['Artifacts']};cache={};original=symbols.vertex
    protected={ident for ident in records if any(name.endswith('vertices/'+ident+'.json') for name in symbols.index)}
    def vertex(ident):
        if ident not in records or ident in protected:return original(ident)
        if ident not in cache:
            record=records[ident];path=root/record['Path']
            assert path.resolve().is_relative_to(root.resolve()) and sha(path)==record['OutputSHA256']
            data=json.loads(path.read_text());spec=record['Vertex']
            assert data['ExactPositiveSquareRootReplay'] and data['SourceWXFSHA256']==record['SourceWXFSHA256']
            assert data['Input']==[spec['A'],spec['B']] and data['Output']==spec['C']
            assert data['CoefficientField']=='Q(i,sqrt(2))'
            # Parsing every catalog entry rules out an unhandled radical;
            # the producer has already replayed every exact scale factor.
            symbols.catalog(data);cache[ident]=data
        return cache[ident]
    symbols.vertex=vertex
    specs={(d['Vertex']['Group'],tuple(d['Vertex']['A']),tuple(d['Vertex']['B']),tuple(d['Vertex']['C'])):d['ID'] for d in records.values()}
    return dict(Vertices=specs,Complete=index['Complete'],MissingKeys=index['MissingKeys'],IndexSHA256=sha(index_path))
