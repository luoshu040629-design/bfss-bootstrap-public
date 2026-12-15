"""Verify the declared internal source closure without importing job drivers."""
import ast
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]


def verify_import_targets(data):
    """Resolve imported packages/submodules as well as their declared root.

    A root-package edge alone cannot prove that ``from package import sdp``
    works. Check the imported child whenever the package does not export it.
    This is a static check and never imports executable cluster workers.
    """
    aliases={'su3_full_20261121': ROOT/'source/ch04/full_color_rotation',
             'full_color_rotation': ROOT/'source/ch04/full_color_rotation',
             'bfss': ROOT/'source/ch04/full_color_rotation/vendor/bfss'}
    external=set(data['external_python'])
    records={}
    for edge in data['internal']:
        if edge.get('line'):
            records.setdefault((edge['source'],edge['line']),[]).append(edge)

    def module_at(path):
        if path.with_suffix('.py').is_file():return path.with_suffix('.py')
        if (path/'__init__.py').is_file():return path/'__init__.py'
        return None

    def resolve(path,node,name,level=0):
        if level:
            base=path.parent
            for _ in range(level-1):base=base.parent
            return module_at(base.joinpath(*name.split('.'))) if name else base/'__init__.py'
        parts=name.split('.')
        rooted=module_at(ROOT.joinpath(*parts))
        if rooted:return rooted
        if parts[0] in aliases:return module_at(aliases[parts[0]].joinpath(*parts[1:]))
        local=module_at(path.parent.joinpath(*parts))
        if local:return local
        relative=path.relative_to(ROOT).as_posix()
        for edge in records.get((relative,node.lineno),[]):
            target=ROOT/edge['target']
            if target.stem==parts[0] and len(parts)==1:return target
            if target.name=='__init__.py':
                exact=module_at(target.parent.joinpath(*parts[1:]))
                if exact:return exact
        return None

    count=0
    children=0
    for folder in ('source','tools'):
        for path in (ROOT/folder).rglob('*.py'):
            if '__pycache__' in path.parts:continue
            tree=ast.parse(path.read_text(encoding='utf-8-sig'))
            relative=path.relative_to(ROOT).as_posix()
            for node in ast.walk(tree):
                if not isinstance(node,(ast.Import,ast.ImportFrom)):continue
                names=[a.name for a in node.names] if isinstance(node,ast.Import) else [node.module or '']
                for name in names:
                    level=node.level if isinstance(node,ast.ImportFrom) else 0
                    if not level and name.split('.')[0] in external|sys.stdlib_module_names:continue
                    target=resolve(path,node,name,level)
                    assert target and target.is_file(),(relative,node.lineno,'module',name)
                    count+=1
                    if isinstance(node,ast.ImportFrom) and target.name=='__init__.py':
                        package=ast.parse(target.read_text(encoding='utf-8-sig'))
                        exported={}
                        for item in ast.walk(package):
                            if isinstance(item,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef)):
                                exported[item.name]=True
                            elif isinstance(item,ast.Name) and isinstance(item.ctx,ast.Store):
                                exported[item.id]=True
                            elif isinstance(item,(ast.Import,ast.ImportFrom)):
                                exported.update({a.asname or a.name.split('.')[0]:True for a in item.names})
                        for alias in node.names:
                            if alias.name=='*' or alias.name in exported:continue
                            child=module_at(target.parent/alias.name)
                            assert child,(relative,node.lineno,'package child',name,alias.name)
                            children+=1
    return dict(ResolvedInternalImportStatements=count,ResolvedPackageChildImports=children)


def verify():
    data=json.loads((ROOT/'DEPENDENCIES.json').read_text(encoding='utf-8'))
    assert not data['unresolved_python'],data['unresolved_python']
    assert not data['source_reference_review'],data['source_reference_review']
    covered=set()
    for edge in data['internal']:
        for key in ('source','target'):
            path=(ROOT/edge[key]).resolve()
            assert path.is_relative_to(ROOT) and path.is_file(),edge
        if edge.get('line'):covered.add((edge['source'],edge['line']))
    allowed=set(data['external_python'])
    modules=0
    for folder in ('source','tools'):
        for path in (ROOT/folder).rglob('*.py'):
            if '__pycache__' in path.parts:continue
            relative=path.relative_to(ROOT).as_posix()
            tree=ast.parse(path.read_text(encoding='utf-8-sig'),filename=relative)
            modules+=1
            for node in ast.walk(tree):
                if not isinstance(node,(ast.Import,ast.ImportFrom)):continue
                if isinstance(node,ast.ImportFrom) and node.level:
                    assert (relative,node.lineno) in covered,(relative,node.lineno)
                    continue
                names=([a.name for a in node.names] if isinstance(node,ast.Import) else [node.module or ''])
                for name in names:
                    first=name.split('.')[0]
                    assert first in sys.stdlib_module_names or first in allowed or (relative,node.lineno) in covered,(relative,node.lineno,name)
    calculations=json.loads((ROOT/'CALCULATIONS.json').read_text(encoding='utf-8'))
    for workflow in calculations['workflows']:
        for entry in workflow['entrypoints']:assert (ROOT/entry).is_file(),(workflow['id'],entry)
        for directory in workflow['python_paths']:assert (ROOT/directory).is_dir(),directory
    targets=verify_import_targets(data)
    return dict(Passed=True,PythonModules=modules,InternalEdges=len(data['internal']),
                Workflows=len(calculations['workflows']),UnresolvedPythonImports=0,
                UnresolvedExplicitSourceReferences=0,
                **targets,
                ExternalRuntimesAndGeneratedInputsListedSeparately=True)


if __name__=='__main__':print(json.dumps(verify(),indent=2))
