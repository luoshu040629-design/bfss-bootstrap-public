"""Validate complete native 512-bit checkpoint geometry without changing files."""
import hashlib
import json
import struct
from pathlib import Path


def digest(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for data in iter(lambda:f.read(4*1024**2),b''):h.update(data)
    return h.hexdigest()


def scalar(raw, at):
    size, exponent=struct.unpack_from('<iq',raw,at)
    assert -10<=size<=10, 'invalid 512-bit GMP limb count'
    count=abs(size)
    if count:
        mantissa=int.from_bytes(raw[at+12:at+12+8*count],'little')
        assert mantissa>>(64*(count-1)), 'unnormalized GMP mantissa'
        return (1 if size>0 else -1),mantissa,64*(exponent-count)
    return 0,0,0


def canonical_x(raw, variables):
    assert struct.unpack_from('<qq',raw,0)==(variables,1)
    h=hashlib.sha256()
    for i in range(variables):
        sign,mantissa,power=scalar(raw,16+92*i)
        if sign:
            trail=(mantissa&-mantissa).bit_length()-1
            data=(mantissa>>trail).to_bytes(((mantissa>>trail).bit_length()+7)//8,'little')
            h.update(struct.pack('<iqI',sign,power+trail,len(data)));h.update(data)
        else:h.update(struct.pack('<iqI',0,0,0))
    return h.hexdigest()


def validate_generation(source, generation, model, layout):
    source=Path(source);variables=model['Variables'];orders=model['Orders']
    assert layout['Orders']==orders
    count=len(layout['Nodes']);ranks=count*16
    files={};raw_x_hash=None;numeric_x_hash=None
    for rank in range(ranks):
        path=source/('checkpoint_%d_%d'%(generation,rank));before=path.stat();raw=path.read_bytes()
        assert (before.st_size,before.st_mtime_ns)==(path.stat().st_size,path.stat().st_mtime_ns), 'checkpoint shard changed during read'
        prefix=16+92*variables;assert len(raw)>=prefix
        assert struct.unpack_from('<qq',raw,0)==(variables,1)
        prefix_hash=hashlib.sha256(raw[:prefix]).hexdigest()
        if raw_x_hash is None:
            raw_x_hash=prefix_hash;numeric_x_hash=canonical_x(raw,variables)
        elif prefix_hash!=raw_x_hash:
            assert canonical_x(raw,variables)==numeric_x_hash, 'x differs across MPI shards'
        offset=prefix;rr,cc=(rank%16)%4,(rank%16)//4
        for kind in ['X','Y']:
            for block in layout['Nodes'][str(rank//16)]:
                n=orders[block];h=len(range(rr,n,4));w=len(range(cc,n,4))
                assert offset+16<=len(raw), 'truncated checkpoint matrix header'
                assert struct.unpack_from('<qq',raw,offset)==(h,w), 'native 4x4 block geometry mismatch'
                offset+=16;end=offset+92*h*w
                assert end<=len(raw), 'truncated checkpoint matrix data'
                for at in range(offset,end,92):scalar(raw,at)
                offset=end
        assert offset==len(raw), 'unexpected checkpoint suffix'
        files[path.name]=hashlib.sha256(raw).hexdigest()
    assert not (source/('checkpoint_%d_%d'%(generation,ranks))).exists()
    return dict(Files=files,Ranks=ranks,Generation=generation,CanonicalXHash=numeric_x_hash,
                AllShardDimensionsVerified=True,AllScalarsWellFormed=True)


def validate_checkpoint(source, model, layout, expected_metadata_sha=None):
    source=Path(source);metadata_sha=digest(source/'checkpoint.json')
    if expected_metadata_sha:assert metadata_sha==expected_metadata_sha
    meta=json.loads((source/'checkpoint.json').read_text())
    assert meta['options']['precision_actual']=='512' and meta['options']['procGranularity']=='16'
    current,backup=int(meta['current']),int(meta['backup'])
    assert current>=0 and backup>=0 and current!=backup, 'require two complete native generations'
    reports=[validate_generation(source,g,model,layout) for g in [current,backup]]
    files={k:v for report in reports for k,v in report['Files'].items()}
    files['block_timings']=digest(source/'block_timings')
    assert digest(source/'checkpoint.json')==metadata_sha, 'metadata changed during freeze'
    return dict(Passed=True,MetadataSHA256=metadata_sha,CurrentGeneration=current,BackupGeneration=backup,
                AllFiles=files,GenerationReports=[{k:v for k,v in r.items() if k!='Files'} for r in reports],
                ShardsVerified=2*len(layout['Nodes'])*16,AllGeometryAndScalarsVerified=True,
                NoScientificDataAltered=True)
