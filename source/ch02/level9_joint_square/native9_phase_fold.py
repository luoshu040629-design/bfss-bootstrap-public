"""Exact signed-permutation removal of duplicate realification copies."""
import hashlib,json,re
from pathlib import Path
PREFIX=re.compile(br'^\{"I":(\d+),"J":(\d+),"Terms":')
NUMERATOR=re.compile(br'(\[\d+,")(-?\d+)(","\d+"\])')
def negative(data):
    if data is None:return None
    return NUMERATOR.sub(lambda m:m.group(1)+(m.group(2)[1:] if m.group(2).startswith(b'-') else b'-'+m.group(2))+m.group(3),data)
def fold(path):
    path=Path(path);blob=path.read_bytes();lines=blob.splitlines(keepends=True);header=json.loads(lines[0]);n=header['Dimension'];assert n%2==0;m=n//2;original=header['OriginalDimension']//2;principal=header['OriginalPrincipalCoordinates'];assert principal[m:]==[j+original for j in principal[:m]]
    entries={};adj=[[] for unused in range(m)]
    for line in lines[1:]:
        match=PREFIX.match(line);assert match;i,j=map(int,match.groups());assert 1<=i<=j<=n and (i,j) not in entries;entries[i,j]=line[match.end():];a,b=(i-1)%m,(j-1)%m;p=int(i>m)^int(j>m);adj[a].append((b,p));adj[b].append((a,p))
    colors=[None]*m
    for seed in range(m):
        if colors[seed] is not None:continue
        colors[seed]=0;stack=[seed]
        while stack:
            i=stack.pop()
            for j,p in adj[i]:
                value=colors[i]^p
                if colors[j] is None:colors[j]=value;stack.append(j)
                else:assert colors[j]==value,('inconsistent-phase-parity',path.name)
    keep=[i+1+colors[i]*m for i in range(m)];other=[i+1+(1-colors[i])*m for i in range(m)];pairs=0
    def entry(i,j):return entries.get((min(i,j),max(i,j)))
    for i in range(m):
        for j in range(m):assert entry(keep[i],other[j]) is None
        for j in range(i,m):
            a,b=entry(keep[i],keep[j]),entry(other[i],other[j]);b=negative(b) if colors[i]^colors[j] else b;assert a==b,('unequal-exact-copies',path.name,i,j)
            if a is not None:pairs+=1
    proof=dict(Passed=True,SourceSHA256=hashlib.sha256(blob).hexdigest(),OriginalRealDimension=n,ReducedDimension=m,PhaseColors=colors,KeptReducedPrincipalCoordinates=keep,KeptOriginalPrincipalCoordinates=[principal[i-1] for i in keep],DiscardedReducedPrincipalCoordinates=other,DiscardedSigns=[1 if c==0 else -1 for c in colors],AllCrossEntriesExactlyZero=True,DuplicateCopiesComparedExactly=pairs,ExactIdentity='orthogonal signed permutation gives diag(A,A)',DualLift='embed dual on the kept original principal coordinates; zero elsewhere')
    inverse={j:i+1 for i,j in enumerate(keep)};kept={}
    for (i,j),suffix in entries.items():
        if i in inverse and j in inverse:a,b=sorted([inverse[i],inverse[j]]);assert (a,b) not in kept;kept[a,b]=suffix
    assert len(kept)==pairs
    backup=path.with_name(path.stem+'-unfolded'+path.suffix);assert not backup.exists();backup.write_bytes(blob);assert hashlib.sha256(backup.read_bytes()).hexdigest()==proof['SourceSHA256']
    header.update(Dimension=m,OriginalPrincipalCoordinates=proof['KeptOriginalPrincipalCoordinates'],ExactPhaseDuplicateReduction=proof,CoordinateBasisUnchanged=True)
    tmp=path.with_suffix('.phase-tmp')
    with tmp.open('wb') as stream:
        stream.write(json.dumps(header,separators=(',',':')).encode()+b'\n')
        for (i,j),suffix in sorted(kept.items()):stream.write(('{{"I":{},"J":{},"Terms":'.format(i,j)).encode()+suffix)
    tmp.replace(path);proof['FoldedSHA256']=hashlib.sha256(path.read_bytes()).hexdigest();return proof
