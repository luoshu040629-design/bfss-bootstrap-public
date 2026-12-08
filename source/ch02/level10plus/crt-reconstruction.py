"""Recover rational-gauge coefficients, with an independent held-out prime.

All-original-equation GMP verification is a separate mandatory publication gate.
"""
import argparse
import hashlib
import json
import math
import os
import struct
import time
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np


def digest(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(1048576),b''):h.update(block)
    return h.hexdigest()


def rational_reconstruct(x,modulus):
    x%=modulus
    if x==0:return 0,1
    bound=math.isqrt(modulus//2);r0,r1=modulus,x;t0,t1=0,1
    while r1>bound:
        quotient=r0//r1;r0,r1=r1,r0-quotient*r1;t0,t1=t1,t0-quotient*t1
    n,d=r1,t1
    if d<0:n,d=-n,-d
    if not (0<d<=bound and abs(n)<=bound and math.gcd(abs(n),d)==1 and (n-x*d)%modulus==0):
        raise ArithmeticError('more primes required for bounded rational reconstruction')
    return n,d


def product(values):
    value=1
    for v in values:value*=v
    return value


class Reconstructor:
    def __init__(self,primes):
        self.primes=tuple(primes);self.modulus=product(primes[:-1])
        self.weights=tuple((self.modulus//p)*pow((self.modulus//p)%p,p-2,p) for p in primes[:-1])
    @lru_cache(maxsize=131072)
    def coefficient(self,residues):
        value=sum(a*w for a,w in zip(residues[:-1],self.weights))%self.modulus
        n,d=rational_reconstruct(value,self.modulus);p=self.primes[-1]
        if (n-d*residues[-1])%p:raise ArithmeticError('more primes required: held-out residue mismatch')
        return n,d


def prepare(root):
    out=root/'reduction/crt';out.mkdir(exist_ok=True);fast=root/'reduction/fast-projection'
    candidates=[json.loads(p.read_text()) for p in fast.glob('component-1-prime-*-panels.json')]
    assert len(candidates)>=8 and all(d['Passed'] and d['ReducedEchelon'] for d in candidates)
    for d in candidates:
        d.setdefault('OriginalInputPath',d['InputPath']);d.setdefault('OriginalInputSHA256',d['InputSHA256']);d.setdefault('BasisCoordinates','original-real')
    candidates.sort(key=lambda d:-d['Prime']);reference=candidates[0]
    assert all(d['Rank']==reference['Rank'] and d['Pivots']==reference['Pivots'] and d['OriginalFreeCoordinateIndices']==reference['OriginalFreeCoordinateIndices'] and d['OriginalInputSHA256']==reference['OriginalInputSHA256'] for d in candidates)
    assert digest(reference['OriginalInputPath'])==reference['OriginalInputSHA256']
    checked_inputs={}
    for d in candidates:
        if d['InputPath'] not in checked_inputs:checked_inputs[d['InputPath']]=digest(d['InputPath'])
        assert checked_inputs[d['InputPath']]==d['InputSHA256']
    independent=fast/'component-1-prime-786241-adaptive.json'
    independent_report=json.loads(independent.read_text());assert independent_report['Passed'] and independent_report['Pivots']==reference['Pivots']
    cpp_basis=Path(str(independent)+'.basis.bin');panel_basis=Path(str(fast/'component-1-prime-786241-panels.json')+'.basis.bin')
    assert digest(cpp_basis)==digest(panel_basis),'independent full C++/BLAS RREF coefficients differ'
    candidates=[d for d in candidates if d['Prime']!=786241]+[next(d for d in candidates if d['Prime']==786241)]
    gauge=json.loads((fast/'component-1-gauge.json').read_text());assert gauge['ExactRationalGauge'] and gauge['IntrinsicFieldRank']==0
    generators=gauge['Generators'];mask_count=1<<len(generators);maximum=123082
    masks=np.zeros(maximum+1,dtype=np.int64)
    for j,m in gauge['VariableWeightMasks']:masks[j]=m
    weights=[product(g for bit,g in enumerate(generators) if mask&(1<<bit)) for mask in range(mask_count)]
    free=reference['OriginalFreeCoordinateIndices'];slots=np.full(maximum+1,-1,dtype=np.int32)
    for i,j in enumerate(free):slots[j]=i
    slots[0]=len(free)
    np.save(out/'native-weight-masks.npy',masks);np.save(out/'native-free-slots.npy',slots);np.save(out/'pivot-rows-columns.npy',np.asarray(reference['Pivots'],dtype=np.int64))
    artifacts=[]
    for d in candidates:
        p=d['Prime'];path=Path(str(fast/('component-1-prime-{}-panels.json'.format(p)))+'.basis.bin')
        if p==786241:path=cpp_basis
        # One sequential read avoids millions of tiny seek/read operations on
        # the shared filesystem. Only one prime's binary is resident at a time.
        offsets=[];binary=path.read_bytes();position=16
        marker,prime,rank=struct.unpack_from('<IIQ',binary,0);assert marker==0x01020304 and prime==p and rank==reference['Rank']
        for expected in reference['Pivots']:
            offsets.append(position);row,column,length=struct.unpack_from('<QIQ',binary,position);assert [row,column]==expected;position+=20+length*8
        assert position==len(binary);binary_hash=hashlib.sha256(binary).hexdigest();del binary
        np.save(out/('offsets-{}.npy'.format(p)),np.asarray(offsets,dtype=np.int64))
        roots={int(g):int(v) for g,v in d['Roots'].items()};square_roots=np.ones(mask_count,dtype=np.int64)
        if d['BasisCoordinates']=='original-real':
            for mask in range(1,mask_count):
                bit=(mask&-mask).bit_length()-1;square_roots[mask]=int(square_roots[mask^(1<<bit)])*roots[generators[bit]]%p
        inverses=np.asarray([pow(int(v),p-2,p) for v in square_roots],dtype=np.int64)
        np.save(out/('roots-{}.npy'.format(p)),square_roots);np.save(out/('inverse-roots-{}.npy'.format(p)),inverses)
        artifacts.append(dict(Prime=p,Path=str(path),SHA256=binary_hash,Rows=d['Rows'],Rank=d['Rank'],Seconds=d['Seconds'],BasisCoordinates=d['BasisCoordinates']))
        progress=dict(Stage='indexing-complete-modular-images',PreparedPrimes=len(artifacts),TotalPrimes=len(candidates),LastPrime=p,Time=time.time())
        (out/'prepare-status.json').write_text(json.dumps(progress))
    report=dict(Prepared=True,InputPath=reference['OriginalInputPath'],InputSHA256=reference['OriginalInputSHA256'],Rows=reference['Rows'],Rank=reference['Rank'],FreeVariables=len(free),OriginalFreeCoordinateIndices=free,Generators=generators,WeightIntegers=weights,Primes=[d['Prime'] for d in candidates],BasisFiles=artifacts,HeldOutPrime=786241,HeldOutImplementation='independent C++ integer RREF; byte-identical to complete BLAS result',IndependentFullBasisByteIdentity=True,RecoveryModulusBits=product(d['Prime'] for d in candidates[:-1]).bit_length(),ExactOriginalEquationVerificationRequired=True)
    (out/'manifest.json').write_text(json.dumps(report,indent=2));print(json.dumps({k:v for k,v in report.items() if k not in ['WeightIntegers','BasisFiles','OriginalFreeCoordinateIndices']}),flush=True)


class Rows:
    def __init__(self,directory):
        self.directory=Path(directory);self.manifest=json.loads((self.directory/'manifest.json').read_text());self.primes=self.manifest['Primes']
        self.reconstruct=Reconstructor(self.primes);self.masks=np.load(self.directory/'native-weight-masks.npy',mmap_mode='r');self.slots=np.load(self.directory/'native-free-slots.npy',mmap_mode='r');self.pivots=np.load(self.directory/'pivot-rows-columns.npy',mmap_mode='r')
        self.files=[open(d['Path'],'rb') for d in self.manifest['BasisFiles']]
        self.offsets=[np.load(self.directory/('offsets-{}.npy'.format(p)),mmap_mode='r') for p in self.primes]
        self.roots=[np.load(self.directory/('roots-{}.npy'.format(p)),mmap_mode='r') for p in self.primes]
        self.inverse_roots=[np.load(self.directory/('inverse-roots-{}.npy'.format(p)),mmap_mode='r') for p in self.primes]
        self.free=self.manifest['OriginalFreeCoordinateIndices'];self.weights=self.manifest['WeightIntegers']
    def close(self):
        for stream in self.files:stream.close()
        for value in [self.masks,self.slots,self.pivots]+self.offsets+self.roots+self.inverse_roots:
            if getattr(value,'_mmap',None) is not None:value._mmap.close()
    def __enter__(self):return self
    def __exit__(self,*unused):self.close()
    def residues(self,index):
        ordinal,column=map(int,self.pivots[index]);r=np.zeros((len(self.primes),len(self.free)+1),dtype=np.int64)
        for t,(p,stream) in enumerate(zip(self.primes,self.files)):
            stream.seek(int(self.offsets[t][index]));row,col,length=struct.unpack('<QIQ',stream.read(20));assert row==ordinal and col==column
            data=np.frombuffer(stream.read(length*8),dtype='<u4').reshape(-1,2);own=data[:,0]==column;assert np.count_nonzero(own)==1 and int(data[own,1][0])==1
            data=data[~own];indices=data[:,0].astype(np.int64);positions=self.slots[indices];assert np.all(positions>=0)
            value=data[:,1].astype(np.int64)*self.roots[t][self.masks[indices]]%p
            value=value*int(self.inverse_roots[t][int(self.masks[column])])%p;r[t,positions]=value
        return ordinal,column,r
    @lru_cache(maxsize=131072)
    def original_coefficient(self,n,d,pivot_mask,free_mask):
        fraction=Fraction(n*self.weights[pivot_mask&free_mask],d*self.weights[free_mask]);radical=self.weights[pivot_mask^free_mask]
        return [radical,str(fraction.numerator),str(fraction.denominator)]
    def row(self,index):
        ordinal,column,residues=self.residues(index);rational=[];native=[];mask=int(self.masks[column])
        for position in np.flatnonzero(np.any(residues!=0,axis=0)):
            values=tuple(int(v) for v in residues[:,position]);n,d=self.reconstruct.coefficient(values)
            if n==0:continue
            n=-n;j=0 if position==len(self.free) else self.free[int(position)]
            rational.append([j,str(n),str(d)]);native.append([j,[self.original_coefficient(n,d,mask,int(self.masks[j]))]])
        return dict(OriginalCoordinate=column,Terms=rational),dict(OriginalCoordinate=column,Terms=native)


def pilot(root):
    directory=root/'reduction/crt';rows=Rows(directory);count=rows.manifest['Rank'];indices=sorted(set([0,1,2,3,4,5]+list(np.linspace(0,count-1,96,dtype=np.int64))));coefficients=0
    try:
        for i in indices:
            rational,native=rows.row(int(i));coefficients+=len(rational['Terms'])
        report=dict(Passed=True,PivotRowsSampled=len(indices),ReconstructedCoefficients=coefficients,IndependentHeldOutPrime=rows.manifest['HeldOutPrime'],ExactOriginalEquationsVerified=False,Next='parallel full reconstruction followed by exact GMP all-equation verification')
    except ArithmeticError as error:
        report=dict(Passed=False,Error=str(error),FailedPivotIndex=int(i),PivotRowsSampled=len(indices),ReconstructedCoefficients=coefficients,MorePrimesRequired=True)
    (directory/'pilot-result.json').write_text(json.dumps(report,indent=2));print(json.dumps(report),flush=True)
    if not report['Passed']:raise SystemExit(83)


def worker(root,rank,parts):
    directory=root/'reduction/crt';rows=Rows(directory);start=rank*rows.manifest['Rank']//parts;stop=(rank+1)*rows.manifest['Rank']//parts;stem=directory/('part-{:03d}'.format(rank));began=time.time();coefficients=0
    rational_tmp=Path(str(stem)+'.rational.jsonl.tmp');native_tmp=Path(str(stem)+'.native.jsonl.tmp')
    try:
        with rational_tmp.open('w') as rational,native_tmp.open('w') as native:
            for i in range(start,stop):
                q,a=rows.row(i);rational.write(json.dumps(q,separators=(',',':'))+'\n');native.write(json.dumps(a,separators=(',',':'))+'\n');coefficients+=len(q['Terms'])
        rational_path=Path(str(stem)+'.rational.jsonl');native_path=Path(str(stem)+'.native.jsonl');rational_tmp.replace(rational_path);native_tmp.replace(native_path)
        result=dict(Passed=True,Rank=rank,Parts=parts,StartPivotIndex=start,StopPivotIndex=stop,PivotRows=stop-start,Coefficients=coefficients,RationalPath=str(rational_path),RationalSHA256=digest(rational_path),NativePath=str(native_path),NativeSHA256=digest(native_path),Seconds=time.time()-began,ExactOriginalEquationsVerified=False)
    except BaseException as error:
        result=dict(Passed=False,Rank=rank,StartPivotIndex=start,StopPivotIndex=stop,ErrorType=type(error).__name__,Error=str(error),Coefficients=coefficients,Seconds=time.time()-began)
        Path(str(stem)+'-result.json').write_text(json.dumps(result,indent=2));raise
    Path(str(stem)+'-result.json').write_text(json.dumps(result,indent=2));print(json.dumps(result),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('mode',choices=['prepare','pilot','worker']);parser.add_argument('--parts',type=int,default=200);parser.add_argument('--rank',type=int);args=parser.parse_args();root=Path(__file__).resolve().parent
    if args.mode=='prepare':prepare(root)
    elif args.mode=='pilot':pilot(root)
    else:worker(root,args.rank if args.rank is not None else int(os.environ['SLURM_PROCID']),args.parts)
