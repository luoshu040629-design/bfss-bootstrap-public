"""Run the fixed-radius N=8 algebraically reduced pencil through SDPB."""
import datetime
from decimal import Decimal, localcontext
from fractions import Fraction
from functools import lru_cache
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
# The failed runs reached a small negative Schur-complement pivot of order
# 1e-155 at 768 bits.  A 1024-bit solve separates that roundoff from an exact
# zero; the final-checkpoint write is disabled so termination cannot re-enter
# the unstable factorization path.
BITS = 768


def report(stage, **extra):
    data = dict(stage=stage, job=os.getenv('SLURM_JOB_ID'), time=datetime.datetime.now().isoformat(), **extra)
    temp = ROOT/'progress.tmp'
    temp.write_text(json.dumps(data,indent=2))
    temp.replace(ROOT/'progress.json')
    print(json.dumps(data),flush=True)


@lru_cache(None)
def value(r,s):
    q = Fraction(s)
    return Decimal(q.numerator)*Decimal(r).sqrt()/Decimal(q.denominator)


def values(entry):
    row = {}
    for k,r,s in entry:
        row[k] = row.get(k,0) + value(r,s)
    return row


def program(model):
    with localcontext() as ctx:
        ctx.prec = 285
        coords = model['flat_coordinate_proof']['retained_coordinates']
        keys = [0]+coords
        blocks = []
        rowpowers = []
        colmax = {k:Decimal(0) for k in coords}
        for proof in model['common_kernel_proofs']:
            path = ROOT/('block-%02d.json.gz' % proof['block'])
            assert hashlib.sha256(path.read_bytes()).hexdigest() == proof['triangle_sha256']
            with gzip.open(path,'rt') as stream:
                triangle = json.load(stream)
            keep = proof['retained_rows']
            ix = {physical:i for i,physical in enumerate(keep)}
            entries = {}
            size = [Decimal(0) for _ in keep]
            for i,j,entry in triangle:
                if i in ix and j in ix:
                    a,b = ix[i],ix[j]
                    v = {k:q for k,q in values(entry).items() if k==0 or k in colmax}
                    entries[a,b] = v
                    mag = max((abs(q) for q in v.values()),default=Decimal(0))
                    size[a] = max(size[a],mag)
                    size[b] = max(size[b],mag)
            # Integral powers of two preserve congruence exactly. Only the selection of
            # exponent uses the magnitude, and its exact value is recorded for undoing it.
            expo = [-math.floor(math.log2(float(v))/2) if v else 0 for v in size]
            rowpowers.append(expo)
            for (i,j),row in entries.items():
                fac = Decimal(2)**(expo[i]+expo[j])
                for k,raw in row.items():
                    row[k] = raw*fac
                    if k:
                        colmax[k] = max(colmax[k],abs(row[k]))
            blocks.append((len(keep),entries))
        assert all(v>0 for v in colmax.values())
        colpower = {k:-math.floor(math.log2(float(v))) for k,v in colmax.items()}
        scale = {k:Decimal(2)**e for k,e in colpower.items()}
        scale[0] = Decimal(1)
        objective = values(model['objective'])
        row = [str(-objective.get(k,0)*scale[k]) if k in objective else '0' for k in keys]
        target=ROOT/'pmp.json'
        with target.open('w') as f:
            head = dict(objective=row,normalization=['1']+['0']*len(coords))
            f.write(json.dumps(head,separators=(',',':'))[:-1]+',"PositiveMatrixWithPrefactorArray":[')
            wrote = False
            for n,entries in blocks:
                if not n:
                    continue
                if wrote:
                    f.write(',')
                wrote=True
                f.write('{"polynomials":[')
                for i in range(n):
                    if i:
                        f.write(',')
                    line=[]
                    for j in range(n):
                        vec=entries.get((max(i,j),min(i,j)),{})
                        line.append([[str(vec[k]*scale[k]) if k in vec and vec[k] else '0'] for k in keys])
                    f.write(json.dumps(line,separators=(',',':')))
                f.write(']}')
            f.write(']}')
        (ROOT/'solver-map.json').write_text(json.dumps(dict(bits=BITS,decimal_digits=ctx.prec,
            solver_coordinates=coords,coordinate_powers_of_two=colpower,congruence_powers_of_two=rowpowers,
            active_blocks=[b['block'] for b in model['common_kernel_proofs'] if b['reduced_order']],
            physical_objective='K; SDPB maximizes -K',chart_sha256=model['chart_sha256']),indent=2))


def main():
    report('building-full-precision-PMP')
    model=json.loads((ROOT/'model.json').read_text())
    program(model)
    # SDPB uses MPI_Win_allocate_shared: OSC pt2pt cannot implement it.
    # Keep the shared-memory OSC component available and bound SDPB's windows.
    base=['singularity','exec','--cleanenv','--env','OMP_NUM_THREADS=1',
          '--env','OPENBLAS_NUM_THREADS=1','--env','MKL_NUM_THREADS=1',
          '--env','OMPI_MCA_osc=sm,pt2pt','--env','OMPI_MCA_btl=self,tcp',os.environ['SDPB_IMAGE'],
          'mpirun','--mca','osc','sm,pt2pt','--mca','btl','self,tcp',
          '--oversubscribe','--bind-to','none','-np']
    report('pmp2sdp',precision_bits=BITS,physical_blocks=len(model['physical_dimensions']))
    subprocess.run(base+['1','pmp2sdp','--input',str(ROOT/'pmp.json'),'--output',str(ROOT/'sdp'),
                         '--precision',str(BITS)],check=True,cwd=ROOT)
    report('optimizing-minimum-K',precision_bits=BITS,free_coordinates=len(model['flat_coordinate_proof']['retained_coordinates']))
    ret=subprocess.run(base+['4','sdpb','--sdpDir',str(ROOT/'sdp'),'--outDir',str(ROOT/'out'),
                             '--checkpointDir',str(ROOT/'ck'),'--precision',str(BITS),
                             '--dualityGapThreshold','1e-8','--primalErrorThreshold','1e-25','--dualErrorThreshold','1e-25',
                             '--maxIterations','600','--stepLengthReduction','0.6','--maxSharedMemory','4G',
                             '--checkpointInterval','600','--noFinalCheckpoint','--writeSolution','x,y,X'],cwd=ROOT)
    report('solver-exited',return_code=ret.returncode,original_bound_accepted=False,
           primal_candidate_written=(ROOT/'out/y.txt').is_file(),dual_candidate_written=(ROOT/'out/x_0.txt').is_file())
    return ret.returncode


if __name__=='__main__':
    try:
        sys.exit(main())
    except Exception as exc:
        report('failed',error=repr(exc))
        raise

