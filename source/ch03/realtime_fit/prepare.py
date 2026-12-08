"""Exact fitted-radius configuration for the completed L6/L8 calculation."""
import json,os,subprocess,sys,time
from fractions import Fraction
from pathlib import Path

root=Path(__file__).resolve().parent
radius=Fraction(3705721611463,9000000000000)
times=list(dict.fromkeys([.1,.5]+[j/50 for j in range(1,10)]+[j/8 for j in range(1,13)]))
def folder(level):
    assert level in (6,8)
    return root/('L%d'%level)
def invoke(out, stage, args, extra=None):
    env=dict(os.environ,BFSS_LEVEL=out.name[1:],BFSS_X2=str(radius),BFSS_GAUSS="0",BFSS_BETA="1",BFSS_ALL_IRREP_EEB="1",OPENBLAS_NUM_THREADS="2",OMP_NUM_THREADS="2",PYTHONPATH=str(base/"bfss-level8-static/python-mosek11"))
    env.update(extra or {})
    print(out.name,stage,flush=True)
    with (out/(stage+".log")).open("w") as log:
        subprocess.run(args,cwd=out,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)

