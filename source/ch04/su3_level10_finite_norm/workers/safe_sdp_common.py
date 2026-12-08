"""Exact arithmetic and immutable source definitions for the finite-Ward SDP."""
import gzip,hashlib,json,os
from pathlib import Path
from flint import fmpq
import finite_ward_admission as A
R,D,H=A.R,A.D,A.H;F=R/'finite-norm-sdp-20261204';S=F/'finite-ward-sdp-v1';P=F/'phase1-normalized-x0p450-v1'
Z=(fmpq(0),fmpq(0));ONE=(fmpq(1),fmpq(0));Z4=Z+Z
read=A.read;sha=A.sha
def save(p,d):
 p.parent.mkdir(parents=True,exist_ok=True);t=p.with_name(p.name+'.%d.tmp'%os.getpid());t.write_text(json.dumps(d,indent=2));os.replace(str(t),str(p))
def q2(q):return tuple(fmpq(x) for x in q)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def mul(a,b):return a[0]*b[0]+2*a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def inv(a):
 d=a[0]*a[0]-2*a[1]*a[1];assert d;return a[0]/d,-a[1]/d
def mul4(a,b):
 rr=mul(a[:2],b[:2]);ii=mul(a[2:],b[2:]);ri=mul(a[:2],b[2:]);ir=mul(a[2:],b[:2]);return add(rr,neg(ii))+add(ri,ir)
def conj(a):return a[:2]+neg(a[2:])
def phase(a,p):
 for _ in range(p%4):a=neg(a[2:])+a[:2]
 return a
def ser(a):return [str(x) for x in a]
def vectors(path):
 with gzip.open(path,'rt') as stream:d=json.load(stream)
 return [{j:q2(q) for j,q in row} for row in d['Vectors']],d
def checked(path,digest):assert sha(path)==digest;return read(path)
