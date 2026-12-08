"""Exact power-of-two congruence and coordinate scaling of a real SDP."""
import json,math
from fractions import Fraction as F
import mpmath as mp
Z=(F(0),F(0))
def power(e):return F(2**e) if e>=0 else F(1,2**(-e))
def times(q,s):return tuple(v*s for v in q)
def magnitude(q):return abs(mp.mpf(q[0].numerator)/q[0].denominator+mp.mpf(q[1].numerator)/q[1].denominator*mp.sqrt(2))
def equilibrate(sdp,precision_bits=512):
    with mp.workdps(240):
        rowpowers=[];columns=[mp.mpf(0)]*len(sdp.coordinates);staged=[];maxloss=mp.mpf(0)
        for q in [sdp.objective[0]]+list(sdp.objective[1].values()):
            v=magnitude(q)
            if v:
                total=abs(mp.mpf(q[0].numerator)/q[0].denominator)+abs(mp.mpf(q[1].numerator)/q[1].denominator)*mp.sqrt(2)
                maxloss=max(maxloss,mp.log10(total/v))
        for n,entries in sdp.blocks:
            size=[mp.mpf(0)]*n
            for (i,j),(c,lin) in entries.items():
                for q in [c]+list(lin.values()):
                    v=magnitude(q)
                    size[i]=max(size[i],v);size[j]=max(size[j],v)
                    if v:
                        total=abs(mp.mpf(q[0].numerator)/q[0].denominator)+abs(mp.mpf(q[1].numerator)/q[1].denominator)*mp.sqrt(2)
                        maxloss=max(maxloss,mp.log10(total/v))
            exponents=[-int(mp.floor(mp.log(v,2)/2)) if v else 0 for v in size];rowpowers.append(exponents)
            out={}
            for (i,j),(c,lin) in entries.items():
                s=power(exponents[i]+exponents[j]);out[i,j]=(times(c,s),{k:times(q,s) for k,q in lin.items()})
                for k,q in out[i,j][1].items():columns[k]=max(columns[k],magnitude(q))
            staged.append((n,out))
        assert all(v>0 for v in columns)
        cp=[-int(mp.floor(mp.log(v,2))) for v in columns];blocks=[];verified=0
        for b,((n,entries),(_,original)) in enumerate(zip(staged,sdp.blocks)):
            out={}
            for (i,j),(c,lin) in entries.items():
                out[i,j]=(c,{k:times(q,power(cp[k])) for k,q in lin.items()})
                inv=power(-rowpowers[b][i]-rowpowers[b][j]);old=original[i,j]
                assert times(c,inv)==old[0]
                assert {k:times(q,inv*power(-cp[k])) for k,q in out[i,j][1].items()}==old[1]
                verified+=1+len(lin)
            blocks.append((n,out))
        def coordinate(a):return a[0],{k:times(q,power(cp[k])) for k,q in a[1].items()}
        objective=coordinate(sdp.objective);observables={k:coordinate(v) for k,v in sdp.observables.items()}
        assert {k:times(q,power(-cp[k])) for k,q in objective[1].items()}==sdp.objective[1]
        note=json.dumps(dict(Initialization='exact power-of-two row and coordinate equilibration',OriginalNote=sdp.note))
        result=type(sdp)(blocks,objective,sdp.coordinates,observables,note=note)
        proof=dict(ExactEquivalenceChecked=True,VerifiedCoefficients=verified,
            CoordinatePowersOfTwo=cp,CongruencePowersOfTwo=rowpowers,
            Relation='z_original[k]=2^c[k]*z_solver[k]; M_solver=D*M_original*D; X_original=D*X_solver*D',
            MaximumEstimatedSqrt2CancellationDigits=str(maxloss),
            PMPDecimalDigits=math.ceil(precision_bits*math.log10(2))+math.ceil(float(maxloss))+40,
            NoCoordinatesDropped=True,NoConesDropped=True,NoTraceCapAdded=True)
        return result,proof
