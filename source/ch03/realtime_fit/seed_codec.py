"""Lossless archive of JSON coefficient tables: exact binary64 and integer indices."""
import base64
import io
import json
import lzma
import struct
import numpy as np

def pack(objects):
    arrays=[]
    def encode(v):
        if isinstance(v,dict):return {k:encode(w) for k,w in v.items()}
        if isinstance(v,list):
            if len(v)>6 and not isinstance(v[0],(dict,str)):
                try:a=np.asarray(v)
                except ValueError:a=np.array([],dtype=object)
                if a.dtype.kind in "iuf":
                    if a.dtype.kind in "iu":
                        typ="<i4";assert np.all((a>=-2**31)&(a<2**31));a=a.astype(typ)
                    else:typ="<f8";a=a.astype(typ)
                    n=len(arrays);s=list(a.shape)
                    if a.ndim==2 and typ=="<i4":a=a.T
                    blob=np.ascontiguousarray(a).ravel().view(np.uint8).reshape(-1,a.dtype.itemsize).T.copy().tobytes()
                    arrays.append(blob)
                    return {"$bfss_array":[n,typ,s]}
            return [encode(w) for w in v]
        return v
    header=json.dumps(encode(objects),separators=(",",":")).encode()
    buf=io.BytesIO();buf.write(struct.pack("<I",len(header)));buf.write(header)
    for blob in arrays:buf.write(struct.pack("<I",len(blob)));buf.write(blob)
    return lzma.compress(buf.getvalue(),preset=5)

def unpack(blob):
    f=io.BytesIO(lzma.decompress(blob))
    def field(n):
        b=f.read(n)
        if len(b)!=n:raise ValueError("Partial coefficient table")
        return b
    def num():return struct.unpack("<I",field(4))[0]
    h=json.loads(field(num()));arrays=[]
    while True:
        b=f.read(4)
        if not b:break
        arrays.append(field(struct.unpack("<I",b)[0]))
    def decode(v):
        if isinstance(v,dict):
            if set(v)=={"$bfss_array"}:
                n,typ,s=v["$bfss_array"]
                if typ not in ("<f8","<i4"):raise ValueError(typ)
                a=np.frombuffer(arrays[n],np.uint8).reshape(np.dtype(typ).itemsize,-1).T.copy().ravel().view(typ)
                if len(s)==2 and typ=="<i4":return a.reshape(s[::-1]).T.tolist()
                return a.reshape(s).tolist()
            return {k:decode(w) for k,w in v.items()}
        if isinstance(v,list):return [decode(w) for w in v]
        return v
    return decode(h)
