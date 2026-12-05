import numpy as np
def read_edf(path):
    with open(path,'rb') as f: raw=f.read()
    hdr=raw[:256]; nrec=int(hdr[236:244]); dur=float(hdr[244:252]); ns=int(hdr[252:256])
    h=raw[256:256+256*ns]
    def field(off,w): return [h[off*ns+i*w: off*ns+(i+1)*w].decode('ascii').strip() for i in range(ns)]
    o=0; lab=field(0,16); o=16
    # offsets in units of ns-blocks
    def fld(start,w): return [h[start+i*w:start+(i+1)*w].decode('ascii').strip() for i in range(ns)]
    p=0; labels=fld(p,16); p+=16*ns; p+=80*ns; dim=fld(p,8); p+=8*ns
    pmin=np.array(fld(p,8),float); p+=8*ns; pmax=np.array(fld(p,8),float); p+=8*ns
    dmin=np.array(fld(p,8),float); p+=8*ns; dmax=np.array(fld(p,8),float); p+=8*ns; p+=80*ns
    nsamp=np.array(fld(p,8),int)
    data=np.frombuffer(raw[256+256*ns:],dtype='<i2')
    spr=nsamp.sum(); data=data[:nrec*spr].reshape(nrec,spr)
    out=[]; c=0
    for k in range(ns):
        d=data[:,c:c+nsamp[k]].reshape(-1).astype(float); c+=nsamp[k]
        out.append(pmin[k]+(d-dmin[k])*(pmax[k]-pmin[k])/(dmax[k]-dmin[k]))
    return labels, np.array(out), nsamp[0]/dur, dim
