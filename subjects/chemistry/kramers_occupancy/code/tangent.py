"""Extract the five amplitudes of the four-hole orbital split by Fourier projection."""
from predict import root,json,load
from itertools import combinations
import numpy as np
def check(v,t,w):
    a,b=np.array(t["real"])+1j*np.array(t["imag"])
    u,s,q=np.linalg.svd(a.conj().T@b)
    a,b=a@u,b@q.conj().T
    C=(a+b)/np.sqrt(2+2*s)
    D=(a-b)/np.sqrt(2+2*s)
    D/=np.linalg.norm(D)
    st=np.array(list(combinations(range(len(C)),4)))
    poly=np.fft.fft([np.linalg.det((C+x*D)[st]) for x in np.exp(2j*np.pi*np.arange(5)/5)],axis=0)/5
    L=poly[:2].T
    assert np.linalg.norm(L.conj().T@L-np.eye(2))<1e-8
    z=np.array(v['real'])+1j*np.array(v['imag'])
    h=np.linalg.lstsq(L,z,rcond=None)[0]
    f=np.linalg.norm(L@h)**2
    g=np.vdot(z-L@h,poly[2:4].T@h)
    def score(y):
        E=L+poly[2:4].T*y
        E[:,0]+=y*y*poly[4]
        return np.linalg.norm(np.linalg.qr(E)[0].T.conj()@z)**2
    y=1.e-6
    err=abs((score(y)-score(-y))/(2*y)-2*g.real)
    replay=max(abs(score((r*np.exp(1j*i*np.pi/4))**2)-p) for i,a in enumerate(w["probe"]) for r,p in zip([.002,.004],a))
    assert err<1e-8 and replay<1e-9
    return dict(f=f,g=[g.real,g.imag],err=err,replay=replay,gain=w["seq"][-1]-f)
if __name__=="__main__":
    path=root/"data_tangent.jsonl"
    prev={tuple(q["job"]) for q in map(json.loads,path.read_text().splitlines())} if path.exists() else set()
    for d in load('metals'):
        if d["job"][0]!='Ag' or d["job"][1]=='Ag' or tuple(d["job"]) in prev:continue
        get=lambda kind:next(y["fits"] for y in load(kind) if y["job"]==d["job"])
        out=dict(job=d["job"],values=[check(*args) for args in zip(d["values"],get('joint'),get('splitfit'))])
        with path.open('a') as f:print(json.dumps(out),file=f,flush=True)
    data=[t for d in load("tangent") for t in d["values"]]
    print(len(data),min(d['gain'] for d in data),sum(d['g'][0]<0 for d in data),max(d['err'] for d in data),max(d['replay'] for d in data))
    print(np.array([d['g'] for d in data]).T)
