"""Audit scores, summarize fixed screens, and write two local tables."""
from predict import root,json,load,fid,score
import numpy as np
from math import comb
from itertools import groupby
def valid(d):
    return min(a["gap"] for a in d["values"])>=1e-6 and min(a["tr"] for a in d["values"])>=.999
def delta(d):
    return np.subtract(*map(fid,d["values"][::-1]))
def name(d):return ''.join(d['job'][:2])
def screen(rows):
    # Exact randomization of observed reversals within each species.
    mass=np.array([1.])
    for key,gg in groupby(sorted(rows,key=name),name):
        gg=list(gg)
        obs=score(gg,verbose=False)
        p=obs["TP"]+obs["FP"]
        q=obs["TP"]+obs["FN"]
        n=len(gg)-obs["EXCL"]
        counts=[comb(q,j)*comb(n-q,p-j)/comb(n,p) for j in range(p+1)]
        mass=np.convolve(mass,counts)
    print(score(rows,verbose=False),'P(TP >= observed)',sum(mass[score(rows,verbose=False)['TP']:]))
def overlap(t):
    x,y=np.array(t["real"])+1j*np.array(t["imag"])
    return abs(np.linalg.det(x.T.conj()@y))
def index(rows):return {tuple(d['job']):d for d in rows}
def write(name,lines):
    (root/'findings'/name).write_text('\n'.join(lines)+'\n',encoding='utf-8')
def main():
    old=[x for x in load() if x['job'][0] not in ('U','Th')]
    fresh=load('frontier')
    expanded=load("semicore")
    assert [len(g) for g in [old,fresh,expanded]]==[34,44,78]
    base=index(old+fresh)
    assert len(base)==78 and base.keys()==index(expanded).keys()
    assert all(x['virtual']==0 for x in old+fresh+expanded)
    for r in (old,fresh,expanded):screen(r)
    for a,b in [(.8,-1),(2,.005),(.9,.0005)]:
        print(a,b,score(fresh,a,b,False))
    kept=[d for d in expanded if valid(d)]
    y=np.array(list(map(delta,kept)))
    assert len(kept)==75
    print('min abs, max err, min gap',np.min(abs(y),axis=0),max(d['error'] for d in kept),min(v["gap"] for d in kept for v in d["values"]))
    for m in range(2,9):
        for i in [0,1]:
            z=np.array([d['trials'][str(m)][i] for d in kept])
            print(m,i,(z*y>0).all(1).sum(),np.median(abs(z-y),axis=0),np.max(abs(z-y),axis=0))
    print("differences",[(d["job"],delta(d)) for d in kept if np.min(delta(d)*delta(base[tuple(d['job'])]))<0])
    out=['# Scalar and spin–orbit scores','','[Methods](12_transfer.md) · [Response model](13_response.md). F1 and F2 are scalar squared overlaps. Changes at nominal coupling and six-vector estimates are in millionths. A dash denotes an excluded comparison. A and B label the earlier and fresh geometries. S denotes all explicit occupied orbitals active.','','| Species | Å | Set | Electrons | F1 | F2 | Δ1 | Δ2 | Predicted Δ1 | Predicted Δ2 |','|---|---:|---|---:|---:|---:|---:|---:|---:|---:|']
    for group,rows in zip('ABS',[old,fresh,expanded]):
        for d in rows:
            vals=['—']*6
            if valid(d):
                vals[:2]=['%.9f'%x for x in fid(d['values'][0])]
                vals[2:4]=['%.5f'%(1e6*x) for x in delta(d)]
                if group=='S':vals[4:]=['%.5f'%(1e6*x) for x in d['trials']['6'][0]]
            out.append('| %s | %.2f | %s | %d | '%(name(d),d['job'][2],group,2*len(d['f'])-2)+' | '.join(vals)+' |')
    write('transfer_table.md',out)
    met=load('metals')
    joint=index(load('joint'))
    split=index(load('splitfit'))
    assert len(split)==29 and len(met)==len(joint)==39
    out=['# Four-hole metal fits','','[Methods](14_splitting.md). Skip counts virtual orbitals bypassed before the second isolated virtual. Attained scalar and coupled fidelities are listed. Changes are in millionths. No global optimum is assumed.','','| Species | Å | Skip | F1 off | F1 on | Δ1 | F2 off | F2 on | Δ2 |','|---|---:|---:|---:|---:|---:|---:|---:|---:|']
    silver=[]
    allfits=[]
    errs=[]
    for d in met:
        key=tuple(d["job"])
        q=joint[key]["fits"]
        w=split[key]['fits'] if key in split else q
        if name(d) in ['AgI','AgBr']:silver+=list(zip(q,w))
        f1,f2=[],[]
        for v,r,t,u in zip(d['values'],base[key]['values'],q,w):
            errs.append(max(abs(np.subtract(v["ref"],r["weights"]))))
            f1.append(v["fits"][0]["seq"][-1])
            f2.append(max(t["seq"][-1],u["seq"][-1]))
            assert f2[-1]<=sum(v['weights'][:2])+v["loss"]+1.e-9
            assert f1[-1]<=v['best']+v['loss']+1.e-9
            allfits.append(u)
        out.append('| %s | %.2f | %d | %.10f | %.10f | %.5f | %.10f | %.10f | %.5f |'%(name(d),key[2],d['skipped'],*f1,1e6*(f1[1]-f1[0]),*f2,1e6*(f2[1]-f2[0])))
    print('replay',max(errs),'residual',max(a['residual'] for d in met for a in d['values']),'skip',sum(d['skipped']>0 for d in met))
    print("final max grad, Gram error, FD",*[max(t[k] for t in allfits) for k in ('grad','check','err')])
    print("silver overlaps",min(overlap(t) for t,u in silver), min(overlap(u) for t,u in silver),max(overlap(u) for t,u in silver))
    print("silver improvement",min(u['scores'][2]-u['scores'][0] for t,u in silver),max(u['scores'][2]-u['scores'][0] for t,u in silver))
    probe=np.diff(np.array([u['probe'] for t,u in silver]),axis=2)[:,:,0]/12.e-6
    print("slope extremes",probe.min(0),probe.max(0),"imag better",sum(probe[:,2]>probe[:,0]))
    print('other',sum(u['scores'][2]>u['scores'][0] for d in split.values() for u in d['fits']))
    print("unchanged",[(key,i) for key,d in split.items() for i,u in enumerate(d['fits']) if u['seq'][-1]<joint[key]['fits'][i]['seq'][-1]-1e-10])
    write('metals_table.md',out)
if __name__=="__main__":main()
