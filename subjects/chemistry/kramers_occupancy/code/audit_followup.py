"""Audit paired comparisons. Run in code/. The table is generated from the saved data."""
import json,numpy as np
from pathlib import Path
root=Path(__file__).resolve().parents[1]
def data(tag):
    rows=list(map(json.loads,(root/f"data_{tag}.jsonl").read_text().splitlines()))
    d={tuple(z['job']):z for z in rows}
    assert len(d)==len(rows)
    return d
def audit():
    old=data('molecule')
    large=data('larger')
    ext=data('extended')
    fits=data('refine')
    branches=data('branches')
    assert len(large)==12 and len(ext)==32 and fits.keys()==ext.keys() and len(branches)==4
    rows={}
    errors=[]
    for (r,m,_,_),d in large.items():
        ref=old['I',r,m]['values']
        errors.append(np.max(abs(np.array(d['ref'])-[ref[t]['best'] for t in (0,2)])))
        for v in d['values']:
            assert v['tr']>1-1e-10 and v['gap']>1e-5
            w=np.cumsum(v["weights"])
            rows[r,m,8,v["scale"]]=np.array([w[0],w[0],w[1],w[1],v['ceiling']])
    for key,d in ext.items():
        v=d['values'][0]
        r,m,n,t=key
        assert d['orbital'][n]-d['orbital'][n-1]>1.e-4
        assert v['gap']>1e-5 and v['residual']<1e-8
        vals=fits[key]['fits']
        low=[f['seq'][-1] for f in vals]
        up=np.cumsum(v['weights'])[:2]+v['loss']
        if key in branches:up[1]=min(up[1],1-sum(branches[key]['branches']))
        assert min(up-low)>-1e-9
        # Compare valence-space integrals after stripping off extra filled virtual contributions.
        base=large[r,m,8,-1]
        g=np.array(d['eri'])
        f=np.array(d['f'])-2*np.einsum('pqrr->pq',g[:,:,8:,8:])+np.einsum('prrq->pq',g[:,8:,8:,:])
        from molecule import solve
        so=np.array(d['so_real'])+1j*np.array(d['so_imag'])
        z=solve(f[:8,:8],so[:16,:16],g[:8,:8,:8,:8],t)
        bv=base['values'][t]
        errors.extend([abs(z['energy']-bv['energy']),abs(z['q']-bv['q_p']),np.max(abs(np.array(z["weights"])-bv["weights"]))])
        errors.extend([np.max(abs(np.linalg.eigvalsh(f[:8,:8])-np.linalg.eigvalsh(base["f"]))),
            np.max(abs(np.linalg.eigvalsh(g[:8,:8,:8,:8].reshape(64,64))-np.linalg.eigvalsh(np.array(base["eri"]).reshape(64,64))))])
        rows[key]=np.array([low[0],up[0],low[1],up[1],v['ceiling']])
    print("errors",max(errors),max(d["err"] for d in fits.values()),min(d['values'][0]['gap'] for d in ext.values()))
    assert max(errors)<1e-6
    lines=['# Iodine fidelity brackets','',
           'Each row contains lower and upper bounds on squared overlap, rounded to six decimals. Identical endpoints at eight orbitals are exact within solver precision. The last column uses only odd parity on the first three localized p orbitals and applies to paired determinants. See [methods](9_iodine.md).','',
           '| Å | Space | Orbitals | SOC | F1 low | F1 high | F2 low | F2 high | Shell high |',
           '|---:|---|---:|---:|---:|---:|---:|---:|---:|']
    for (r,m,d,t),a in sorted(rows.items()):
        lines.append(f'| {r:.2f} | {m} | {d} | {t} | '+' | '.join(f'{x:.6f}' for x in a)+' |')
        if t==1:
            b=rows[r,m,d,0]
            if r==3.56:assert b[0]>.8>a[1]
            if r in (3.56,4):
                assert a[1]<b[0] and a[2]>b[2]
                assert (a[2]>b[3])==(r==4 or d==8 or m=='project')
            if r==2.7:assert a[2]<b[2]
    (root/'findings/iodine_table.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    mech,ctr=data("mechanism"),data("counter")
    for stretch in (False,True):
        records=[]
        for key,d in ctr.items():
            if (key[1]>3)!=stretch:continue
            base=d['base'][0]
            c=np.array(d['random'])
            p=np.array(mech[key]['random'])
            assert np.max(abs(p[:,1,4]-(c[:,0]-base)))<1e-10
            records.extend(np.column_stack((p[:,1,0]>0,p[:,1,5]>0,c[:,6]>base,c[:,7]>base,c[:,0]>base,c[:,1]>d["base"][1],c[:,2]>d["base"][2],c[:,8]>d["base"][8])))
        print(stretch,len(records),np.sum(records,axis=0))
if __name__=="__main__":audit()
