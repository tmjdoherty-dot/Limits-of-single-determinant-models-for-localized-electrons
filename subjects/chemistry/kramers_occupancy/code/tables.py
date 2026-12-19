"""Audit archived molecular comparisons and produce the compact table."""
import json
from pathlib import Path
root=Path(__file__).resolve().parents[1]
def data(key):
    rows=[json.loads(line) for line in (root/("data_"+key+".jsonl")).read_text().splitlines()]
    result={tuple(d["job"]):d for d in rows}
    assert len(result)==len(rows)
    return result
mol,ci,rot=map(data,["molecule","spectra","responses"])
assert len(mol)==64 and set(mol)==set(ci)
out=["# Molecular results by distance","",
     "All weights are squared overlaps or probabilities. Distances are in angstrom. The columns give the neutral-shell probability q, paired determinant ceiling C, best single determinant F1 and best two-determinant expansion F2. Each cell gives scalar → full model spin–orbit strength. A dash marks an unresolved ground multiplet at one or more sampled strengths. See [methods](5_molecules.md).","",
     "| Molecule | Distance | Space | q | C | F1 | F2 |","|---|---:|---|---|---|---|---|"]
valid=0
for job,d in sorted(mol.items()):
    e,r,m=job
    vals=d["values"]
    assert [a["scale"] for a in vals]==[0,.5,1,1.5]
    assert ci[job]["max_error"]<2e-13
    cols=["—"]*4
    if ci[job]["clear"]:
        valid+=1
        for a,b in zip(vals,vals[1:]):
            assert a["q"]<b["q"] and a["best"]>b["best"] and a["ceiling"]>b["ceiling"]
        for a in vals:
            assert abs(sum(a["weights"])-1)<1e-10
            assert a["best"]<=a["ceiling"]+1e-10
            assert a["gap"]>5e-5
            a["two"]=sum(a["weights"][:2])
        x,y=vals[0],vals[2]
        cols=[f"{x[k]:.6f} → {y[k]:.6f}" for k in ("q","ceiling","best","two")]
        if (e,r)==("I",3.56):assert x["best"]>.8>y["ceiling"]
        if (e,r)==("I",3.14):assert x["best"]>.9>y["best"]
        if job in rot:assert (y["two"]>x["two"])==(r>3)
    out.append(f"| {e}₂ | {r:.2f} | {m} | "+" | ".join(cols)+" |")
assert valid==59
for long in [True,False]:
    draws=[v for (_,r,_),d in rot.items() if (r>3)==long for v in d["random"]]
    print(long,len(draws),sum(v[1]<0<v[2] for v in draws))
print(valid, len(mol))
(root/"findings"/"molecular_table.md").write_text("\n".join(out)+"\n",encoding="utf-8")
