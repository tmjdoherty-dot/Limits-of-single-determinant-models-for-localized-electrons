"""Run from the topic code directory with python -B splitfit_modal.py."""
import modal, json, time, sys
from pathlib import Path
app=modal.App("shell-counts")
image=(modal.Image.debian_slim(python_version="3.11")
       .pip_install("numpy==1.26.4","scipy==1.13.1","pyscf==2.8.0")
       .env({"OMP_NUM_THREADS":"1","OPENBLAS_NUM_THREADS":"1","MKL_NUM_THREADS":"1"})
       .add_local_python_source("splitfit"))

@app.function(image=image,cpu=1,timeout=240)
def task(args):
    from splitfit import work
    return work(args)

if __name__=="__main__":
    root=Path(__file__).resolve().parents[1]
    f=root/"data_splitfit.jsonl"
    done={tuple(json.loads(x)["job"]) for x in f.read_text().splitlines()} if f.exists() else set()
    jobs=[j for j in map(json.loads,(root/"data_metals.jsonl").read_text().splitlines()) if tuple(j["job"]) not in done]
    prev={tuple(q["job"]):q["fits"] for q in map(json.loads,(root/"data_joint.jsonl").read_text().splitlines())}
    jobs=[dict(d,init=prev[tuple(d['job'])]) for d in jobs if d['job'][0]!=d['job'][1]]
    if "pilot" in sys.argv:jobs=[d for d in jobs if d["job"] in [["Ag","I",4],["Au","Br",3.4]]]
    if not jobs:sys.exit()
    start=time.monotonic()
    with modal.enable_output(),app.run():
        for row in task.map(jobs,order_outputs=False):
            with f.open("a") as out:
                print(json.dumps(row,allow_nan=False),file=out,flush=True)
            print(round(time.monotonic()-start,2),row["job"],row["seconds"],row["err"],[a["seq"][-1] for a in row["fits"]],flush=True)

