"""Run from the topic code directory with python -B upper_modal.py."""
import modal, json, time, sys
from pathlib import Path
app=modal.App("shell-counts")
image=(modal.Image.debian_slim(python_version="3.11")
       .pip_install("numpy==1.26.4","scipy==1.13.1","pyscf==2.8.0")
       .env({"OMP_NUM_THREADS":"1","OPENBLAS_NUM_THREADS":"1","MKL_NUM_THREADS":"1"})
       .add_local_python_source("upper"))

@app.function(image=image,cpu=1,timeout=240)
def task(args):
    from upper import work
    return work(args)

if __name__=="__main__":
    root=Path(__file__).resolve().parents[1]
    f=root/"data_branches.jsonl"
    done={tuple(json.loads(x)["job"]) for x in f.read_text().splitlines()} if f.exists() else set()
    jobs=[j for j in map(json.loads,(root/"data_extended.jsonl").read_text().splitlines()) if tuple(j["job"]) not in done]
    jobs=[j for j in jobs if j["job"][0]==3.56 and j["job"][-1]==0]
    if "pilot" in sys.argv:jobs=jobs[:2]
    if not jobs:sys.exit()
    start=time.monotonic()
    with modal.enable_output(),app.run():
        for row in task.map(jobs,order_outputs=False):
            with f.open("a") as out:
                print(json.dumps(row,allow_nan=False),file=out,flush=True)
            print(round(time.monotonic()-start,2),row["job"],row["seconds"],row["fit"]["seq"][-1],sum(row["branches"]),flush=True)


