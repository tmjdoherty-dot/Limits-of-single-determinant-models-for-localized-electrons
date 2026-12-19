"""Run from the topic code directory with python -B molecule_modal.py."""
import modal, json, time, sys
from pathlib import Path
app=modal.App("shell-counts")
image=(modal.Image.debian_slim(python_version="3.11")
       .pip_install("numpy==1.26.4","scipy==1.13.1","pyscf==2.8.0")
       .env({"OMP_NUM_THREADS":"1","OPENBLAS_NUM_THREADS":"1","MKL_NUM_THREADS":"1"})
       .add_local_python_source("molecule","transfer"))

@app.function(image=image,cpu=1,timeout=240)
def task(args):
    import transfer
    return transfer.calculate(*args)

def run(jobs,name):
    f=Path(__file__).resolve().parents[1]/("data_"+name+".jsonl")
    done={tuple(json.loads(x)["job"]) for x in f.read_text().splitlines()} if f.exists() else set()
    jobs=[j for j in jobs if j not in done]
    if not jobs: return
    start=time.monotonic()
    with modal.enable_output(),app.run():
        for row in task.map(jobs,order_outputs=False):
            with f.open("a") as out:
                print(json.dumps(row,allow_nan=False),file=out,flush=True)
            print(round(time.monotonic()-start,2),row["job"], [round(x["best"],6) for x in row["values"]],flush=True)


if __name__=="__main__":
    grid={"AuAu":[2.5,3,3.5,4,4.5],"AuI":[2.5,3,3.5,4],"AuBr":[2.4,2.9,3.4,3.9],
        "IBr":[2.5,2.9,3.2,3.4,3.6,3.8,4],"ICl":[2.4,2.8,3,3.2,3.4,3.6,3.8],
        "BrCl":[2.2,2.6,2.9,3.1,3.3,3.5,3.7],"ThO":[1.85,2.2,2.6],"UO":[1.8,2.1,2.4]}
    jobs=[(ab[:2] if ab[:2] in ["Au","Th","Br"] else ab[0],ab[2:] if ab[:2] in ["Au","Th","Br"] else ab[1:],r) for ab,rs in grid.items() for r in rs]
    if "pilot" in sys.argv:jobs=[jobs[i] for i in [0,5,13,34,37]]
    if "ecp" in sys.argv:jobs=[j for j in jobs if j[0] not in ("Th","U")]
    run(jobs,"transfer")

