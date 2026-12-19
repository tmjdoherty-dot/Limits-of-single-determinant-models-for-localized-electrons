"""Run from the topic code directory with python -B molecule_modal.py."""
import modal, json, time, sys
from pathlib import Path
app=modal.App("shell-counts")
image=(modal.Image.debian_slim(python_version="3.11")
       .pip_install("numpy==1.26.4","scipy==1.13.1","pyscf==2.8.0")
       .env({"OMP_NUM_THREADS":"1","OPENBLAS_NUM_THREADS":"1","MKL_NUM_THREADS":"1"})
       .add_local_python_source("molecule","frontier"))

@app.function(image=image,cpu=1,timeout=240)
def task(args):
    import frontier
    return frontier.calculate(*args)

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
    grid={("Au","Cl"):[2.3,2.8,3.3,3.6,3.8,4,4.2],
          ("Ag","Br"):[2.4,2.9,3.4,3.7,3.9,4.1,4.3],
          ("Ag","I"):[2.5,3,3.5,3.8,4,4.2,4.4],
          ("Ag","Ag"):[2.5,3,3.5,4,4.5],
          ("I","Br"):[2.7,3.1,3.25,3.3,3.5,3.7],
          ("I","Cl"):[2.6,2.9,3.1,3.15,3.3,3.5],
          ("Br","Cl"):[2.4,2.8,3,3.05,3.2,3.4]}
    jobs=[(a,b,r) for (a,b),rs in grid.items() for r in rs]
    if "pilot" in sys.argv:jobs=[jobs[0],jobs[14]]
    run(jobs,"frontier")
