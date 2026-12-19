"""Run from the topic code directory with python -B molecule_modal.py."""
import modal, json, time, sys
from pathlib import Path
app=modal.App("shell-counts")
image=(modal.Image.debian_slim(python_version="3.11")
       .pip_install("numpy==1.26.4","scipy==1.13.1","pyscf==2.8.0")
       .env({"OMP_NUM_THREADS":"1","OPENBLAS_NUM_THREADS":"1","MKL_NUM_THREADS":"1"})
       .add_local_python_source("molecule"))

@app.function(image=image,cpu=1,timeout=240)
def task(args):
    import molecule
    return molecule.calculate(*args)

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
    grid={"Cl":[1.8,2,2.3,2.6,3,3.5],"Br":[2,2.3,2.65,3,3.45,4],"I":[2.4,2.7,3.1,3.5,4,4.7]}
    grid["I"] += [i/100 for i in range(312,323,2)] + [3.56,3.58]
    grid["Br"] += [i/100 for i in range(268,279,2)]
    run([(e,r,mode) for e,rs in grid.items() for r in rs for mode in ("mo","project")],"molecule")



